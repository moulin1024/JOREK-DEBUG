#!/usr/bin/env python3
"""Measure the 1T and 2T kinetic temperature correction in coupled model600 runs."""

import argparse
import csv
import math
import re
import shutil
from pathlib import Path

import h5py
import numpy as np

from coupled import BOUNDARIES, DT, EV, HERE, MU0, N0, ND, TIME, group, launch, points
from run import load_tables

FLOOR = 4e-4
SCALE = MU0 * EV * N0
N_NEUTRAL = 1e17


def corrected(t, h):
    return h / 2 * (1 + math.exp(2 * t / h - 2)) if t < h else t


def seed(p, template):
    """Project a constant using one stationary deuterium marker per quadrature point."""
    path = p / "part_restart.h5"
    shutil.copyfile(template, path)
    with h5py.File(p / "jorek_restart.h5") as f, h5py.File(path, "r+") as h:
        r, z, x, dv, _ = points(f, f["values"][4:5, :, 0, :])
        k = dv.size
        s, t = np.meshgrid(x, x, indexing="ij")
        g = h["groups/D01"]
        assert len(g["weight"]) >= k
        g["i_elm"][:k] = np.repeat(np.arange(1, len(r) + 1), len(x) ** 2)
        g["st"][:k] = np.tile(np.stack([s.ravel(), t.ravel()], axis=1), (len(r), 1))
        g["x"][:k] = np.stack([r.ravel(), z.ravel(), np.zeros(k)], axis=1)
        g["v"][:k] = 0.0
        g["q"][:k] = 0
        g["weight"][:k] = dv.ravel() * N_NEUTRAL
        g["average_weight"][0] = np.mean(g["weight"][:k])
    shutil.copyfile(path, p / "seed.h5")
    return math.fsum(dv.ravel() * N_NEUTRAL)


def experiment(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    initial = out / "initial"
    initial.mkdir()
    load_tables(initial, args.tables)
    template = (HERE / "circular.in").read_text()

    def inputs(steps, dt, groups, threshold=1e-3, h=1e-8):
        return template.replace("T_min_neg     = 1.d-8", f"T_min_neg     = {h}").format(
            tstep=dt / TIME,
            steps=steps,
            restart=".true." if steps else ".false.",
            dt=dt,
            threshold=threshold,
            boundaries=BOUNDARIES,
            groups=groups,
        )

    (initial / "input").write_text(inputs(0, DT, ""))
    launch(initial, args.build / "jorek_model600")
    with h5py.File(initial / "jorek_restart.h5") as f:
        assert f["values"].shape in ((7, 4, 1, 72), (8, 4, 1, 72))
        assert f["central_density"][0] == 1
        two = f["values"].shape[0] == 8
    if args.corrected and not two:
        raise ValueError("--corrected requires a two-temperature build")
    print("2T" if two else "1T", out, flush=True)
    records = {}

    def case(name, te=10, ti=None, h=FLOOR, dt=DT, active=True):
        if ti is None:
            ti = te
        p = out / name
        p.mkdir()
        for src in initial.glob("*96_h.dat"):
            shutil.copyfile(src, p / src.name)
        shutil.copyfile(initial / "jorek_restart.h5", p / "jorek_restart.h5")
        with h5py.File(p / "jorek_restart.h5", "r+") as f:
            v = f["values"][:]
            v[4:] = 0
            v[4, 0] = ND / N0
            v[5, 0] = ti * SCALE
            if two:
                v[7, 0] = te * SCALE
            else:
                assert ti == te
                v[5, 0] *= 2
            f["values"][:] = v
            f["deltas"][:] = 0
        restart = name != "template"
        if restart:
            inventory = seed(p, out / "template/part_restart_init.h5")
        groups = (
            " restart_particles="
            + (".true." if restart else ".false.")
            + "\n"
            + group(1, "D01", False, active)
        )
        if active:
            groups = groups.replace(
                "use_kin_radiation=.false.", "use_kin_radiation=.true."
            )
        (p / "input").write_text(inputs(1, dt, groups, h=h))
        log = launch(p, args.build / "kinetic_main")
        assert "End of simulation" in log and log.count("After step ") == 1
        if not restart:
            return
        with h5py.File(p / "part_restart.h5") as f:
            g = f["groups/D01"]
            live = g["i_elm"][:] > 0
            assert live.sum() == 960
            ion = inventory - math.fsum(g["weight"][:][live])
        with h5py.File(p / "jorek000001.h5") as f:
            *_, dv, rho = points(f, f["values"][4:5, :, 0, :])
            gain = (dv * (rho[0] - ND / N0)).sum() * N0
        radiation = float(
            re.search(
                r"Lost energy \[W\] at t due to radiation:\s+\S+\s+(\S+)", log
            ).group(1)
        )
        assert abs(gain - ion) < 2e-8 * inventory, (name, gain, ion)
        assert 0 <= ion < inventory
        coef = -math.log1p(-ion / inventory) / (dt * ND)
        row = dict(
            case=name,
            Ti_eV=ti,
            Te_eV=te,
            T_min_neg=h,
            dt_s=dt,
            initial_D=inventory,
            ionised_D=ion,
            fluid_gain=gain,
            scd_m3_s=coef,
            line_W=radiation,
        )
        print(name, ion, gain, coef, radiation, flush=True)
        records[name] = row

    case("template")
    case("off", active=False)
    case("reference", h=1e-8)
    case("xpoint")
    case("half_threshold", h=FLOOR / 2)
    case("effective", te=corrected(10, FLOOR / SCALE), h=1e-8)
    case("warm", te=25)
    case("warm_reference", te=25, h=1e-8)
    case("cool", te=5)
    case("cool_expected", te=corrected(5, FLOOR / (2 * SCALE)), h=1e-8)
    case("cool_effective", te=corrected(5, FLOOR / SCALE), h=1e-8)
    # Check the raw temperature gate separately from the smoothed lookup.
    case("below_cutoff", te=0.99)
    case("near_cutoff_reference", te=1.01, h=1e-8)
    cold = {"near_cutoff": 1.01, "edge": 2}
    for label, t in cold.items():
        case(label, te=t)
        case(label + "_expected", te=corrected(t, FLOOR / (2 * SCALE)), h=1e-8)
        case(label + "_effective", te=corrected(t, FLOOR / SCALE), h=1e-8)
    case("xpoint_half", dt=DT / 2)
    case("reference_half", h=1e-8, dt=DT / 2)
    if two:
        case("cold_ion", ti=0.99, h=1e-8)
        case("warm_ion", ti=1.01, h=1e-8)

    def same(a, b, fields=("ionised_D", "fluid_gain", "scd_m3_s", "line_W")):
        for field in fields:
            assert math.isclose(records[a][field], records[b][field], rel_tol=2e-6), (
                a,
                b,
                field,
            )

    changed = two and not args.corrected
    assert records["off"]["ionised_D"] < 1e-10 * records["off"]["initial_D"]
    assert records["off"]["line_W"] == 0
    assert (
        records["effective"]["ionised_D"] > 1.4 * records["reference"]["ionised_D"] > 0
    )
    assert records["effective"]["line_W"] > 1.3 * records["reference"]["line_W"] > 0
    same("half_threshold", "reference")
    same("warm", "warm_reference")
    same("xpoint", "effective" if changed else "reference")
    for label in ("cool", *cold):
        same(label, label + ("_effective" if changed else "_expected"))
    assert records["below_cutoff"]["ionised_D"] == 0
    assert records["below_cutoff"]["line_W"] == 0
    assert records["near_cutoff_reference"]["scd_m3_s"] > 0
    for label, ratio in (("near_cutoff", 3.609), ("edge", 3.414), ("cool", 2.714)):
        effective = records[label + "_effective"]["scd_m3_s"]
        expected = records[label + "_expected"]["scd_m3_s"]
        assert math.isclose(effective / expected, ratio, rel_tol=5e-4)
    for run in ("xpoint", "reference"):
        same(run, run + "_half", ("scd_m3_s", "line_W"))
    if two:
        same("warm_ion", "reference")
    with (out / "results.csv").open("w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=records["off"].keys(), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "build",
        type=Path,
        help="Directory with matching jorek_model600 and kinetic_main binaries",
    )
    parser.add_argument(
        "tables", type=Path, help="Directory with the five pinned 96_h tables"
    )
    parser.add_argument(
        "output", type=Path, help="New directory for all inputs, logs and HDF5 states"
    )
    parser.add_argument(
        "--corrected",
        action="store_true",
        help="Expect the 2T species correction C(2T)/2",
    )
    args = parser.parse_args()
    args.build = args.build.resolve()
    if not __debug__:
        parser.error("Use Python without -O so assertions run.")
    experiment(args)
