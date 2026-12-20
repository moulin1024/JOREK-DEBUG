#!/usr/bin/env python3
"""Compare uninterrupted and restarted model600 kinetic ionisation."""

import argparse
import csv
from pathlib import Path
import math
import re
import shutil
import h5py
import numpy as np
from coupled import BOUNDARIES, DT, HERE, N0, ND, TIME, group, launch, points
from run import load_tables
from temperature import seed, SCALE


def experiment(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    initial = out / "initial"
    initial.mkdir()
    load_tables(initial, args.tables)
    template = (HERE / "circular.in").read_text()

    def inputs(steps, dt, restart=False, nsub=1):
        groups = ""
        if steps:
            groups = " restart_particles=" + (".true." if restart else ".false.") + "\n"
            groups += group(1, "D01", False, True).replace(
                "use_kin_radiation=.false.", "use_kin_radiation=.true."
            )
            groups += group(2, "N01")
        return template.format(
            tstep=dt / TIME,
            steps=steps,
            restart=".true." if steps else ".false.",
            dt=dt / nsub,
            threshold=1e-3,
            boundaries=BOUNDARIES,
            groups=groups,
        )

    (initial / "input").write_text(inputs(0, DT))
    launch(initial, args.build / "jorek_model600")
    with h5py.File(initial / "jorek_restart.h5", "r+") as f:
        v = f["values"][:]
        assert v.shape in ((7, 4, 1, 72), (8, 4, 1, 72))
        assert f["central_density"][0] == 1
        two = v.shape[0] == 8
        v[4:] = 0
        v[4, 0] = ND / N0
        v[5, 0] = 10 * SCALE * (1 if two else 2)
        if two:
            v[7, 0] = 10 * SCALE
        f["values"][:] = v
        f["deltas"][:] = 0
    # Fortran charge component 5 (2T) or 4 (1T), in h5py order.
    idx = 4 if two else 3
    print("2T" if two else "1T", out, flush=True)
    records = []

    def case(name, steps=1, dt=DT, q=0, source=None, restore=False, nsub=1):
        p = out / name
        p.mkdir()
        for src in initial.glob("*96_h.dat"):
            shutil.copyfile(src, p / src.name)
        shutil.copyfile(
            (source or initial) / "jorek_restart.h5", p / "jorek_restart.h5"
        )
        if source:
            shutil.copyfile(source / "part_restart.h5", p / "part_restart.h5")
        elif name != "template":
            # Same quadrature points as D, with fixed nitrogen charge state.
            seed(p, out / "template/part_restart_init.h5")
            with (
                h5py.File(p / "part_restart.h5", "r+") as h,
                h5py.File(initial / "jorek_restart.h5") as f,
            ):
                *_, dv, _ = points(f, f["values"][4:5, :, 0, :])
                k = dv.size
                d = h["groups/D01"]
                n = h["groups/N01"]
                for key in ("i_elm", "st", "x", "v"):
                    n[key][:k] = d[key][:k]
                n["weight"][:k] = dv.ravel() * (q or ND)
                n["average_weight"][0] = np.mean(n["weight"][:k])
                n["q"][:k] = 1 if q else 0
            shutil.copyfile(p / "part_restart.h5", p / "seed.h5")
        (p / "input").write_text(inputs(steps, dt, name != "template", nsub))
        if restore:
            (p / "restore_imp_q").touch()
        binary = args.control if restore else args.build
        log = launch(p, binary / "kinetic_main")
        assert ("RESTORED_CHARGE" in log) == restore
        assert "End of simulation" in log and log.count("After step ") == steps
        if name == "template":
            return
        with h5py.File(p / "part_restart.h5") as f:
            d = f["groups/D01"]
            live = d["i_elm"][:] > 0
            assert live.sum() == 960
            particle_t = float(f["time"][0])
            surviving = math.fsum(d["weight"][:][live])
            n = f["groups/N01"]
            live = n["i_elm"][:] > 0
            assert live.sum() == 960
            assert np.all(n["q"][:][live] == (1 if q else 0))
        with h5py.File(p / "jorek_restart.h5") as f:
            *_, dv, rho = points(f, f["values"][4:5, :, 0, :])
            gain = (dv * (rho[0] - ND / N0)).sum() * N0
            *_, charge = points(f, f["aux_values"][idx : idx + 1, :, 0, :])
            field = f["values"][:]
            step = int(f["index_now"][0])
            fluid_t = float(f["t_now"][0]) * TIME
            mean_q = (charge[0] * dv).sum() / dv.sum()
            assert abs(mean_q - q) < 1e-7 * ND, (mean_q, q)
            if steps == 1 and not source:
                np.testing.assert_allclose(charge, q, rtol=1e-8, atol=1e-6)

        substeps = [int(x) for x in re.findall(r"nstep_inner_loop\s*:\s*(\d+)", log)]
        assert substeps == [nsub] * steps, substeps

        def diagnostic(pattern):
            data = [float(v) for v in re.findall(pattern, log)]
            assert len(data) == steps * 2 and all(v == 0 for v in data[1::2])
            return data[::2]

        radiation = diagnostic(
            r"Lost energy \[W\] at t due to radiation:\s+\S+\s+(\S+)"
        )
        lost = diagnostic(r"Lost particles at t due to ionisation:\s+\S+\s+(\S+)")
        print(
            name,
            step,
            particle_t,
            fluid_t,
            surviving,
            gain,
            lost,
            radiation,
            flush=True,
        )
        return dict(
            p=p,
            step=step,
            particle_t=particle_t,
            fluid_t=fluid_t,
            surviving=surviving,
            gain=gain,
            lost=lost,
            radiation=radiation,
            field=field,
            mean_q=mean_q,
        )

    case("template")
    for label, q, dt, start, span in (
        ("charged", ND, DT, 1, 1),
        ("neutral", 0, DT, 1, 1),
        ("dilute", ND / 10, DT, 1, 1),
        ("half", ND, DT / 2, 1, 1),
        ("subcycle", ND, DT, 1, 1),
        ("later", ND, DT, 3, 5),
    ):
        nsub = 4 if label == "subcycle" else 1
        first = case(label + "_prefix", start, dt, q, nsub=nsub)
        full = case(label + "_continuous", start + span, dt, q, nsub=nsub)
        split = case(label + "_restart", span, dt, q, first["p"], nsub=nsub)
        # Check that stopping at the split did not change the saved fields.
        with (
            h5py.File(first["p"] / "jorek_restart.h5") as h,
            h5py.File(full["p"] / f"jorek{start:06d}.h5") as u,
        ):
            for k in ("values", "deltas", "aux_values"):
                np.testing.assert_array_equal(h[k][:], u[k][:])
        branches = [("continuous", full), ("restart", split)]
        if args.control:
            branches.append(
                (
                    "restored",
                    case(label + "_restored", span, dt, q, first["p"], True, nsub=nsub),
                )
            )
        for method, b in branches:
            i = start if method == "continuous" else 0
            assert b["step"] == start + span
            for key in ("fluid_t", "particle_t"):
                assert math.isclose(b[key], full[key], rel_tol=1e-12)
            loss = first["surviving"] - b["surviving"]
            added = b["gain"] - first["gain"]
            diff = np.max(np.abs(b["field"] - full["field"]))
            print(label, method, loss, added, diff, flush=True)
            assert math.isclose(loss, added, rel_tol=1e-6)
            assert math.isclose(loss, sum(b["lost"][i:]), rel_tol=6e-6)
            if method == "restored" or q == 0:
                np.testing.assert_allclose(
                    b["field"], full["field"], rtol=1e-10, atol=1e-12
                )
                assert math.isclose(b["surviving"], full["surviving"], rel_tol=1e-12)
                assert b["radiation"][i:] == full["radiation"][start:]
            if method == "restart" and q:
                assert (
                    b["lost"][i] < full["lost"][start]
                    and b["radiation"][i] < full["radiation"][start]
                )
                assert diff > 0
            records.append(
                dict(
                    model="2T" if two else "1T",
                    case=label,
                    method=method,
                    charge_m3=first["mean_q"],
                    dt_s=dt,
                    substeps=nsub,
                    split_step=start,
                    end_step=start + span,
                    particle_time_s=b["particle_t"],
                    fluid_time_s=b["fluid_t"],
                    D_at_split=first["surviving"],
                    D_surviving=b["surviving"],
                    ionised_D=loss,
                    fluid_gain=added,
                    first_ionised_log=b["lost"][i],
                    first_line_W=b["radiation"][i],
                    last_line_W=b["radiation"][-1],
                    max_field_delta=diff,
                )
            )
        if label == "charged":
            charged_split = split
        if label == "neutral":
            assert math.isclose(
                charged_split["surviving"], full["surviving"], rel_tol=1e-12
            )
            assert charged_split["radiation"][0] == full["radiation"][start]
    with (out / "results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--control",
        type=Path,
        help="Directory containing kinetic_main with the charge restoration experiment",
    )
    if not __debug__:
        parser.error("run with assertions enabled")
    args = parser.parse_args()
    args.build = args.build.resolve()
    if args.control:
        args.control = args.control.resolve()
    experiment(args)
