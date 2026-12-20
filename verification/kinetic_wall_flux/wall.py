#!/usr/bin/env python3
"""Measure X-point D recycling with cell and face boundary selection (PART-051)."""

import argparse
import csv
from pathlib import Path
import re
import shutil
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kinetic_recombination"))
from coupled import launch, load_tables

FITS = """Synthetic D to D
D D 1 1 1 0.01 1 1 1

Synthetic angular coefficients


D D 0.1 1 1 1 0.2 1 90 45
D D 100 1 1 1 0.2 1 90 45
"""
# Zero-based VTK starts of the four six-subinterval faces in this mesh.
FACES = {90: (184, 2), 120: (172, 4), 138: (169, 4), 168: (181, 2)}


def prepare(args, text, case):
    p = args.output / case
    p.mkdir()
    load_tables(p, args.tables)
    text = text.replace("restart=.t.", "restart=.f.")
    if case == "warm":
        text = text.replace("nstep_n=2", "nstep_n=10,10,10")
        text = text.replace("tstep_n=10.", "tstep_n=10.,100.,1000.")
    else:
        text = text.replace("nstep_n=2", "nstep_n=0")
    (p / "input").write_text(text)
    launch(p, args.fluid)
    with h5py.File(p / "jorek_restart.h5") as h:
        assert int(h["index_now"][0]) == (30 if case == "warm" else 0)
        assert np.isfinite(h["values"][:]).all()
        assert h["values"].shape == (7, 4, 1, 209)
        assert h["vertex"].shape == (4, 184)
    return p


def run(args, text, case, initial, name, exe, steps):
    p = args.output / f"{case}-{name}"
    p.mkdir()
    for src in [initial / "jorek_restart.h5", *initial.glob("*96_h.dat")]:
        shutil.copyfile(src, p / src.name)
    for filename in ("y_DD.dat", "ye_DD.dat"):
        (p / filename).write_text(FITS)
    text = "".join(s for s in text.splitlines(True) if "part_group_configs(2)" not in s)
    text = text.replace("12_h", "96_h").replace("nstep_n=2", f"nstep_n={steps}")
    (p / "input").write_text(text)
    log = launch(p, exe)
    events = re.findall(
        r"fluid2wall will create\s+200\s+D .*?total weight\s+(\S+)\s+particles flux #/s :\s+(\S+)", log
    )
    files = sorted(p.glob("wall_recomb_01_to_D01_*.vtk"))
    assert len(events) == len(files) == steps
    out = []
    for (weight, flux), file in zip(events, files):
        raw = file.read_bytes()
        points = raw.split(b"POINTS", 1)[1]
        assert int(points.split()[0]) == 181
        xyz = np.frombuffer(points.split(b"\n", 1)[1], ">f4", 3*181).reshape(181, 3).astype(float)
        data = raw.split(b"SCALARS fluid_flux", 1)[1].split(b"\n", 2)[2]
        g = np.frombuffer(data, ">f4", 181).astype(float)
        dl = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
        areas = np.pi * xyz[:, 0] * (np.r_[0, dl] + np.r_[dl, 0])
        np.testing.assert_allclose(areas @ g, float(flux), rtol=2e-6)
        out.append((float(weight), float(flux), xyz, g, areas))
    return out


def save(p, rows):
    with p.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("repo", "output", "fluid", "native", "side", "clip", "tables"):
        parser.add_argument("--" + key, type=Path, required=key != "tables")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    text = (args.repo / "reg_tests/testcases/particle_imp_xpoint_600/input").read_text()
    totals, sites = [], []
    bins = {key: getattr(args, key).resolve() for key in ("native", "side", "clip")}
    args.fluid = args.fluid.resolve()
    for case, steps in [("unrelaxed", 1), ("warm", 5)]:
        initial = prepare(args, text, case)
        print(initial, flush=True)
        results = {k: run(args, text, case, initial, k, v, steps) for k, v in bins.items()}
        for i in range(steps):
            row = dict(case=case, step=i+1)
            for name in bins:
                weight, flux, xyz, g, areas = results[name][i]
                row[name+"_D_s"] = flux
                row[name+"_D"] = weight
            totals.append(row)
            print(row, flush=True)
        # Compare point by point only while the input field is identical.
        native, side, clip = (results[name][0][3] for name in bins)
        ids = [start+k for start in FACES for k in range(1, 6)]
        assert list(np.flatnonzero(native != side)) == ids
        for key in ("side", "clip"):
            np.testing.assert_array_equal(results[key][0][2], results["native"][0][2])
        np.testing.assert_array_equal(clip[ids], np.maximum(side[ids], 0))
        other = np.setdiff1d(np.arange(181), ids)
        np.testing.assert_array_equal(clip[other], native[other])
        with h5py.File(initial / "jorek_restart.h5") as h:
            for start, (element, face) in FACES.items():
                vertices = h["vertex"][:, element-1] - 1
                ends = vertices[[face-1, face % 4]]
                bcs = h["boundary"][:][vertices]
                assert 1 in bcs and set(h["boundary"][:][ends]) == {2, 3}
                np.testing.assert_allclose(h["x"][:, 0, 0, :][:, ends].T,
                    xyz[[start, start+6]][:, [0, 2]], atol=1e-6)
                for k in range(start+1, start+6):
                    sites.append(dict(case=case, element=element, face=face, vtk_index=k,
                                      area_m2=areas[k], native_D_m2_s=native[k],
                                      side_D_m2_s=side[k], clip_D_m2_s=clip[k]))
        save(args.output / "flux.csv", totals)
        save(args.output / "sites.csv", sites)


if __name__ == "__main__":
    main()
