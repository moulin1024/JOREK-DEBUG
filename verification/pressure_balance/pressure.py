#!/usr/bin/env python3
"""Measure loss of volume-integrated pressure during uniform cold fueling."""
import argparse
import csv
import os
from pathlib import Path
import re
import shutil
import sys

import h5py
import numpy as np

# Reuse the circular mesh, quadrature and one-rank launcher in this repository.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kinetic_recombination"))
from coupled import BOUNDARIES, HERE, launch, points

BASE = (HERE / "circular.in").read_text()
BASE = BASE.replace("  time_evol_scheme = 'implicit Euler'", "")
BASE = BASE.replace("  deuterium_adas = .true.", "  deuterium_adas = .false.")
BASE = BASE.replace("eta   = 1.d-6", "eta   = 0.d0").replace("visco = 1.d-7", "visco = 0.d0")
BASE = BASE.replace("particlesource = 0.d0", """particlesource = {source}
 particlesource_psin = 5.d0
 particlesource_sig = 0.02""")
RESTART = "jorek_restart.h5"


def evolve(executable, path, steps, dt, source, start=None):
    path.mkdir()
    if start:
        shutil.copyfile(start / RESTART, path / RESTART)
    (path / "input").write_text(BASE.format(
        source=source, steps=steps, tstep=dt, boundaries=BOUNDARIES,
        threshold=1e-3, groups="", restart=".true." if start else ".false.", dt=1e-8,
    ))
    log = launch(path, executable)
    assert re.search(r'time_evol_scheme\s*=\s*"Crank-Nicholson"', log)
    assert re.search(r'use_newton\s*=\s*F', log)
    return path


def initialize(path, two):
    with h5py.File(path / RESTART, "r+") as h:
        v = h["values"][:]
        assert len(v) == (8 if two else 7)
        v[1] = v[3] = 0.0
        v[4:] = 0.0
        v[4, 0] = 0.5
        v[5, 0] = 0.001 if two else 0.002
        if two:
            v[7, 0] = 0.001
        h["values"][:] = v
        h["deltas"][:] = 0.0


def measure(path, two):
    with h5py.File(path) as h:
        _, _, _, dv, v = points(h, h["values"][:, :, 0, :])
    rho = v[4]
    temp = v[5] + v[7] if two else v[5]
    assert rho.min() > 0.49 and temp.min() > 1e-6
    if two:
        assert np.max(np.abs(v[5] - v[7])) < 1e-10
    return (np.sum(rho * dv) / dv.sum(), np.sum(rho * temp * dv),
            np.max(np.abs(v[1])), np.max(np.abs(v[6])))


CASES = [(0, 10), (0.1, 10), (0.5, 1), (0.5, 5), (0.5, 10),
         (0.5, 20), (0.5, 40), (1.0, 20), (5.0, 50)]
HOLDS = {(0.5, 20), (1.0, 20), (5.0, 50)}


def collect(out, mode, control):
    two = mode == "2T"
    rho0, p0, _, _ = measure(out / "init" / RESTART, two)
    with h5py.File(out / "f0_n10" / RESTART) as f:
        baseline = f["thermal_tot_t"][-1]
    with (out / "pressure.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("mode control fraction n_on n_off rho_mean p_over_p0 thermal_J predicted max_abs_u max_abs_vpar".split())
        for frac, n in CASES:
            on = out / f"f{frac}_n{n}"
            for hold in ([0, 10] if (frac, n) in HOLDS else [0]):
                path = (on / "hold" if hold else on) / RESTART
                rho, p, u, vpar = measure(path, two)
                expected = 1 if control else 1 - frac**2 / (n * (1 + frac) - frac)
                with h5py.File(path) as f:
                    thermal = f["thermal_tot_t"][:]
                # Check the code's own diagnostic at every step including the hold.
                assert len(thermal) == n + hold
                k = np.minimum(np.arange(1, n + hold + 1), n)
                history = 1 if control else 1 - k * (frac/n)**2 / (1 + (k-1) * frac/n)
                np.testing.assert_allclose(thermal / baseline, history, rtol=1e-9)
                np.testing.assert_allclose([rho, p/p0], [rho0*(1 + frac), expected], rtol=1e-9, atol=1e-11)
                assert u < 1e-7 and vpar < 1e-7
                writer.writerow([mode, int(control), frac, n, hold, rho, p/p0,
                                 thermal[-1], expected, u, vpar])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("mode", choices=["1T", "2T"])
    parser.add_argument("out", type=Path)
    parser.add_argument("--control", action="store_true", help="expect source-specific diagnostic build")
    args = parser.parse_args()
    exe, out, two = args.executable.resolve(), args.out.resolve(), args.mode == "2T"
    os.environ.setdefault("OMPI_MCA_btl", "self")
    out.mkdir(parents=True)
    seed = evolve(exe, out / "init", 0, 0.1, 0)
    initialize(seed, two)
    rho0, _, _, _ = measure(seed / RESTART, two)
    for frac, n in CASES:
        dt = 10 / n
        on = evolve(exe, out / f"f{frac}_n{n}", n, dt, rho0 * frac / 10, seed)
        if (frac, n) in HOLDS:
            evolve(exe, on / "hold", 10, dt, 0, on)
    collect(out, args.mode, args.control)


if __name__ == "__main__":
    main()
