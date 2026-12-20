#!/usr/bin/env python3
"""Run the coupled PART-044/045 experiments with one model600 temperature build."""

import argparse
import csv
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

import h5py
import numpy as np

from run import HERE, load_tables

# JOREK constants at 963d5790a. The circular input uses unit central_density.
MU0 = 4e-7 * math.pi
EV = 1.602176565e-19
N0 = 1e20
TIME = math.sqrt(MU0 * (2.01410177811 * 1.660539040e-27 * N0))
DT = 5e-7
ND = 5e19
BOUNDARIES = "\n".join(
    f" bcs({i})%dirichlet%{k}=.false."
    for i in range(1, 31)
    for k in ("rho", "T", "Ti", "Te")
)


def launch(p, exe):
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_STACKSIZE="128M",
    )
    with (p / "input").open() as inp, (p / "logfile").open("w") as out:
        subprocess.run(
            [exe],
            cwd=p,
            stdin=inp,
            stdout=out,
            stderr=subprocess.STDOUT,
            env=env,
            check=True,
            timeout=120,
        )
    log = (p / "logfile").read_text()
    if (
        re.search(r"\bNaN\b|ERROR RETURN|^\s*ERROR:", log, re.I)
        or not (p / "jorek_restart.h5").is_file()
    ):
        raise RuntimeError(f"Check {p / 'logfile'}")
    return log


def group(i, species, recomb=False, ionise=False):
    imp = species.startswith("N")
    values = dict(
        id=f"'{species}'",
        Z=7 if imp else -2,
        mass=14.00674 if imp else 2.01410177811,
        coupling_scheme="'ics'" if imp else "'ncs'",
        n_particles=4096,
        type="'particle_kinetic_leapfrog'",
        use_kin_ionisation=".true." if ionise else ".false.",
        use_kin_puffing=".false.",
        use_kin_radiation=".false.",
    )
    if not imp:
        values.update(
            use_kin_recombination=".true." if recomb else ".false.",
            atom_data_suffix="'96_h'",
            use_kin_cx=".false.",
            use_kin_neutral_coll=".false.",
        )
    return "".join(f" part_group_configs({i})%{k}={v}\n" for k, v in values.items())


def points(f, fields):
    """Reconstruct bicubic fields and toroidal volume on each 4 by 4 Gauss rule."""
    vertex = f["vertex"][:] - 1
    data = (
        np.concatenate((f["x"][:, :, 0, :], fields), axis=0)[:, :, vertex]
        * f["size"][:]
    )
    x, w = np.polynomial.legendre.leggauss(4)
    x, w = (x + 1) * 0.5, w * 0.5
    b = np.array(
        [
            (1 - x) ** 2 * (1 + 2 * x),
            3 * x * (1 - x) ** 2,
            x * x * (3 - 2 * x),
            3 * x * x * (1 - x),
        ]
    )
    d = np.array(
        [
            -6 * x * (1 - x),
            3 * (1 - x) * (1 - 3 * x),
            6 * x * (1 - x),
            3 * x * (2 - 3 * x),
        ]
    )
    si = np.array([[0, 2, 2, 0], [1, 3, 3, 1], [0, 2, 2, 0], [1, 3, 3, 1]])
    ti = np.array([[0, 0, 2, 2], [0, 0, 2, 2], [1, 1, 3, 3], [1, 1, 3, 3]])

    def interp(u, z):
        return np.einsum("kdve,dvi,dvj->keij", data, u[si], z[ti])

    r, z, *values = interp(b, b)
    rs, zs = interp(d, b)[:2]
    rt, zt = interp(b, d)[:2]
    dv = 2 * np.pi * r * (rs * zt - rt * zs) * w[None, :, None] * w[None, None, :]
    assert np.all(dv > 0)
    return r, z, x, dv, np.array(values)


def seed(p, template, q):
    """Project a constant using one stationary nitrogen marker per quadrature point."""
    path = p / "part_restart.h5"
    shutil.copyfile(template, path)
    with h5py.File(p / "jorek_restart.h5") as f, h5py.File(path, "r+") as h:
        r, z, x, dv, _ = points(f, f["values"][4:5, :, 0, :])
        k = dv.size
        s, t = np.meshgrid(x, x, indexing="ij")
        g = h["groups/N01"]
        assert len(g["weight"]) >= k
        g["i_elm"][:k] = np.repeat(np.arange(1, len(r) + 1), len(x) ** 2)
        g["st"][:k] = np.tile(np.stack([s.ravel(), t.ravel()], axis=1), (len(r), 1))
        g["x"][:k] = np.stack([r.ravel(), z.ravel(), np.zeros(k)], axis=1)
        g["v"][:k] = 0.0
        g["q"][:k] = 1 if q else 0
        g["weight"][:k] = dv.ravel() * (q or ND)
        g["average_weight"][0] = np.mean(g["weight"][:k])
    shutil.copyfile(path, p / "seed.h5")


def density_study(out, case):
    """Compare single-receiver builds with the configured or fallback density scale."""
    rows = []
    steps = 20
    # rho_min_neg=None removes the namelist entry, selecting rho_1.
    for name, density, rho1, threshold in (
        ("explicit", 1e16, 0.01, 1e-3),
        ("fallback_001", 1e17, 0.01, None),
        ("fallback_1", 1e19, 1.0, None),
        ("explicit_1", 1e19, 1.0, 1e-3),
        ("near", 8e19, 1.0, None),
        ("near_control", 8e19, 1.0, 1e-3),
    ):
        options = dict(n=density, rho1=rho1, threshold=threshold, steps=steps)
        off, zero, *_ = case(name + "_off", receivers=0, **options)
        on, weights, births, *_ = case(name, **options)
        assert zero == 0 and len(births) == steps
        scale = (rho1 if threshold is None else threshold) * N0
        # The fluid sink is implicit. Compare it with the fixed-state
        # prediction at step 1 up to the small time integration error.
        r = density / scale
        ratio = (0.5 * (1 + math.exp(2 * r - 2)) / r) ** 2 if r < 1 else 1.0
        for step in (1, steps):
            file = f"jorek{step:06d}.h5"
            with h5py.File(on / file) as f, h5py.File(off / file) as ctrl:
                for key in ("vertex", "x", "size"):
                    np.testing.assert_array_equal(f[key][:], ctrl[key][:])
                drho = ctrl["values"][4:5, :, 0, :] - f["values"][4:5, :, 0, :]
                *_, dv, diff = points(f, drho)
                volume = dv.sum()
                ions = (dv * diff[0]).sum() * N0
            gain = births[0] if step == 1 else weights
            assert math.isclose(gain, births[:step].sum(), rel_tol=1e-7)
            assert ions > 0
            if step == 1:
                assert math.isclose(gain / ions, ratio, rel_tol=2e-4)
            rows.append(
                dict(
                    case=name,
                    step=step,
                    interval_s=DT,
                    Te_initial_eV=2,
                    nD_initial_m3=density,
                    rho_1=rho1,
                    rho_min_neg="omitted" if threshold is None else threshold,
                    threshold_m3=scale,
                    volume_m3=volume,
                    ion_loss=ions,
                    neutral_gain=gain,
                    gain_over_loss=gain / ions,
                    excess_m3_s=(gain - ions) / (volume * step * DT),
                    excess_fraction=(gain - ions) / (density * volume),
                )
            )
        print(
            name, "excess after 20 intervals", rows[-1]["excess_fraction"], flush=True
        )
    final = {r["case"]: r["excess_fraction"] for r in rows if r["step"] == steps}
    assert 1e-3 < final["fallback_1"] < 1.2e-3
    assert 3e-5 < final["near"] < 4e-5
    assert abs(final["explicit_1"]) < 1e-8 and abs(final["near_control"]) < 1e-7
    assert 7e-7 < final["explicit"] < 9e-7
    with (out / "results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("PASS. Reproduced the PART-044 density-scale dependence.")


def experiment(args):
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    initial = out / "initial"
    initial.mkdir()
    load_tables(initial, args.tables)
    template = (HERE / "circular.in").read_text()

    def inputs(steps, dt, groups, threshold=1e-3, rho1=0.5):
        text = template.replace("rho_1 = 0.5", f"rho_1 = {rho1}")
        if threshold is None:
            text = text.replace("rho_min_neg   = {threshold}", "")
        return text.format(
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
    print("2T" if two else "1T", out, flush=True)
    records = []
    settings = {}

    def case(
        name,
        n=ND,
        te=2,
        receivers=1,
        dt=DT,
        threshold=1e-3,
        steps=1,
        q=None,
        ionise=False,
        rho1=0.5,
    ):
        p = out / name
        p.mkdir()
        for src in initial.glob("*96_h.dat"):
            shutil.copyfile(src, p / src.name)
        shutil.copyfile(initial / "jorek_restart.h5", p / "jorek_restart.h5")
        with h5py.File(p / "jorek_restart.h5", "r+") as f:
            v = f["values"][:]
            v[4:] = 0
            v[4, 0] = n / N0
            v[5, 0] = te * MU0 * EV * N0
            if two:
                v[7, 0] = v[5, 0]
            else:
                v[5, 0] *= 2
            f["values"][:] = v
            f["deltas"][:] = 0
        mixed = q is not None
        restart = mixed and name != "template"
        groups = " restart_particles=" + (".true." if restart else ".false.") + "\n"
        groups += group(1, "D01", receivers > 0, ionise)
        if receivers == 2:
            groups += group(2, "D02", True)
        if mixed:
            groups += group(2, "N01")
        if restart:
            seed(p, out / "template/part_restart_init.h5", q)
        (p / "input").write_text(inputs(steps, dt, groups, threshold, rho1))
        log = launch(p, args.build / "kinetic_main")
        if threshold is None:
            assert "profiles (T_1 and/or rho_1) will be used instead" in log
            assert math.isclose(
                float(re.search(r"rho_1\s*=\s*(\S+)", log).group(1)), rho1
            )
        assert "End of simulation" in log and log.count("After step ") == steps
        assert (p / f"jorek{steps:06d}.h5").is_file()
        # Validate the closed inventory independently of the recombination diagnostic.
        with h5py.File(p / "part_restart.h5") as h:
            weights = 0.0
            for label, g in h["groups"].items():
                live = g["i_elm"][:] > 0
                if label.startswith("D"):
                    assert np.all(g["q"][:][live] == 0)
                    weights += g["weight"][:][live].sum()
                elif restart:
                    assert live.sum() == 960

        def numbers(pattern):
            return np.array([float(s) for s in re.findall(pattern, log)])

        births = numbers(r"SANITY recombination weight :\s+(\S+)")
        prb = numbers(r"total power lost to Prb \[MW\]:\s+(\S+)")
        assert len(births) == receivers * steps and len(prb) == len(births)
        used_dt = numbers(r"used tstep_part_adj\s+:\s+(\S+)")
        assert len(used_dt) == steps and np.allclose(
            used_dt, dt, rtol=1.0e-10, atol=0.0
        )
        lost = numbers(r"Lost particles at t due to ionisation:\s+\S+\s+(\S+)")
        assert math.isclose(weights + lost.sum(), births.sum(), rel_tol=1.0e-7)
        max_q_error = 0.0
        if restart:
            for i in range(1, steps + 1):
                with h5py.File(p / f"jorek{i:06d}.h5") as f:
                    idx = 4 if two else 3
                    *_, projected = points(f, f["aux_values"][idx : idx + 1, :, 0, :])
                    np.testing.assert_allclose(projected, q, rtol=1e-8, atol=1.0e-8)
                    max_q_error = max(max_q_error, float(np.max(np.abs(projected - q))))
        settings[name] = dict(
            nD_m3=n,
            threshold=threshold,
            receivers=receivers,
            q_m3=q or 0,
            max_abs_q_error_m3=max_q_error if restart else "",
        )
        return p, weights, births, prb, lost

    if args.density_study:
        return density_study(out, case)

    def measure(test, ctrl, dt, te):
        """Integrate the difference field before summing to preserve small losses."""
        p, weights, births, prb, _ = test
        with (
            h5py.File(p / "jorek000001.h5") as f,
            h5py.File(ctrl[0] / "jorek000001.h5") as off,
        ):
            for k in ("vertex", "x", "size"):
                np.testing.assert_array_equal(f[k][:], off[k][:])
            slots = [4, 7 if two else 5]
            _, _, _, dv, y = points(f, f["values"][slots, :, 0, :])
            *_, yo = points(off, off["values"][slots, :, 0, :])
            *_, drho = points(
                f, off["values"][4:5, :, 0, :] - f["values"][4:5, :, 0, :]
            )
            vol = dv.sum()
            assert math.isclose(
                (dv * y[0]).sum() * N0, f["density_tot_t"][-1], rel_tol=1e-10
            )
            loss = (dv * drho[0]).sum() * N0
            power = (dv * (yo[0] * yo[1] - y[0] * y[1])).sum() / (
                vol * (2 / 3) * MU0 * dt
            )
        nreceivers = settings[p.name]["receivers"]
        born = births[:nreceivers].sum()
        # The 1T pressure equation also removes ion thermal energy.
        if not two:
            power -= births[0] * te * EV / (vol * dt)
        diagnostic = prb[0] * 1.0e6 / vol
        records.append(
            dict(
                case=p.name,
                dt_s=dt,
                Te_eV=te,
                **settings[p.name],
                volume_m3=vol,
                ion_loss_step1=loss,
                births_step1=born,
                ratio=born / loss,
                final_D_weight=weights,
                Prb_corr_W_m3=diagnostic,
                # Below the smoothing threshold the thermal mass matrix also
                # changes. Compare pressure only for the mixed-plasma runs.
                pressure_estimate_W_m3=power if births.size > nreceivers else "",
                births_step2=births[1] if births.size > nreceivers else "",
            )
        )
        print(
            f"{p.name:16s} gain/loss {born / loss:.8g}  continuum {diagnostic:.7g} W/m^3",
            flush=True,
        )
        return born / loss, born / (vol * dt), diagnostic, power

    for suffix, dt in (("", DT), ("_half", DT / 2)):
        off = case("off" + suffix, receivers=0, dt=dt)
        single = measure(case("one" + suffix, dt=dt), off, dt, 2)
        double = measure(case("two" + suffix, receivers=2, dt=dt), off, dt, 2)
        assert abs(single[0] - 1) < 5e-4 and math.isclose(
            double[0], 2 * single[0], rel_tol=1e-7
        )
        for label, h, expected in (
            ("floor", 1e-3, 33.94803747),
            ("lowered", 1e-5, 1.0),
        ):
            common = dict(n=1.0e16, dt=dt, threshold=h)
            off = case(label + "_off" + suffix, receivers=0, **common)
            result = measure(case(label + suffix, **common), off, dt, 2)
            assert math.isclose(result[0], expected, rel_tol=2e-5)
    case("template", q=0)
    for te in (1.7, 2.0):
        data = {}
        for pop, q, n in (
            ("neutral", 0, ND),
            ("charged", ND, ND),
            ("dense", 0, ND * 2),
        ):
            options = dict(n=n, te=te, steps=2, q=q)
            name = f"{pop}_{te}"
            test = case(name, **options)
            off = case(name + "_off", receivers=0, **options)
            result = measure(test, off, DT, te)
            data[pop] = result
            assert math.isclose(result[2], result[3], rel_tol=0.003)
            if pop == "neutral":
                baseline = test
            if pop == "charged":
                np.testing.assert_allclose(test[2], baseline[2], rtol=1.0e-10)
                np.testing.assert_allclose(test[3], baseline[3], rtol=1.0e-10)
                for i in [1, 2]:
                    field = f"jorek{i:06d}.h5"
                    with (
                        h5py.File(test[0] / field) as f,
                        h5py.File(baseline[0] / field) as g,
                    ):
                        np.testing.assert_allclose(
                            f["values"][:], g["values"][:], rtol=1e-10, atol=1e-14
                        )
        # Match the electron density with twice the D ions. Only the
        # first-step source has identical initial temperature in both runs.
        if te == 2:
            deficit = 1 - 2 * data["charged"][1] / data["dense"][1]
            assert math.isclose(deficit, 0.55311065, abs_tol=1e-6)
        else:
            assert data["charged"][2] > 0 > data["dense"][2]
            assert data["charged"][3] > 0 > data["dense"][3]

    # Positive control. Only the second push sees the projected charge.
    a = case("ion_neutral", q=0, steps=2, ionise=True)
    b = case("ion_charged", q=ND, steps=2, ionise=True)
    np.testing.assert_allclose(a[2], b[2], rtol=1.0e-10)
    assert a[4].size == b[4].size == 4 and a[4][0] == b[4][0] > 0
    assert b[4][2] > 2 * a[4][2] > 0
    print("Second D ionisation count from each log", a[4][2], b[4][2])
    with (out / "results.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    print(
        "PASS. Reproduced PART-044 and PART-045 with coupled particle and fluid steps."
    )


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
        "--density-study",
        action="store_true",
        help="Run the twenty-interval paired density controls for PART-044",
    )
    args = parser.parse_args()
    args.build = args.build.resolve()
    if not __debug__:
        parser.error("Use Python without -O so assertions run.")
    experiment(args)
