#!/usr/bin/env python3
"""Check model600 and kinetic deuterium recombination at a common plasma state."""

import argparse
import csv
import hashlib
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PIN = "963d5790afd65acc1ee8d770ae205dab9f04b2be"
MODULES = [
    "models/constants.f90",
    "grids/grid_utils/spline.f90",
    "tools/mod_interp_splinear.f90",
    "tools/mod_openadas.f90",
    "phys_module.f90",
    "models/mod_atomic_coeff_deuterium.f90",
]
FC = [
    "gfortran", "-O0", "-cpp", "-ffree-line-length-none", "-fdefault-real-8",
    "-fdefault-double-8", "-fcheck=all,no-array-temps", "-ffpe-trap=zero,invalid,overflow",
]
LIBS = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-llapack", "-lblas"]


def load_tables(work, data):
    for line in (HERE / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        target = work / name
        if data:
            shutil.copyfile(data / name, target)
        else:
            url = f"https://open.adas.ac.uk/download/adf11/{name.split('_')[0]}/{name}"
            subprocess.run(["curl", "-fsSL", url, "-o", target], check=True)
        if hashlib.sha256(target.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unexpected table contents for {name}")


def prepare(work, repo):
    def source(path):
        return subprocess.check_output(["git", "-C", repo, "show", f"{PIN}:{path}"], text=True)

    def fragment(name, path, *spans):
        lines = source(path).splitlines()
        chunks = ["\n".join(lines[first-1:last]) for first, last in spans]
        (work / f"{name}.inc").write_text("\n".join(chunks).rstrip().removesuffix("&") + "\n")

    (work / "version.h").touch()
    for path in MODULES:
        if path == "phys_module.f90":
            shutil.copyfile(HERE / path, work / path)
        else:
            (work / Path(path).name).write_text(source(path))
    shutil.copyfile(HERE / "balance.F90", work / "balance.F90")
    main = "particles/kinetic_main.f90"
    fluid = "models/model600/mod_elt_matrix_fft.f90"
    marker = "particles/mod_particle_recomb.f90"
    volume = "particles/diagnostics/mod_integrate_recomb.f90"
    fragment("smooth", "models/corr_neg_include.f90", (26, 48), (256, 278))
    fragment("global", "particles/mod_coupling_settings.f90", (75, 77))
    fragment("register", main, (224, 227))
    fragment("dispatch", main, (300, 300), (302, 305))
    fragment("charge", "particles/mod_particle_evolution.f90", (415, 415))
    fragment("rates", fluid, (1399, 1427))
    fragment("sink", fluid, (1669, 1669))
    fragment("power1", fluid, (2048, 2048))
    fragment("power2", fluid, (1911, 1911))
    fragment("birth", volume, (198, 219), (227, 227))
    fragment("periods", volume, (241, 241), (247, 247))
    fragment("weight", marker, (114, 114), (143, 143), (145, 145),
             (149, 149), (154, 158), (179, 181))


def check(work, rates_csv=None):
    modules = [Path(p).name for p in MODULES]
    subprocess.run(FC + ["-c"] + modules, cwd=work, check=True)
    objects = [Path(p).stem + ".o" for p in modules]

    def run(*flags):
        cmd = FC + list(flags) + ["balance.F90"] + objects + LIBS + ["-o", "balance"]
        subprocess.run(cmd, cwd=work, check=True)
        result = subprocess.check_output(["./balance"], cwd=work, text=True)
        rows = {}
        for line in result.splitlines():
            if line.startswith("CASE "):
                _, label, *values = line.split()
                rows[label] = tuple(map(float, values))
        return rows

    single, separate = run(), run("-DWITH_TiTe")
    assert single == separate, "1T and 2T disagree at the same electron temperature"
    print("case, ion loss, neutral births, reference loss [atoms], continuum, reference [W/m^3]")
    for name, row in single.items():
        assert len(row) == 5 and all(map(math.isfinite, row))
        print(f"{name:14s}", *(f"{value:16.9e}" for value in row))

    def close(a, b):
        return math.isclose(a, b, rel_tol=5e-12)

    for name in ("off", "cold", "cutoff"):
        assert single[name] == (0.0,) * 5
    assert single["only_second"] == single["one"]
    loss, births, ref, power, pref = single["one"]
    assert loss > 0 and close(births, loss) and close(loss, ref) and close(power, pref)
    assert single["two"][0] == loss and close(single["two"][1], 2 * loss)
    assert single["two"][3] == power
    for name in ("floor", "floor_half_dt", "threshold", "above"):
        loss, births, ref, *_ = single[name]
        assert loss > 0 and close(loss, ref)
        r = 0.1 if name.startswith("floor") else (2.0 if name == "above" else 1.0)
        smoothed = 0.5 + 0.5 * math.exp(2*r - 2) if r < 1 else r
        assert close(births / loss, (smoothed / r)**2)
    # A cold cell just above the recombination cutoff, in one cubic metre.
    loss, births, ref, *_ = single["floor_edge"]
    assert close(loss, ref) and 1.44e15 < (births - loss) / 5e-7 < 1.46e15
    assert single["combined"][0] == single["floor"][0]
    assert close(single["combined"][1], 2 * single["floor"][1])
    for name in ("floor", "two"):
        for j in range(3):
            assert close(single[name][j], 2 * single[name + "_half_dt"][j])
    # At fixed D density the pinned rates ignore q, including the pressure
    # term. The mixed reference uses the total electron density instead.
    sweeps = {
        2.0: [(0, "one"), (0.05, "mixed_05pct"), (0.1, "mixed_10pct"),
              (0.2, "mixed_20pct"), (0.3, "mixed_30pct"), (1, "mixed")],
        1.7: [(0, "pure_cool"), (0.05, "cool_05pct"), (0.1, "cool_10pct"),
              (0.2, "cool_20pct"), (0.299, "cool_299"), (0.3, "cool_30pct"),
              (1, "mixed_cool")],
    }
    rates = []
    for te, cases in sweeps.items():
        base, _, ref0, p0, pref0 = single[cases[0][1]]
        assert close(base, ref0) and close(p0, pref0)
        previous = 0
        for ratio, name in cases:
            loss, births, ref, power, pref = single[name]
            assert close(loss, births) and loss == base and power == p0
            assert ref > previous
            previous = ref
            deficit = 100 * (1 - loss / ref)
            if ratio:
                assert deficit > 0 and not close(power, pref)
            if ratio == 0.05:
                assert 5.5 < deficit < 5.7
            if ratio == 0.3:
                assert 26.2 < deficit < 26.9
            rates.append((name, te, ratio, loss / 5e-7, ref / 5e-7, deficit, power, pref))
    assert 55.30 < 100 * (1 - single["mixed"][0] / single["mixed"][2]) < 55.32
    loss, births, ref, power, pref = single["mixed_hot"]
    assert close(loss, births) and ref > loss > 0 and not close(power, pref)

    # At common ne and Te scale the pure-D control by n_D/ne. Near
    # cancellation test absolute W/m^3, since relative errors diverge.
    for name, control, ratio in (("cool_299", "dense_299", 0.299),
                                 ("cool_30pct", "dense_300", 0.300),
                                 ("mixed_cool", "pure_dense", 1.0)):
        loss, births, ref, power, pref = single[control]
        assert close(loss, births) and close(loss, ref)
        assert math.isclose(power, pref, rel_tol=5e-12, abs_tol=1e-9)
        assert close((1 + ratio) * single[name][2], loss)
        assert math.isclose((1 + ratio) * single[name][4], power,
                            rel_tol=5e-12, abs_tol=1e-9)
    assert 0.0586 < single["cool_299"][4] < 0.0587
    assert -0.0494 < single["cool_30pct"][4] < -0.0493
    assert single["mixed_cool"][3] > 0 > single["mixed_cool"][4]
    # Hold ne and Te fixed. The mixed reference scales with the number
    # of D ions, so pure D provides an independent equal-ne control.
    base, _, ref0, p0, pref0 = single["xpr_q00"]
    assert close(base, ref0) and close(p0, pref0)
    for pct in (10, 15, 20, 30):
        loss, births, ref, power, pref = single[f"xpr_q{pct}"]
        fraction = 1 - pct / 100
        assert close(loss, births) and 0 < loss < ref
        assert close(ref, base * fraction) and close(pref, p0 * fraction)
        assert pref < power < 0
    if rates_csv is not None:
        with rates_csv.open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(("case", "Te_eV", "q_over_nD", "rate_code_m-3_s-1",
                             "rate_ref_m-3_s-1", "shortfall_pct",
                             "continuum_code_W_m-3", "continuum_ref_W_m-3"))
            for name, te, ratio, *values in rates:
                writer.writerow((name, te, ratio, *(f"{v:.10g}" for v in values)))
    print("PASS 1T and 2T reproduce the pinned source differences and all controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path, help="Local JOREK repository containing the pinned revision")
    parser.add_argument("data", type=Path, nargs="?", help="96_h ADF11 directory. Omit to download.")
    parser.add_argument("--rates-csv", type=Path, help="Write the PART-045 fixed-deuterium charge sweep")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python without -O so the numerical assertions run.")
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)
        prepare(path, args.repo)
        load_tables(path, args.data)
        check(path, args.rates_csv)
