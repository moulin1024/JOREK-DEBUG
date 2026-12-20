#!/usr/bin/env python3
"""Compile isolated JOREK terms for RMHD-039, FMHD-022 and PART-043."""

import argparse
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
    "tools/mod_coronal.f90",
    "phys_module.f90",
    "models/mod_atomic_coeff_deuterium.f90",
]
FC = [
    "gfortran",
    "-O0",
    "-cpp",
    "-ffree-line-length-none",
    "-fdefault-real-8",
    "-fdefault-double-8",
    "-fcheck=all,no-array-temps",
    "-ffpe-trap=zero,invalid,overflow",
]
LIBS = (
    ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-llapack", "-lblas"]
)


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


def prepare(repo, work):
    def source(path):
        return subprocess.check_output(
            ["git", "-C", repo, "show", f"{PIN}:{path}"], text=True
        )

    def extract(lines, start, end=None):
        return "\n".join(lines[start - 1 : end or start]).rstrip() + "\n"

    def include(name, text):
        (work / f"{name}.inc").write_text(text.rstrip().removesuffix("&") + "\n")

    (work / "version.h").touch()
    for path in MODULES:
        if path == "phys_module.f90":
            shutil.copyfile(HERE / path, work / path)
        else:
            (work / Path(path).name).write_text(source(path))
    for driver in ("model600.F90", "model750.F90", "kinetic.F90"):
        shutil.copyfile(HERE / driver, work / driver)

    reduced = source("models/model600/mod_elt_matrix_fft.f90").splitlines()
    full = source("models/model750/mod_elt_matrix_fft.f90").splitlines()
    kinetic = source("particles/mod_particle_evolution.f90").splitlines()
    # RMHD-039. Leave both external density factors and the reaction rows intact.
    call = extract(reduced, 1357, 1358)
    assert call.count(", r0, rn0,") == 1
    include("call_original", call)
    include("call_reference", call.replace(", r0, rn0,", ", ne, rn0,"))
    include("plasma", extract(reduced, 1668, 1669))
    include("neutral", extract(reduced, 2154, 2155))
    # FMHD-022. Hold mass ratio, temperature and logarithm fixed across rates.
    include("exchange", extract(full, 1353, 1372))
    include("ion", extract(full, 1912))
    include("electron", extract(full, 1941))
    include("composition", extract(full, 5138) + extract(full, 5151))
    include("mixture", extract(reduced, 5522, 5540))
    # PART-043. Prescribe the projected charge and random draw. Keep the CCD
    # lookup at electron density, changing only the event probability.
    include(
        "initial",
        extract(kinetic, 374, 380) + extract(kinetic, 390) + extract(kinetic, 415),
    )
    cx = extract(kinetic, 462, 466)
    assert cx.count("exp(-cx_rate * n_e *") == 1
    include("pinned", cx)
    include("hydrogen", cx.replace("exp(-cx_rate * n_e *", "exp(-cx_rate * n_i *"))
    include("feedback", extract(kinetic, 469, 490) + extract(kinetic, 504, 512))
    include("sampling", extract(source("tools/mod_sampling.f90").splitlines(), 89, 100))


def check(work):
    subprocess.run(FC + ["-c"] + [Path(p).name for p in MODULES], cwd=work, check=True)
    objects = [p.name for p in work.glob("*.o")]

    def run(driver, *options):
        cmd = FC + list(options) + [driver + ".F90"] + objects + LIBS + ["-o", "probe"]
        subprocess.run(cmd, cwd=work, check=True)
        return subprocess.check_output(["./probe"], cwd=work, text=True)

    print(run("model600"))
    print("Ar mass fraction, ne, model750, mixture (same log), ratio")
    print(run("model750"))
    print("PASS FMHD-022 including equal temperatures and pressure-row cancellation")
    print(
        "Case, ni, ne, CCD, P(code), P(reference), v3, momentum feedback, energy feedback in eV"
    )

    def sample(*flags):
        output = run("kinetic", *flags)
        assert "Warning: CCD" in output
        print(flags or "1T pinned", "with general CCD warning")
        print("\n".join(output.splitlines()[-4:]))
        return [list(map(float, row.split())) for row in output.splitlines()[-3:]]

    base = sample()
    two_temp = sample("-DWITH_TiTe")
    assert base == two_temp
    assert base[1][4] > base[1][5] and math.isclose(base[1][-1], -5, abs_tol=1e-5)
    rows = sample("-DHYDROGEN_PARTNERS")
    two_temp = sample("-DHYDROGEN_PARTNERS", "-DWITH_TiTe")
    assert rows == two_temp
    assert base[0] == rows[0] and base[2] == rows[2]
    assert base[1][3] == rows[1][3] and rows[1][-1] == 0
    assert all(row[4] == row[5] for row in rows)
    print("PASS PART-043 including pure controls and 1T/2T feedback")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "repo", type=Path, help="Local JOREK repository containing the pin"
    )
    parser.add_argument(
        "data", type=Path, nargs="?", help="ADF11 directory. Omit to download."
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python without -O so the numerical assertions run.")
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)
        prepare(args.repo, path)
        load_tables(path, args.data)
        check(path)
