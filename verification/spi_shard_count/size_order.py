"""Reorder one file of 20 relative SPI radii and measure the stored species totals.

Needs NumPy, h5py, a model600 executable as used by run_model.py, and
acd89_ar.dat, scd89_ar.dat, acd96_ne.dat, scd96_ne.dat in the tables directory.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

import h5py
import numpy as np


def run_case(name, radii, gas, model, args):
    folder = args.output / f"{gas}{model}_{name}"
    folder.mkdir()
    content = args.input.read_text()
    for before, after in [
        ("imp_type='Ar'", f"imp_type='{gas}'"),
        ("spi_quantity_bg=1.9d20", "spi_quantity_bg=1.d19"),
        ("spi_shard_file='none'", "spi_shard_file='sizes'"),
        ("spi_abl_model=3", f"spi_abl_model={model}"),
    ]:
        assert content.count(before) == 1
        content = content.replace(before, after)
    (folder / "input").write_text(content)
    (folder / "sizes").write_text(" ".join(map(str, radii)) + "\n")
    for prefix in ("acd", "scd"):
        suffix = "89_ar" if gas == "Ar" else "96_ne"
        path = args.tables / f"{prefix}{suffix}.dat"
        shutil.copyfile(path, folder / path.name)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", OMP_STACKSIZE="128M", OMPI_MCA_btl="self")
    with (folder / "input").open() as inp, (folder / "logfile").open("w") as log:
        subprocess.run([args.executable.resolve()], cwd=folder, stdin=inp, stdout=log,
                       stderr=subprocess.STDOUT, env=env, check=True, timeout=180)
    results = []
    for t in range(4):
        with h5py.File(folder / f"jorek{t:06d}.h5") as h:
            f = h["spi_species_arr"][:].ravel()
            r = h["spi_radius_arr"][:].ravel()
            abl = h["spi_abl_arr"][:].ravel()
            val = h["values"][:]
            assert np.isfinite(val).all() and f.shape == r.shape == abl.shape == (20,)
            atoms = (4 * math.pi / 3) * 6.0e28 * r**3
            q_imp = f @ atoms
            q_D = (1 - f) @ atoms
            if t > 0:
                # The cold test isolates deposition. Check that radiation and the
                # reported ionization energy remain inactive throughout the run.
                for field in ("xtime_E_ion", "xtime_rad_power", "xtime_rad_cooling_power"):
                    assert np.all(h[field][:] == 0.0), (name, field, t)
            if t == 0:
                assert np.allclose(r / r.min(), radii, rtol=1e-12, atol=0)
                assert math.isclose(q_imp + q_D, 2e19, rel_tol=1e-12)
                if gas == "Ne" and model == 3:
                    assert np.all(f == 0.5)
                else:
                    assert np.array_equal(f, [1.] * 10 + [0.] * 10)
                # Compare the radii stored by JOREK with the requested size distribution.
                expected = 2e19 * (f @ np.power(radii, 3)) / sum(v**3 for v in radii)
                assert math.isclose(q_imp, expected, rel_tol=1e-12)
            rho = np.max(np.abs(val[8, 0, 0, :]))
            results.append((q_imp, q_D, f @ abl, rho))
            assert (rho == 0) if t < 2 else (rho > 0)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("output", type=Path, help="new directory for the nine cases")
    parser.add_argument("--input", type=Path, default=Path(__file__).with_name("input"))
    args = parser.parse_args()
    args.output.mkdir()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["species", "model", "file_order", "step", "impurity_atoms",
                  "D_atoms", "impurity_ablation_atoms_per_s", "max_abs_nodal_rho_imp"])
    for gas, model in [("Ar", 3), ("Ne", 2), ("Ne", 3)]:
        cases = []
        for name, sizes in [("ascending", [1] * 10 + [2] * 10),
                            ("balanced", [1, 2] * 10),
                            ("descending", [2] * 10 + [1] * 10)]:
            data = run_case(name, sizes, gas, model, args)
            cases.append(data)
            for t, vals in enumerate(data):
                out.writerow([gas, model, name, t, *(f"{v:.12e}" for v in vals)])
        q = np.array(cases)
        assert np.allclose(q[1, 0, :2], 1e19, rtol=1e-12)
        if gas == "Ne" and model == 3:
            assert np.allclose(q, q[1], rtol=1e-9, atol=0)
        else:
            assert math.isclose(q[2, 0, 0] / q[0, 0, 0], 8., rel_tol=1e-12)
            exponent = 4/3 if gas == "Ar" else 1.44
            assert math.isclose(q[2, 1, 2] / q[0, 1, 2], 2**exponent, rel_tol=1e-12)
            assert q[2, 2, 3] > 2 * q[0, 2, 3]


if __name__ == "__main__":
    main()
