"""Run two fresh model600 cases and measure their saved species and fluid fields."""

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


def run_case(name, q, exe, tables, out):
    d = out / name
    d.mkdir()
    template = Path(__file__).with_name("input").read_text()
    assert template.count("spi_quantity=1.d19,") == 1
    (d / "input").write_text(
        template.replace("spi_quantity=1.d19,", f"spi_quantity={q:.17e},")
    )
    for filename in ["acd89_ar.dat", "scd89_ar.dat"]:
        shutil.copyfile(tables / filename, d / filename)
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_STACKSIZE="128M",
        OMPI_MCA_btl="self",
    )
    with (d / "input").open() as inp, (d / "logfile").open("w") as log:
        subprocess.run(
            [exe],
            cwd=d,
            stdin=inp,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=env,
            check=True,
            timeout=180,
        )
    for step in range(4):
        with h5py.File(d / f"jorek{step:06d}.h5") as h:
            species = h["spi_species_arr"][:].ravel()
            radii = h["spi_radius_arr"][:].ravel()
            rates = h["spi_abl_arr"][:].ravel()
            assert species.shape == radii.shape == rates.shape == (20,)
            assert np.all((species == 0) | (species == 1))
            if step == 0:
                assert np.all(radii == radii[0])
            atoms = (4 * math.pi / 3) * 6.0e28 * radii**3
            argon, deuterium = np.dot(species, atoms), np.dot(1 - species, atoms)
            if step == 0:
                assert math.isclose(argon + deuterium, q + 1.9e20, rel_tol=1.0e-12)
            rho = h["values"][8, 0, 0, :]  # model600 2T, n_tor=1, impurity mass density
            assert np.isfinite(rho).all()
            yield [
                name,
                format(q, ".17e"),
                step,
                int(species.sum()),
                format(argon, ".12e"),
                format(deuterium, ".12e"),
                format(np.dot(species, rates), ".12e"),
                format(np.max(np.abs(rho)), ".12e"),
            ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("output", type=Path, help="new directory for both calculations")
    args = parser.parse_args()
    args.output.mkdir()
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(
        [
            "case",
            "requested_Ar_atoms",
            "step",
            "Ar_shards",
            "remaining_Ar_atoms",
            "remaining_D_atoms",
            "Ar_ablation_atoms_per_s",
            "max_abs_nodal_rho_imp",
        ]
    )
    for name, q in [("exact", 1.0e19), ("next", math.nextafter(1.0e19, math.inf))]:
        rows.writerows(
            run_case(name, q, args.executable.resolve(), args.tables, args.output)
        )


if __name__ == "__main__":
    main()
