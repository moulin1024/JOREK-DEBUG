"""Measure the first D-only X-point interval, changing only the line integral in each pair."""
import argparse
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kinetic_wall_flux"))
from wall import prepare, run, save


def pair(args, text, case, initial, boundary, original, control):
    rows = []
    for mode, exe in (("original", original), ("control", control)):
        name = f"{boundary}-{mode}"
        events = run(args, text, case, initial, name, exe.resolve(), 1)
        log = (args.output / f"{case}-{name}" / "logfile").read_text()
        assert "End of simulation" in log and log.count("After step ") == 1
        substeps = int(re.search(r"nstep_inner_loop\s+:\s+(\d+)", log)[1])
        dt = float(re.search(r"used tstep_part_adj\s+:\s+(\S+)", log)[1])
        ions = float(re.search(r"Lost particles at t due to ionisation:\s+\S+\s+(\S+)", log)[1])
        power = float(re.search(r"Lost energy \[W\] at t due to radiation:\s+\S+\s+(\S+)", log)[1])
        rows.append(dict(case=case, wall=boundary, mode=mode, substeps=substeps, dt_part_s=dt,
                         recycled_D_s=events[0][1], ionised_D=ions, line_W=power))
        print(rows[-1], flush=True)
    for field in ("recycled_D_s", "ionised_D", "substeps", "dt_part_s"):
        assert rows[0][field] == rows[1][field]
    assert rows[1]["line_W"] < rows[0]["line_W"]
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "control", "tables", "output"):
        parser.add_argument(name, type=Path)
    for key in ("side", "clip"):
        parser.add_argument("--" + key, type=Path, nargs=2, metavar=("ORIGINAL_EXE", "CONTROL_EXE"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    args.fluid = args.repo.resolve() / "jorek_model600"
    text = (args.repo / "reg_tests/testcases/particle_imp_xpoint_600/input").read_text()
    rows = []
    for case in ("unrelaxed", "warm"):
        initial = prepare(args, text, case)
        rows.extend(pair(args, text, case, initial, "native",
                         args.repo / "kinetic_main", args.control / "kinetic_main"))
        if case == "warm":
            for key in ("side", "clip"):
                binaries = getattr(args, key)
                if binaries:
                    rows.extend(pair(args, text, case, initial, key, *binaries))
    save(args.output / "residence_xpoint.csv", rows)


if __name__ == "__main__":
    main()
