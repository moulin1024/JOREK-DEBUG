#!/usr/bin/env python3
"""Measure the ion inventory gained per neutral lost in a model600 pulse (PART-047)."""

import argparse
import csv
from pathlib import Path
import re
import shutil
import sys

import h5py
import numpy as np

# Reuse the PART-044 mesh, normalisation, table checks, and Gauss reconstruction.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kinetic_recombination"))
from coupled import (
    BOUNDARIES,
    EV,
    HERE,
    MU0,
    N0,
    TIME,
    group,
    launch,
    load_tables,
    points,
)

H = 20e-6
DT_PARTICLE = 5e-7
PUFF = 1e15
STEPS = 14
TEMPLATE = (HERE / "circular.in").read_text()


def read_number(s):
    # Fortran E output can omit the E for exponents exceeding two digits.
    return float(re.sub(r"(?<=\d)([+-]\d{3})$", r"E\1", s))


def inputs(scheme, ratio, steps, groups):
    return TEMPLATE.replace("implicit Euler", scheme).format(
        tstep=f"{H / TIME},{ratio * H / TIME}" if steps else H / TIME,
        steps=f"3,{steps - 3}" if steps else 0,
        dt=DT_PARTICLE,
        threshold=1e-3,
        boundaries=BOUNDARIES,
        restart=".true." if steps else ".false.",
        groups=groups,
    )


def initial_state(args):
    p = args.output / "initial"
    p.mkdir(parents=True)
    load_tables(p, args.tables)
    (p / "input").write_text(inputs("implicit Euler", 1, 0, ""))
    launch(p, args.build / "jorek_model600")
    with h5py.File(p / "jorek_restart.h5", "r+") as f:
        v = f["values"][:]
        assert v.shape in ((7, 4, 1, 72), (8, 4, 1, 72))
        assert f["central_density"][0] == 1
        two = v.shape[0] == 8
        v[4:] = 0
        v[4, 0] = 0.5
        v[5, 0] = 100 * MU0 * EV * N0
        if two:
            v[7, 0] = v[5, 0]
        else:
            v[5, 0] *= 2
        f["values"][:] = v
        f["deltas"][:] = 0
    return "2T" if two else "1T"


def pulse(args, build_type, scheme, ratio):
    p = args.output / f"{scheme.split()[0]}-{ratio}"
    p.mkdir()
    initial = args.output / "initial"
    for src in [initial / "jorek_restart.h5", *initial.glob("*96_h.dat")]:
        shutil.copyfile(src, p / src.name)
    # The trapezoid has area PUFF. Only the third fluid step samples its plateau.
    groups = group(1, "D01", ionise=True).replace(
        "use_kin_puffing=.false.", "use_kin_puffing=.true."
    )
    groups += f"""
 restart_particles=.false.
 valves(1)%type='poly'
 valves(1)%poly_R=9.6,10.4,9.6,10.4
 valves(1)%poly_Z=0.4,0.4,-0.4,-0.4
 part_group_configs(1)%puff_ctrl(1)%times={H * 2.0001},{H * 2.0100},{H * 3},{H * 3.0101}
 part_group_configs(1)%puff_ctrl(1)%rates=0,{PUFF / H},{PUFF / H},0
 part_group_configs(1)%puff_ctrl(1)%supers_num_puff=384
 """
    (p / "input").write_text(inputs(scheme, ratio, STEPS, groups))
    log = launch(p, args.build / "kinetic_main")
    assert "End of simulation" in log and log.count("After step ") == STEPS
    assert re.search(r'time_evol_scheme\s*=\s*"' + scheme + '"', log)
    puffed = re.findall(r"Total Weight\s*=\s*(\S+)", log)
    assert len(puffed) == 1 and read_number(puffed[0]) == PUFF
    reported = re.findall(
        r"Lost particles at t due to ionisation:\s+(\S+)\s+(\S+)", log
    )
    assert len(reported) == STEPS
    times, losses = np.array([[read_number(t), read_number(v)] for t, v in reported]).T
    intervals = np.array([H] * 3 + [ratio * H] * (STEPS - 3))
    np.testing.assert_allclose(times, intervals.cumsum(), rtol=1e-6)
    live_D = np.array(
        [read_number(s) for s in re.findall(r"REMAINING \(START\)\s*:\s*(\S+)", log)]
    )
    assert len(live_D) == STEPS
    # The conservation diagnostic sums actual marker weights after the fluid update.
    injected = np.zeros(STEPS)
    injected[2] = PUFF
    if args.fixed_us:
        # The six-digit log rounds losses independently. Recover the transfer
        # from nine-digit marker sums in this closed, single-puff experiment.
        measured = injected - np.diff(live_D, prepend=0.0)
        np.testing.assert_allclose(losses, measured, rtol=6e-6, atol=1e-10 * PUFF)
        losses = measured
        assert 0.9 < losses[2] / PUFF < 1 and losses[3] > 0
    else:
        np.testing.assert_allclose(
            live_D + losses.cumsum(), injected.cumsum(), rtol=1e-8
        )
        np.testing.assert_allclose(
            losses / PUFF, injected / PUFF, rtol=1e-8, atol=1e-12
        )
    with h5py.File(p / "part_restart.h5") as h:
        g = h["groups/D01"]
        live = g["i_elm"][:] > 0
        remaining = g["weight"][:][live].sum()
    assert 0 <= remaining < 1e-12 * PUFF
    assert abs(remaining + losses.sum() - PUFF) < 1e-8 * PUFF

    records = []
    increment = prediction = projected_sum = 0.0
    for i, dt in enumerate(intervals, 1):
        with h5py.File(p / f"jorek{i:06d}.h5") as f:
            np.testing.assert_allclose(f["tstep"][0] * TIME, dt, rtol=1e-10, atol=0)
            fields = np.stack([f["values"][4, :, 0, :], f["aux_values"][0, :, 0, :]])
            *_, dv, (rho, source) = points(f, fields)
            ions = ((rho - 0.5) * dv).sum() * N0
            projected = (source * dv).sum() * N0 * dt / TIME
            assert abs((rho * dv).sum() * N0 - f["density_tot_t"][-1]) < 1e-6 * PUFF
        r = ratio if i == 4 else 1.0
        zeta = r / (1 + r) if scheme == "Gears" else 0
        expected = losses[i - 1]
        if args.history_control:
            previous = losses[i - 2] if i > 1 else 0
            expected = (1 + zeta) * expected - zeta * r * previous
            assert abs(ions - losses[:i].sum()) < 2e-6 * PUFF
        assert abs(projected - expected) < 1e-8 * PUFF
        projected_sum += projected
        increment = (projected + zeta * r * increment) / (1 + zeta)
        prediction += increment
        assert abs(ions - prediction) < 2e-6 * PUFF, (p, i, ions, prediction)
        if args.fixed_us and scheme == "Gears" and not args.history_control:
            # At constant h the cumulative transfer error through n is -D_n/2.
            prior = float(records[-1]["gain_over_puff"]) * PUFF if records else 0
            assert abs(ions - losses[:i].sum() + (ions - prior) / 2) < 2e-6 * PUFF
        records.append(
            dict(
                build=build_type,
                scheme=scheme,
                ratio=ratio,
                step=i,
                dt_us=f"{dt * 1e6:g}",
                lost_D=f"{losses[i - 1]:.12g}"
                if args.fixed_us
                else f"{losses[i - 1]:.6g}",
                live_D=f"{live_D[i - 1]:.9g}",
                projected_D=f"{projected:.12g}",
                gain_over_puff=f"{ions / PUFF:.10f}",
                recurrence_over_puff=f"{prediction / PUFF:.10f}",
            )
        )
    if not args.history_control:
        assert abs(PUFF - remaining - projected_sum) < 1e-8 * PUFF
    print(
        build_type,
        scheme,
        ratio,
        "step 3",
        records[2]["gain_over_puff"],
        f"step {STEPS}",
        records[-1]["gain_over_puff"],
        flush=True,
    )
    return records


def main():
    global H, DT_PARTICLE, STEPS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "build", type=Path, help="directory with jorek_model600 and kinetic_main"
    )
    parser.add_argument(
        "tables", type=Path, help="directory with five 96_h ADAS tables"
    )
    parser.add_argument("output", type=Path, help="fresh directory for all runs")
    parser.add_argument(
        "--history-control",
        action="store_true",
        help="Run only with the diagnostic Gears source change in control.md",
    )
    parser.add_argument(
        "--fixed-us",
        type=float,
        choices=(2.246, 2.0),
        help="Fixed fluid interval in microseconds for the publication sensitivity test",
    )
    args = parser.parse_args()
    if args.fixed_us:
        H, DT_PARTICLE, STEPS = args.fixed_us * 1e-6, 20e-9, 102
    if not __debug__:
        parser.error("Use Python without -O so assertions run.")
    args.build = args.build.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    build_type = initial_state(args)
    rows = []
    schemes = ("Gears",) if args.history_control else ("Gears", "implicit Euler")
    ratios = (1,) if args.fixed_us else (0.1, 1, 2)
    for scheme in schemes:
        for ratio in ratios:
            rows.extend(pulse(args, build_type, scheme, ratio))
    with (args.output / "results.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(
        "PASS. Verified the Gears history control."
        if args.history_control
        else "PASS. Reproduced PART-047 and the Euler controls."
    )


if __name__ == "__main__":
    main()
