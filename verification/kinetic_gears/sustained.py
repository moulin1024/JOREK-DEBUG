#!/usr/bin/env python3
"""Compare model600 ion transfer for a sustained puff and the PART-047 pulse."""

import argparse
import csv
from pathlib import Path
import re
import shutil

import h5py
import numpy as np

from pulse import (
    BOUNDARIES,
    DT_PARTICLE,
    H,
    N0,
    PUFF,
    TEMPLATE,
    TIME,
    group,
    initial_state,
    launch,
    points,
    pulse,
    read_number,
)

CN = "Crank-Nicholson"  # input spelling
DOSE = 8 * PUFF


def sustained(args, build_type, scheme, ratio):
    # Two empty intervals, four active intervals, another 80 us of puffing,
    # then eleven intervals with no injection for the Gears history to decay.
    after = int(4 / ratio)
    intervals = np.array([H] * 6 + [ratio * H] * (after + 11))
    run = args.output / f"sustained-{scheme}-{ratio}"
    run.mkdir()
    initial = args.output / "initial"
    for src in [initial / "jorek_restart.h5", *initial.glob("*96_h.dat")]:
        shutil.copyfile(src, run / src.name)
    groups = group(1, "D01", ionise=True).replace(
        "use_kin_puffing=.false.", "use_kin_puffing=.true."
    )
    # JOREK samples the rate at the end of each interval. Check realised
    # weights below instead of assuming exact integration of the short ramps.
    groups += f"""
 restart_particles=.false.
 valves(1)%type='poly'
 valves(1)%poly_R=9.6,10.4,9.6,10.4
 valves(1)%poly_Z=0.4,0.4,-0.4,-0.4
 part_group_configs(1)%puff_ctrl(1)%times=0,{2.0001 * H},{2.01 * H},{10 * H},{10.01 * H}
 part_group_configs(1)%puff_ctrl(1)%rates=0,0,{PUFF / H},{PUFF / H},0
 part_group_configs(1)%puff_ctrl(1)%supers_num_puff=64
 """
    text = TEMPLATE.replace("implicit Euler", scheme).format(
        tstep=f"{H / TIME},{ratio * H / TIME}",
        steps=f"6,{after + 11}",
        dt=DT_PARTICLE,
        threshold=1e-3,
        boundaries=BOUNDARIES,
        restart=".true.",
        groups=groups,
    )
    (run / "input").write_text(text)
    log = launch(run, args.build / "kinetic_main")
    assert "End of simulation" in log and log.count("After step ") == len(intervals)
    assert re.search(r'time_evol_scheme\s*=\s*"' + scheme + '"', log)

    injected = np.zeros(len(intervals))
    injected[2:-11] = [
        read_number(x) for x in re.findall(r"Total Weight\s*=\s*(\S+)", log)
    ]
    np.testing.assert_allclose(
        injected[2:-11], intervals[2:-11] * (PUFF / H), rtol=1e-10
    )
    remaining = np.array(
        [read_number(x) for x in re.findall(r"REMAINING \(START\)\s*:\s*(\S+)", log)]
    )
    lost = injected - np.diff(remaining, prepend=0.0)
    pairs = re.findall(r"Lost particles at t due to ionisation:\s+(\S+)\s+(\S+)", log)
    times, reported = np.array([[read_number(t), read_number(w)] for t, w in pairs]).T
    np.testing.assert_allclose(times, intervals.cumsum(), rtol=1e-6)
    np.testing.assert_allclose(lost, reported, rtol=6e-6, atol=1e-10 * DOSE)
    with h5py.File(run / "part_restart.h5") as h:
        d = h["groups/D01"]
        assert d["weight"][:][d["i_elm"][:] > 0].sum() < 1e-12 * DOSE
    assert abs(lost.sum() - DOSE) < 1e-10 * DOSE

    rows = []
    increment = predicted = cumulative = 0.0
    for i, dt in enumerate(intervals, 1):
        with h5py.File(run / f"jorek{i:06d}.h5") as f:
            np.testing.assert_allclose(f["tstep"][0] * TIME, dt, rtol=1e-10, atol=0)
            fields = np.stack([f["values"][4, :, 0, :], f["aux_values"][0, :, 0, :]])
            *_, dv, (rho, source) = points(f, fields)
            ions = ((rho - 0.5) * dv).sum() * N0
            projected = (source * dv).sum() * N0 * dt / TIME
        r = ratio if i == 7 else 1.0
        zeta = r / (1 + r) if scheme == "Gears" else 0
        increment = (projected + zeta * r * increment) / (1 + zeta)
        predicted += increment
        cumulative += projected
        assert abs(projected - lost[i - 1]) < 1e-8 * DOSE
        assert abs(ions - predicted) < 2e-6 * DOSE, (run, i, ions, predicted)
        rows.append(
            dict(
                build=build_type,
                scheme=scheme,
                ratio=ratio,
                step=i,
                dt_us=f"{dt * 1e6:g}",
                injected_D=f"{injected[i - 1]:.12g}",
                live_D=f"{remaining[i - 1]:.9g}",
                lost_D=f"{lost[i - 1]:.12g}",
                projected_D=f"{projected:.12g}",
                cumulative_projected_D=f"{cumulative:.12g}",
                ion_gain=f"{ions:.12g}",
                recurrence_gain=f"{predicted:.12g}",
                error_over_dose=f"{(ions - cumulative) / DOSE:.10f}",
            )
        )
    assert abs(cumulative - DOSE) < 1e-8 * DOSE
    print(
        build_type,
        scheme,
        ratio,
        "final excess / dose",
        rows[-1]["error_over_dose"],
        flush=True,
    )
    return rows


def save(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "build", type=Path, help="directory with jorek_model600 and kinetic_main"
    )
    parser.add_argument(
        "tables", type=Path, help="directory with five 96_h ADAS tables"
    )
    parser.add_argument("output", type=Path, help="fresh directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python without -O so assertions run.")
    args.build = args.build.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    build_type = initial_state(args)
    rows = []
    for ratio in (1, 2, 0.5):
        for scheme in ("Gears", CN):
            rows.extend(sustained(args, build_type, scheme, ratio))
    save(args.output / f"sustained_{build_type}.csv", rows)

    # Reuse the original pulse driver without changing its published outputs.
    args.fixed_us = None
    args.history_control = False
    rows = []
    for ratio in (0.1, 1, 2):
        rows.extend(pulse(args, build_type, CN, ratio))
    save(args.output / f"pulse_cn_{build_type}.csv", rows)


if __name__ == "__main__":
    main()
