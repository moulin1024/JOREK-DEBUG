"""Measure neutral line cooling at fixed fluid step with a matched source control."""
import argparse
import csv
import math
from pathlib import Path
import re
import shutil

import h5py
import numpy as np

from coupled import BOUNDARIES, DT, EV, HERE, MU0, N0, TIME, group, launch, points
from run import load_tables
from temperature import SCALE, seed


def experiment(args):
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    initial = out / "initial"
    initial.mkdir()
    load_tables(initial, args.tables)
    template = (HERE / "circular.in").read_text()

    def inputs(steps, groups, substeps=1):
        return template.format(
            tstep=DT / TIME, steps=steps, restart=".true." if steps else ".false.",
            dt=DT / substeps, threshold=1e-3, boundaries=BOUNDARIES, groups=groups,
        )

    (initial / "input").write_text(inputs(0, ""))
    launch(initial, args.build / "jorek_model600")
    with h5py.File(initial / "jorek_restart.h5") as f:
        assert f["values"].shape in ((7, 4, 1, 72), (8, 4, 1, 72))
        assert f["central_density"][0] == 1
        two = f["values"].shape[0] == 8
    model = "2T" if two else "1T"
    rows = []

    def case(name, density, te, substeps=1, mode="original"):
        p = out / name
        p.mkdir()
        for src in initial.glob("*96_h.dat"):
            shutil.copyfile(src, p / src.name)
        shutil.copyfile(initial / "jorek_restart.h5", p / "jorek_restart.h5")
        with h5py.File(p / "jorek_restart.h5", "r+") as f:
            v = f["values"][:]
            v[4:] = 0
            v[4, 0] = density / N0
            v[5, 0] = te * SCALE * (1 if two else 2)
            if two:
                v[7, 0] = te * SCALE
            f["values"][:] = v
            f["deltas"][:] = 0
        restart = name != "template"
        if restart:
            inventory = seed(p, out / "template/part_restart_init.h5")
        groups = " restart_particles=" + (".true." if restart else ".false.") + "\n"
        groups += group(1, "D01", False, mode != "light_only")
        if mode != "ion_only":
            groups = groups.replace("use_kin_radiation=.false.", "use_kin_radiation=.true.")
        repeated = name.startswith("pulse")
        steps = 6 if repeated else 1
        if repeated:
            with h5py.File(p / "part_restart.h5", "r+") as h:
                for key in ("weight", "average_weight"):
                    h["groups/D01/" + key][:] *= 100
            shutil.copyfile(p / "part_restart.h5", p / "seed.h5")
            inventory *= 100
        text = inputs(steps, groups, substeps)
        if substeps == 500:
            # Exercise the actual 1 ns preset, avoiding roundoff in DT / 500.
            text = re.sub(r"(?m)^  tstep_particles=.*$", "", text)
        if mode == "preset_kill":
            text = text.replace("part_kill_ratio=0.d0", "")
        (p / "input").write_text(text)
        build = args.control if mode == "control" else args.build
        log = launch(p, build / "kinetic_main")
        assert "End of simulation" in log and log.count("After step ") == steps
        if not restart:
            return
        assert int(re.search(r"nstep_inner_loop\s+:\s+(\d+)", log)[1]) == substeps
        if repeated:
            powers = re.findall(r"Lost energy \[W\] at t due to radiation:\s+\S+\s+(\S+)", log)
            assert len(powers) == steps
            series = []
            for step, power in enumerate(powers, 1):
                with h5py.File(p / f"jorek{step:06}.h5") as f:
                    *_, dv, values = points(f, f["values"][[4, 7 if two else 5], :, 0, :])
                    rho, temp = values
                    gain = (dv * (rho - density / N0)).sum() * N0
                    heat = (dv * rho * temp).sum() * 1.5 / MU0
                    mean = heat / (dv * rho).sum() / (1.5 * EV * N0 * (1 if two else 2))
                    series.append(dict(model=model, mode=mode, step=step, time_s=step * DT,
                                       line_J=float(power)*DT, initial_D=inventory, fluid_gain=gain,
                                       mean_Te_eV=mean, heat_J=heat))
            return series
        with h5py.File(p / "part_restart.h5") as f:
            g = f["groups/D01"]
            live = g["i_elm"][:] > 0
            assert live.sum() == 960
            ion = inventory - math.fsum(g["weight"][:][live])
        with h5py.File(p / "jorek000001.h5") as f:
            *_, dv, values = points(f, f["values"][[4, 7 if two else 5], :, 0, :])
            rho, temp = values
            gain = (dv * (rho - density / N0)).sum() * N0
            heat = (dv * rho * temp).sum() * 1.5 / MU0
            mean_te = heat / (dv * rho).sum() / (1.5 * EV * N0 * (1 if two else 2))
        powers = re.findall(r"Lost energy \[W\] at t due to radiation:\s+\S+\s+(\S+)", log)
        assert len(powers) == 1
        line = float(powers[0]) * DT
        assert abs(ion - gain) < 2e-8 * inventory
        print(name, ion / inventory, line, heat, mean_te, flush=True)
        return inventory, ion, gain, line, heat, mean_te

    case("template", 5e19, 10)
    for label, density, te in [
        ("reference", 5e19, 10), ("warm", 5e19, 25), ("dense", 1e20, 25),
        ("hot", 1e20, 50), ("cold", 5e19, 5),
    ]:
        n, ion, _, _, base, _ = case(label + "_dark", density, te, mode="ion_only")
        _, neutral_loss, _, full, _, _ = case(label + "_line", density, te, mode="light_only")
        assert abs(neutral_loss) < 1e-12 * n
        exposure = -math.log1p(-ion / n)
        exact = full * (ion / n) / exposure
        cases = [(1, "original"), (1, "control"), (1, "preset_kill")]
        if label == "dense":
            cases += [(k, "original") for k in (2, 4, 25, 500)] + [(4, "control")]
        for k, mode in cases:
            name = f"{label}_{mode}_{k}"
            _, loss, gain, line, heat, mean = case(name, density, te, k, mode)
            assert abs(loss - ion) < 1e-10 * n
            x = exposure / k
            factor = 1 if mode == "control" else x / -math.expm1(-x)
            assert abs(line / exact - factor) < 2e-5
            rows.append(dict(model=model, case=label, mode=mode, ne_m3=density, Te_eV=te,
                             substeps=k, dt_part_s=DT / k, x=x, initial_D=n, ionised_D=loss,
                             fluid_gain=gain, line_only_J=full, reference_J=exact, line_J=line,
                             excess_percent=100 * (line / exact - 1), fluid_loss_J=base - heat,
                             mean_Te_eV=mean))
    with (out / "results.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    series = []
    for mode in ("original", "control"):
        series.extend(case("pulse_" + mode, 1e20, 25, mode=mode))
    with (out / "pulse.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=series[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(series)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("build", "control", "tables", "output"):
        parser.add_argument(name, type=Path)
    experiment(parser.parse_args())
