#!/usr/bin/env python3
"""Check polygonal pumping of D neutrals in a model600 circular plasma."""

import argparse
import csv
import re
import shutil
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "kinetic_gears"))
from pulse import BOUNDARIES, TEMPLATE, TIME, group, initial_state, launch

H = 5e-7
N = 32
W = 1e14
IE = 60
S, T = 0.985, 0.5
V = np.array([4e4, 3e4, 0.0])
SPLIT = -0.244


def coord(f, s, t):
    """Evaluate the same bicubic geometry used by JOREK on element 60."""
    d = f["x"][:, :, 0, :][:, :, f["vertex"][:, IE - 1] - 1] * f["size"][:, :, IE - 1]

    def b(x):
        return np.array(
            [
                (1 - x) ** 2 * (1 + 2 * x),
                3 * x * (1 - x) ** 2,
                x * x * (3 - 2 * x),
                3 * x * x * (1 - x),
            ]
        )

    si = np.array([[0, 2, 2, 0], [1, 3, 3, 1], [0, 2, 2, 0], [1, 3, 3, 1]])
    ti = np.array([[0, 0, 2, 2], [0, 0, 2, 2], [1, 1, 3, 3], [1, 1, 3, 3]])
    return np.einsum("kdv,dv,dv->k", d, b(s)[si], b(t)[ti])


def collision(f, x0):
    """Intersect the uncharged trajectory with the mesh boundary at s = 1."""
    assert f["neighbours"][1, IE - 1] == 0
    assert np.all(f["boundary"][:][f["vertex"][1:3, IE - 1] - 1] > 0)

    def side(t):
        dx = coord(f, 1, t) - x0
        return V[0] * dx[1] - V[1] * dx[0]

    a, b = 0.0, 1.0
    assert side(a) < 0 < side(b)
    for _ in range(50):
        t = (a + b) / 2
        if side(t) < 0:
            a = t
        else:
            b = t
    hit = coord(f, 1, t)
    thit = (hit[0] - x0[0]) / V[0]
    assert 0 < thit < H / 2
    assert np.linalg.norm(x0 + thit * V[:2] - hit) < 1e-12
    return hit, thit


def config(which):
    lo, hi = {
        "inside": (-0.8, SPLIT),
        "outside": (SPLIT, 0.2),
        "all": (-0.8, 0.2),
        "none": (0.1, 0.8),
    }[which]
    return f"""
 part_group_configs(1)%wall_act_configs(1)%type="reflection"
 part_group_configs(1)%wall_act_configs(2)%type="pump"
 part_group_configs(1)%wall_act_configs(2)%weight_factor=0.7d0
 part_group_configs(1)%wall_act_configs(2)%only_in_polygon=.true.
 part_group_configs(1)%wall_act_configs(2)%poly_R=10.4,11.2,11.2,10.4
 part_group_configs(1)%wall_act_configs(2)%poly_Z={lo},{lo},{hi},{hi}
 part_group_configs(1)%wall_act_configs(2)%nametag="PFR"
"""


def initial_location(f, delay):
    """Begin earlier on the very same ballistic trajectory for a delayed hit."""
    x0 = coord(f, S, T)
    x = x0 - delay * H * V[:2]
    st = np.array([S, T])
    for _ in range(5):
        d = 1e-6
        jac = np.column_stack(
            [
                (coord(f, *(st + e)) - coord(f, *(st - e))) / (2 * d)
                for e in d * np.eye(2)
            ]
        )
        st += np.linalg.solve(jac, x - coord(f, *st))
    assert np.all((st > 0) & (st < 1))
    assert np.linalg.norm(coord(f, *st) - x) < 1e-12
    return st, x, x0


def case(args, name, sub=1, which=None, delay=0):
    p = args.output / name
    p.mkdir()
    base = args.output / "initial"
    for src in [base / "jorek_restart.h5", *base.glob("*96_h.dat")]:
        shutil.copyfile(src, p / src.name)
    groups = group(1, "D01")
    if which:
        groups += " nout_particles=1\n restart_particles=.true.\n" + config(which)
        # Synthetic fits affect only the outgoing energy branch, never the number
        # of reflected atoms. Both tabulated energies straddle this test's energy.
        fits = """Synthetic D to D
D D 1 1 1 0.01 1 1 1

Synthetic angular coefficients


D D 0.1 1 1 1 0.2 1 90 45
D D 100 1 1 1 0.2 1 90 45
"""
        for fname in ("y_DD.dat", "ye_DD.dat"):
            (p / fname).write_text(fits)
        seed = args.output / "template/part_restart_init.h5"
        shutil.copyfile(seed, p / "part_restart.h5")
        with (
            h5py.File(p / "jorek_restart.h5") as f,
            h5py.File(p / "part_restart.h5", "r+") as h,
        ):
            st, start, x0 = initial_location(f, delay)
            hit, thit = collision(f, x0)
            g = h["groups/D01"]
            g["x"][:N] = np.column_stack(
                [np.tile(start, (N, 1)), 2 * np.pi * (np.arange(N) + 0.5) / N]
            )
            g["st"][:N] = st
            g["i_elm"][:N] = IE
            g["v"][:N] = V
            g["weight"][:N] = W
            g["average_weight"][0] = W
            g["q"][:N] = 0
        shutil.copyfile(p / "part_restart.h5", p / "seed.h5")
    else:
        groups += " restart_particles=.false.\n"
    (p / "input").write_text(
        TEMPLATE.format(
            tstep=H / TIME,
            steps=delay + 1 + (1 if delay else 0),
            restart=".true.",
            dt=H / sub,
            threshold=1e-3,
            boundaries=BOUNDARIES,
            groups=groups,
        )
    )
    log = launch(p, args.build / "kinetic_main")
    assert "End of simulation" in log and "ERROR:" not in log
    if not which:
        return
    assert int(re.search(r"nstep_inner_loop\s*:\s+(\d+)", log).group(1)) == sub
    with h5py.File(p / f"part_restart_{delay + 1:06}.h5") as f:
        g = f["groups/D01"]
        assert np.all(g["i_elm"][:N] == IE)
        assert np.allclose(g["st"][:N, 0], 1)
        assert np.all(g["i_life"][:N] == 1)
        xf = g["x"][:N, :2]
        assert np.max(np.ptp(xf, axis=0)) < 1e-10
        assert np.all(xf[:, 1] < SPLIT)
        assert np.linalg.norm(xf[0] - hit) < 1e-4
        loss = 1 - g["weight"][:N].sum() / (N * W)
        pumped = [
            float(x) for x in re.findall(r"pumped particles this step\s*=\s*(\S+)", log)
        ]
        assert len(pumped) == delay + 1 + (1 if delay else 0)
        logged = pumped[delay] / (N * W)
        assert sum(pumped) == pumped[delay]
        assert abs(loss - logged) < 1e-12
    if delay:
        with h5py.File(p / f"part_restart_{delay:06}.h5") as f:
            g = f["groups/D01"]
            assert np.all(g["i_life"][:N] == 0)
            assert np.max(np.abs(g["x"][:N, :2] - x0)) < 1e-9
            assert np.all(g["weight"][:N] == W)
    with h5py.File(p / "part_restart.h5") as f:
        g = f["groups/D01"]
        assert np.count_nonzero(g["i_elm"][:] > 0) == N
        assert np.all(g["i_life"][:N] == 1)
        final_loss = 1 - g["weight"][:N].sum() / (N * W)
        assert abs(final_loss - loss) < 1e-12
    expected = 0.30 if which in ("inside", "all") else 0
    row = dict(
        case=name,
        dt_part_s=H / sub,
        hit_step=delay + 1,
        pre_hit_Z_m=x0[1],
        intersection_s=thit + delay * H,
        intersection_R_m=hit[0],
        intersection_Z_m=hit[1],
        wall_Z_m=xf[0, 1],
        trial_Z_m=x0[1] + V[1] * H / sub,
        expected_fraction=expected,
        removed_fraction=round(loss, 12),
        initial_D=N * W,
        removed_D=logged * N * W,
        final_D=round((1 - final_loss) * N * W),
    )
    print(name, "expected", expected, "observed", row["removed_fraction"], flush=True)
    observed = (
        expected
        if args.corrected or sub > 1 or which in ("all", "none")
        else 0.30 - expected
    )
    assert abs(loss - observed) < 1.0e-12
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("tables", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--corrected", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use Python without -O so assertions run.")
    args.build = args.build.resolve()
    print(initial_state(args))
    case(args, "template")
    rows = [
        case(args, f"{which}-{sub}", sub, which)
        for which in ("inside", "outside", "all", "none")
        for sub in ((1, 2) if which in ("inside", "outside") else (1,))
    ]
    rows.append(case(args, "delayed", 1, "inside", delay=3))
    with (args.output / "results.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
