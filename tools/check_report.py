#!/usr/bin/env python3
"""Checks the loops of a design report (analysis::write_report) in python-control: a second tool, which shares no code with Damp.

The report gives each loop's closed-loop poles and margins, and then the plant at the law's period and the law, as the
matrices that they are computed from. This reads the matrices, closes the loop again, and compares:

  poles      each pole is an eigenvalue of the closed loop: the relative size of the change of the matrix that makes it one exactly
  margins    at each plant input, the other inputs' loops closed: the gain margin both ways, the phase margin, the delay margin,
             the peak sensitivity Ms, the disk margin, and the bandwidth, each as the relative difference of the two tools

It does not check that the plant is right, nor that the matrices are the law's tick: the SIL runs that.

Needs `pip install control`. Nothing in make runs it.

Usage:
  py -3 tools/check_report.py product_report.txt ...    fails where a pole or a margin is off by more than a part in a thousand
"""

import json
import math
import re
import sys
import warnings

import control
import numpy as np

WITHIN = 1e-3
NUMBER = r"(unbounded|[-+.\deE]+)"


def number(s: str) -> float:
    return math.inf if s == "unbounded" else float(s)


def second_opinion(A, B, S, Ac, Br, Bz, Cc, Dz, i: int, dt: float) -> dict[str, float]:
    """The margins of the loop broken at the plant's input @p i, the others closed."""
    nx, nc = A.shape[0], Ac.shape[0]
    others = [j for j in range(B.shape[1]) if j != i]
    Bo = B[:, others]
    AL = np.block([[A + Bo @ Dz[others] @ S, Bo @ Cc[others]], [Bz @ S, Ac]])
    L = control.ss(AL, np.vstack([B[:, [i]], np.zeros((nc, 1))]), -np.hstack([Dz[[i]] @ S, Cc[[i]]]), 0, dt if dt else None)

    # Dense where the loop's own frequencies are, and up to Nyquist
    top = math.pi / dt if dt else 100 * max(1.0, np.linalg.norm(AL, 2))
    w = np.unique(np.concatenate([np.geomspace(top * 1e-7, top, 3_000), np.linspace(top / 2_000, top, 2_000)]))
    at = lambda w: np.exp(1j * w * dt) if dt else 1j * w  # noqa: E731
    l = L(at(w))
    out = {}

    gm, pm, _, _, wgc, _ = control.stability_margins(control.frd(l, w, smooth=True), returnall=True)
    ends = [L(at(x)).real for x in ((0.0, top) if dt else (0.0,))]  # L is real there, and the response has no crossing to find
    gm = [*gm, *(-1 / e for e in ends if -1e10 < e < 0)]  # past 200 dB it is an integrator
    out["gain margin, rising"] = min((20 * math.log10(g) for g in gm if g > 1), default=math.inf)
    out["gain margin, falling"] = min((-20 * math.log10(g) for g in gm if 0 < g < 1), default=math.inf)
    out["phase margin"] = min((abs(p) for p in pm), default=math.inf)
    lag = [math.radians(math.degrees(np.angle(L(at(x)))) % 360 + 180) % (2 * math.pi) / x for x in wgc]
    out["delay margin"] = min(lag, default=math.inf)
    out["Ms"] = float(np.max(np.abs(1 / (1 + l))))
    dm = control.disk_margins(L, w)[0]
    out["disk margin"] = float(dm)
    s = np.abs(1 / (1 + l))
    past = np.nonzero(s >= 1 / math.sqrt(2))[0]
    k = int(past[0]) if len(past) else -1
    out["bandwidth"] = 0.0 if k == 0 else math.inf if k < 0 else float(np.interp(1 / math.sqrt(2), s[k - 1 : k + 1], w[k - 1 : k + 1]))
    return out


def check(path: str) -> bool:
    text = open(path, encoding="utf-8").read()
    ok, where, loops = True, [], 0
    poles: list[complex] = []
    said: list[dict[str, float]] = []
    dt, plant = 0.0, None
    for line in text.splitlines():
        if m := re.match(r"law (\S.*) \(in", line):
            where = [m.group(1)]
        elif m := re.match(r"\s+((?:point|halfway) .*):$", line):
            where = where[:1] + [m.group(1)]
        elif "closed-loop poles on the plant" in line:
            poles, said, plant = [], [], None
        elif m := re.match(rf"\s+{NUMBER} ([-+]) {NUMBER}i", line):
            poles.append(complex(float(m.group(1)), float(m.group(2) + m.group(3))))
        elif m := re.match(rf"\s+input \d+: gain margin {NUMBER} dB rising, {NUMBER} dB falling .*phase margin {NUMBER} deg .*delay margin {NUMBER} s", line):
            said.append(dict(zip(("gain margin, rising", "gain margin, falling", "phase margin", "delay margin"), map(number, m.groups()))))
        elif m := re.match(rf"\s+Ms {NUMBER} .*disk margin {NUMBER} .*bandwidth {NUMBER} rad/s", line):
            said[-1] |= dict(zip(("Ms", "disk margin", "bandwidth"), map(number, m.groups())))
        elif m := re.match(rf"\s+this loop as matrices, at a period of {NUMBER} s", line):
            dt = float(m.group(1))
        elif m := re.match(r"\s+plant \[A B; C 0\], states (\d+) = (.*)", line):
            n, M = int(m.group(1)), np.array(json.loads(m.group(2)))
            plant = M[:n, :n], M[:n, n:], M[n:, :n]
        elif m := re.match(r"\s+law \[A B; C D\], states (\d+), references (\d+) = (.*)", line):
            n, nr, M = int(m.group(1)), int(m.group(2)), np.array(json.loads(m.group(3)))
            A, B, S = plant
            Ac, Br, Bz, Cc, Dz = M[:n, :n], M[:n, n : n + nr], M[:n, n + nr :], M[n:, :n], M[n:, n + nr :]
            closed = np.block([[A + B @ Dz @ S, B @ Cc], [Bz @ S, Ac]])
            size = np.linalg.norm(closed, 2)
            off = {"poles": max(np.linalg.svd(closed - z * np.eye(len(closed)), compute_uv=False)[-1] / size for z in poles) if len(poles) == len(closed) else math.inf}
            for i, c in enumerate(said):
                again = second_opinion(A, B, S, Ac, Br, Bz, Cc, Dz, i, dt)
                for k, v in c.items():
                    off[f"{k}, input {i}"] = 0.0 if v == again[k] else abs(v - again[k]) / max(abs(v), abs(again[k]), 1e-9) if math.isfinite(v) and math.isfinite(again[k]) else math.inf
                    if off[f"{k}, input {i}"] > WITHIN:
                        print(f"    {k}, input {i}: the report has {v:g}, python-control {again[k]:g}")
            loops += 1
            worst = max(off, key=off.get)
            good = off[worst] <= WITHIN
            ok = ok and good
            print(f"  {'ok  ' if good else 'FAIL'} {', '.join(where)}: {len(closed)} poles, {len(said)} input{'s' * (len(said) != 1)}, furthest off {off[worst]:.1e} ({worst})")
    print(f"{path}: {loops} loops, {'all agree' if ok and loops else 'no loop to check' if not loops else 'NOT ALL AGREE'}")
    return ok and loops > 0


if __name__ == "__main__":
    warnings.filterwarnings("ignore")  # an integrator at a frequency of 0, and an interpolation at the ends
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    sys.exit(0 if all([check(p) for p in sys.argv[1:]]) else 1)
