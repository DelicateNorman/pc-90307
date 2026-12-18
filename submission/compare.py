"""Optional numerical cross-check. Argument: local copy of [1]'s verify.py."""
from pathlib import Path
import runpy
import sys

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

c = runpy.run_path(str(Path(__file__).with_name("check.py")))
solve = runpy.run_path(sys.argv[1])["sdp_exclusion_primal_dual"]


def bounds(states):
    a = [v/len(states) for v in states]
    high, low, ms, y = solve(a, tol=2e-10)
    c["close"](sum(ms), np.eye(len(y)), 2e-8)
    for x, m in zip(a, ms):
        assert np.linalg.eigvalsh(m).min() > -1e-10
        assert np.linalg.eigvalsh(x-y).min() > -1e-10
    assert -1e-10 < high-low < 5e-8
    return np.array([low, high])


for r in [0.42, 0.6, 0.9]:
    states = list((c["eye"]+r*c["tet"])/2)
    if r == 0.42:
        states += [np.diag([0.6, 0.4])]  # extra inactive label
    for n in [1, 2, 3]:
        direct = bounds([c["power"](a, n) for a in states])
        total = np.zeros(2)
        for k in range(n//2+1):
            d = n-2*k
            s = c["sym"](d)
            blocks = [np.linalg.det(a).real**k*(s.T @ c["power"](a, d) @ s)
                      for a in states]
            total += c["dims"]((n-k, k))[0]*bounds(blocks)
        c["close"](total, direct, 1e-7)
        print("m=%d r=%.2f n=%d direct=%.7f blocks=%.7f"
              % (len(states), r, n, direct.mean(), total.mean()))
