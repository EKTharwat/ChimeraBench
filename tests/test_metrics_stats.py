#!/usr/bin/env python3
"""Unit tests of lib/metrics_stats.py and the metrics.py bin rules (run: python3 tests/test_metrics_stats.py)."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import metrics_stats as S


def close(a, b, tol=1e-6):
    return a is not None and abs(a - b) <= tol * max(1, abs(b))


# ST5.4, 16S_mockrobiota | error_rate | denovo | DADA2: bins x/n = 2905/2930, 2/9, 3/43, 1/45
X, N = [2905, 2, 3, 1], [2930, 9, 43, 45]
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
adj = S.bh([S.ztest(X[i], N[i], X[j], N[j])[1] for i, j in pairs])
assert close(adj[3], 0.1899656714657382), adj    # bins 2 vs 3
assert close(adj[4], 0.0251928346683898), adj    # bins 2 vs 4
assert close(adj[5], 0.2844693074867288), adj    # bins 3 vs 4
assert adj[0] < 1e-15 and adj[1] < 1e-15 and adj[2] < 1e-15
# undefined cases
assert S.ztest(0, 0, 3, 5) == (None, None)
assert S.ztest(5, 5, 7, 7) == (0.0, 1.0)       # both 100 %: no difference, p = 1 (kept in BH)
assert S.bh([None, 0.01, 0.04]) == [None, 0.02, 0.04]
# tables
b = pd.DataFrame([dict(challenge="divergence", bin=i + 1, range_low=i, range_high=i + 1, panel="denovo",
                       tool=t, TP=tp, n_called=n)
                  for t, tps in (("A", (9, 1)), ("B", (5, 5))) for i, (tp, n) in enumerate(zip(tps, (10, 10)))])
zb = S.ztest_bins(b)
assert len(zb) == 2 and set(zb.tool) == {"A", "B"}
assert zb.loc[zb.tool == "B", "p"].iloc[0] == 1.0          # 5/10 vs 5/10
zt = S.ztest_tools(b)
assert len(zt) == 2 and set(zt["bin"]) == {1, 2}
assert S.ztest_bins(pd.DataFrame()).empty and S.ztest_tools(pd.DataFrame()).empty   # no truth chimeras
rows = S.matrix_rows(zb, ["challenge", "panel", "tool"], "bin_a", "bin_b", "bin p.adj, BH")
assert rows[0][0].startswith("divergence | denovo | A") and rows[1][0] == "Bin"

# metrics.py lineplot bin rule
import numpy as np
import metrics as M
v = np.array([0.0] * 20 + [0.001, 0.002, 0.004, 0.008, 0.016, 0.03])
e = M.lineplot_edges(v, "t")
nz = v[v > 0]
assert np.allclose(e, sorted(set([0.0, nz.min() / 2] + list(np.quantile(nz, [1 / 3, 2 / 3])) + [v.max()])))
assert len(M.lineplot_edges(v, "q")) == 6
assert np.allclose(M.lineplot_edges(np.array([0.0, 1.0]), "m"), [0, 0.2, 0.4, 0.6, 1.0])
assert list(M.bin_index(np.array([0.0, 0.2, 0.21, 1.0]), np.array([0, 0.2, 0.4, 1.0]), right=True)) == [0, 0, 1, 2]
print("test_metrics_stats: OK")
