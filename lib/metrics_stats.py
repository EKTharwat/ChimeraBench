"""Two-proportion z-tests on chimera-detection sensitivity, as in the benchmark (Additional File 5, ST5.4-5.6).

ztest: pooled two-proportion z-test, two-sided, no continuity correction; p from the normal distribution
(math.erfc). BH adjustment within each matrix (one tool's bins, one bin's tools, one tool's technologies).
"""
import itertools
import math

import numpy as np
import pandas as pd

DENOVO = ["DADA2", "VSEARCH", "UCHIME", "UCHIME3", "ChimeraSlayer", "Perseus", "Bellerophon", "CATCh"]


def ztest(x1, n1, x2, n2):
    """(z, p) for x1/n1 vs x2/n2; (None, None) when n = 0. Both proportions 0 or both 1 (pooled 0 or 1):
    no difference, p = 1 (as the benchmark, which keeps these pairs in the BH adjustment)."""
    if not n1 or not n2:
        return None, None
    p = (x1 + x2) / (n1 + n2)
    se = math.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    if se == 0:
        return 0.0, 1.0
    z = (x1 / n1 - x2 / n2) / se
    return z, math.erfc(abs(z) / math.sqrt(2))


def bh(pvals):
    """Benjamini-Hochberg adjusted p-values; None entries are left out of the adjustment and kept as None."""
    idx = [i for i, p in enumerate(pvals) if p is not None and not pd.isna(p)]
    out = [None] * len(pvals)
    if not idx:
        return out
    p = np.array([pvals[i] for i in idx], dtype=float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum(np.minimum.accumulate(q[::-1])[::-1], 1.0)
    adj = np.empty(len(p))
    adj[o] = q
    for k, i in enumerate(idx):
        out[i] = float(adj[k])
    return out


def _rows(pairs, key, a_name, b_name, get):
    rows = []
    for a, b in pairs:
        ra, rb = get(a), get(b)
        z, p = ztest(ra["TP"], ra["n_called"], rb["TP"], rb["n_called"])
        rows.append({**key, f"{a_name}_a": a, f"{b_name}_b": b, "x_a": int(ra["TP"]), "n_a": int(ra["n_called"]),
                     "x_b": int(rb["TP"]), "n_b": int(rb["n_called"]), "z": z, "p": p})
    return rows


def ztest_bins(bins):
    """ST5.4: bin vs bin within each challenge x panel x tool."""
    out = []
    if bins.empty:                                   # no truth chimeras: nothing to test
        return pd.DataFrame()
    for (ch, panel, tool), g in bins.groupby(["challenge", "panel", "tool"], sort=False):
        g = g.set_index("bin")
        rng = {b: f"{r.range_low:.4f}-{r.range_high:.4f}" for b, r in g.iterrows()}
        rows = _rows(itertools.combinations(g.index, 2), dict(challenge=ch, panel=panel, tool=tool),
                     "bin", "bin", lambda b: g.loc[b])
        for r, q in zip(rows, bh([r["p"] for r in rows])):
            r["range_a"], r["range_b"], r["p_adj_BH"] = rng[r["bin_a"]], rng[r["bin_b"]], q
        out += rows
    return pd.DataFrame(out)


def ztest_tools(bins):
    """ST5.5: tool vs tool within each challenge x panel x bin."""
    out = []
    if bins.empty:
        return pd.DataFrame()
    for (ch, panel, b), g in bins.groupby(["challenge", "panel", "bin"], sort=False):
        g = g.set_index("tool")
        r0 = g.iloc[0]
        rows = _rows(itertools.combinations(g.index, 2),
                     dict(challenge=ch, panel=panel, bin=b, range=f"{r0.range_low:.4f}-{r0.range_high:.4f}"),
                     "tool", "tool", lambda t: g.loc[t])
        for r, q in zip(rows, bh([r["p"] for r in rows])):
            r["p_adj_BH"] = q
        out += rows
    return pd.DataFrame(out)


def ztest_technology(asv, tools, tech, order=None):
    """ST5.6: overall sensitivity (all truth chimeras of the studies of a technology) between technologies, per tool.
    tech: study -> technology (studies without one are left out)."""
    chim = asv[(asv.truth == 1) & asv.study.map(lambda s: bool(tech.get(s)))].copy()
    chim["tech"] = chim.study.map(tech)
    present = set(chim.tech)
    techs = [t for t in (order or sorted(present)) if t in present]
    if len(techs) < 2:
        return pd.DataFrame()
    out = []
    for tool in tools:
        cnt = {}
        for t in techs:
            c = chim.loc[chim.tech == t, tool].dropna()
            cnt[t] = {"TP": int(c.sum()), "n_called": len(c)}
        rows = _rows(itertools.combinations(techs, 2),
                     dict(panel="denovo" if tool in DENOVO else "reference", tool=tool),
                     "tech", "tech", lambda t: cnt[t])
        for r, q in zip(rows, bh([r["p"] for r in rows])):
            r["p_adj_BH"] = q
        out += rows
    return pd.DataFrame(out)


def matrix_rows(df, block_cols, a, b, title):
    """AF5 layout: per block a title row '<block values joined by |> (<title>)', a header row, a symmetric matrix of
    p_adj_BH ('–' on the diagonal), then an empty row."""
    rows = []
    if df.empty:
        return rows
    for key, g in df.groupby(block_cols, sort=False):
        key = key if isinstance(key, tuple) else (key,)
        labels = list(dict.fromkeys(list(g[a]) + list(g[b])))
        val = {(r[a], r[b]): r["p_adj_BH"] for _, r in g.iterrows()}
        if "range_a" in g:
            rng = dict(zip(g[a], g["range_a"])) | dict(zip(g[b], g["range_b"]))
            lab = rng.get
        else:
            lab = str
        rows.append([" | ".join(str(k) for k in key) + f" ({title})"])
        rows.append([a.rsplit("_", 1)[0].capitalize()] + [lab(x) for x in labels])
        for x in labels:
            rows.append([lab(x)] + ["–" if x == y else val.get((x, y), val.get((y, x))) for y in labels])
        rows.append([])
    return rows
