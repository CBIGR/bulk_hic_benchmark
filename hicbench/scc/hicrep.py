"""HiCRep stratum-adjusted correlation coefficient (Yang et al., Genome Res 2017), same computation as
hicrep::get.scc (R package hicrep 1.11.0), written for large sparse matrices.

For distance d = lbr/res ... ubr/res (stratum):
    x, y   = smoothed[i + d, i] of the two maps; cells that are 0 in BOTH maps are removed
    r_d    = Pearson(x, y)                                    (stratum skipped if x or y is constant)
    w_d    = sqrt(var(vstran(x)) * var(vstran(y))) * n_d      vstran = rank -> qnorm(rank / (n + 1))
SCC = sum(w_d r_d) / sum(w_d),  std = sqrt(sum(w_d^2 var(r)) / sum(w_d)^2)

Smoothing (h > 0) is hicrep's 2-D mean filter: every cell = mean of the (2h+1) x (2h+1) neighbourhood,
the neighbourhood shrinks at the matrix border (fast.mean.filter).

hicrep's vstran ranks each column separately (ties at random); the ranks are then a permutation of
1..n, so var(vstran) depends only on n and the weights are exact and reproducible.

Only a band of width ubr (+ h) around the diagonal is ever made dense, in tiles, so a whole chromosome
at 10 kb needs a few hundred MB instead of the ~25 GB of the dense R implementation.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import norm

from ..io.contact_maps import dense_block


def _vstran_var(n: int) -> float:
    if n < 2:
        return np.nan
    return float(np.var(norm.ppf(np.arange(1, n + 1) / (n + 1)), ddof=1))


def _strata(m1: sp.csr_matrix, m2: sp.csr_matrix, n: int, lb: int, ub: int, h: int, tile: int):
    """smoothed diagonals d = lb..ub of both maps: dict d -> (x, y)."""
    xs = {d: [] for d in range(lb, ub + 1)}
    ys = {d: [] for d in range(lb, ub + 1)}
    for i0 in range(0, n - lb, tile):
        i1 = min(i0 + tile, n - lb)
        r0, r1, c0, c1 = i0 + lb - h, i1 + ub + h, i0 - h, i1 + h
        tiles = []
        for m in (m1, m2):
            blk = dense_block(m, r0, r1, c0, c1)
            S = np.zeros((blk.shape[0] + 1, blk.shape[1] + 1))
            S[1:, 1:] = blk.cumsum(0).cumsum(1)
            tiles.append(S)
        for d in range(lb, ub + 1):
            i = np.arange(i0, min(i1, n - d))
            if not len(i):
                continue
            ra, rb, ca, cb = i + d - h - r0, i + d + h - r0, i - h - c0, i + h - c0     # tile coordinates
            cnt = ((np.minimum(i + d + h, n - 1) - np.maximum(i + d - h, 0) + 1)
                   * (np.minimum(i + h, n - 1) - np.maximum(i - h, 0) + 1))
            vals = []
            for S in tiles:
                s = S[rb + 1, cb + 1] - S[ra, cb + 1] - S[rb + 1, ca] + S[ra, ca]
                vals.append(s / cnt)
            xs[d].append(vals[0])
            ys[d].append(vals[1])
    return xs, ys


def scc_sparse(m1: sp.spmatrix, m2: sp.spmatrix, resolution: int, h: int = 0, lbr: int = 0,
               ubr: int = 5_000_000, tile: int = 1000) -> dict:
    """SCC of two symmetric n x n contact matrices (scipy.sparse or numpy).

    Returns dict(scc, std, corr, wei, strata=DataFrame[dist_bins, dist_bp, n_pairs, corr, wei, wei_frac],
    n_strata, n_strata_used).
    """
    m1, m2 = sp.csr_matrix(m1), sp.csr_matrix(m2)
    if m1.shape != m2.shape:
        raise ValueError(f"matrix sizes differ: {m1.shape} vs {m2.shape}")
    n = m1.shape[0]
    lb, ub = int(np.floor(lbr / resolution)), min(int(np.floor(ubr / resolution)), n - 1)
    xs, ys = _strata(m1, m2, n, lb, ub, h, tile)
    rows = []
    for d in range(lb, ub + 1):
        x = np.concatenate(xs[d]) if xs[d] else np.array([])
        y = np.concatenate(ys[d]) if ys[d] else np.array([])
        keep = ~((x == 0) & (y == 0))
        x, y = x[keep], y[keep]
        r = w = np.nan
        if len(x) and len(np.unique(x)) != 1 and len(np.unique(y)) != 1:
            r = float(np.corrcoef(x, y)[0, 1])
            w = _vstran_var(len(x)) * len(x)            # sqrt(var * var) with identical variances
        rows.append((d, d * resolution, len(x), r, w))
    st = pd.DataFrame(rows, columns=["dist_bins", "dist_bp", "n_pairs", "corr", "wei"])
    ok = st["corr"].notna() & st["wei"].notna()
    corr, wei = st.loc[ok, "corr"].to_numpy(), st.loc[ok, "wei"].to_numpy()
    if len(corr) == 0:
        scc = std = np.nan
    else:
        scc = float(np.sum(corr * wei) / np.sum(wei))
        std = float(np.sqrt(np.sum(wei ** 2 * np.var(corr, ddof=1)) / np.sum(wei) ** 2)) if len(corr) > 1 else np.nan
    st["wei_frac"] = st["wei"] / np.nansum(st["wei"]) if len(wei) else np.nan
    return {"scc": scc, "std": std, "corr": corr, "wei": wei, "strata": st,
            "n_strata": len(st), "n_strata_used": int(ok.sum())}


def scc_dense(m1: np.ndarray, m2: np.ndarray, resolution: int, h: int = 0, lbr: int = 0,
              ubr: int = 5_000_000) -> dict:
    """Same as scc_sparse for small dense matrices (one window)."""
    m1, m2 = np.nan_to_num(np.asarray(m1, float)), np.nan_to_num(np.asarray(m2, float))
    return scc_sparse(sp.csr_matrix(m1), sp.csr_matrix(m2), resolution, h, lbr, ubr, tile=max(len(m1), 1))
