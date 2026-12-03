"""Interval overlap and loop matching (no external dependency).

interval_join: all pairs (id_a, id_b) of half-open intervals [start, end) on the same chromosome with
               a.start < b.end and b.start < a.end   (same rule as bedtools intersect / pyranges join)

Loop matching = BOTH anchors overlap, in either orientation (anchor1-anchor1 & anchor2-anchor2, or
anchor1-anchor2 & anchor2-anchor1). Two padding rules are used in the manuscript:

  match_mode "slack"     anchors of loop set A are extended by `slack` bp on both sides (pyranges
                         join(slack=1000)) -> used to compare predicted loops with ground-truth loops
  match_mode "recovery"  both anchors of both loops are padded: [start + 1 - offset, end - 1 + offset]
                         (closed intervals, offset = 50 bp) -> the recovery analysis of ChIA-PET / HiChIP
                         loops (Bhattacharyya et al. FitHiChIP utilities; Liu et al. BMC Bioinformatics 2024)
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def _explode(chrom, start, end, ids, bin_size):
    start, end = np.asarray(start, np.int64), np.asarray(end, np.int64)
    lo = start // bin_size
    hi = np.maximum(end - 1, start) // bin_size
    reps = (hi - lo + 1).astype(np.int64)
    idx = np.repeat(np.arange(len(start)), reps)
    offs = np.arange(len(idx)) - np.repeat(np.cumsum(reps) - reps, reps)
    return pd.DataFrame({"chrom": np.asarray(chrom)[idx], "bin": lo[idx] + offs,
                         "s": start[idx], "e": end[idx], "id": np.asarray(ids)[idx]})


def interval_join(a: pd.DataFrame, b: pd.DataFrame, bin_size: int = 1_000_000) -> pd.DataFrame:
    """a, b: DataFrames with columns chrom, start, end, id (half-open). Returns DataFrame[id_a, id_b]."""
    if len(a) == 0 or len(b) == 0:
        return pd.DataFrame({"id_a": pd.Series(dtype="int64"), "id_b": pd.Series(dtype="int64")})
    A = _explode(a["chrom"].astype(str).values, a["start"].values, a["end"].values, a["id"].values, bin_size)
    B = _explode(b["chrom"].astype(str).values, b["start"].values, b["end"].values, b["id"].values, bin_size)
    j = A.merge(B, on=["chrom", "bin"], suffixes=("_a", "_b"))
    j = j[(j["s_a"] < j["e_b"]) & (j["s_b"] < j["e_a"])]
    return j[["id_a", "id_b"]].drop_duplicates().reset_index(drop=True)


def _anchor(df: pd.DataFrame, which: int, pad_start: int, pad_end: int) -> pd.DataFrame:
    c, s, e = ("chr1", "x1", "x2") if which == 1 else ("chr2", "y1", "y2")
    return pd.DataFrame({"chrom": df[c].astype(str).values,
                         "start": df[s].astype(np.int64).values - pad_start,
                         "end": df[e].astype(np.int64).values + pad_end,
                         "id": np.arange(len(df))})


def loop_pairs(a: pd.DataFrame, b: pd.DataFrame, mode: str = "slack", slack: int = 1000,
               offset: int = 50) -> pd.DataFrame:
    """All (id_a, id_b) loop pairs (row positions) whose two anchors both overlap."""
    if len(a) == 0 or len(b) == 0:
        return pd.DataFrame({"id_a": pd.Series(dtype="int64"), "id_b": pd.Series(dtype="int64")})
    if mode == "slack":                       # only A is extended (pyranges A.join(B, slack))
        pa, pb = (slack, slack), (0, 0)
    elif mode == "recovery":                  # closed [s+1-off, e-1+off] == half-open [s+1-off, e+off)
        pa = pb = (offset - 1, offset)
    else:
        raise ValueError("mode must be 'slack' or 'recovery'")
    A1, A2 = _anchor(a, 1, *pa), _anchor(a, 2, *pa)
    B1, B2 = _anchor(b, 1, *pb), _anchor(b, 2, *pb)
    same = interval_join(A1, B1).merge(interval_join(A2, B2), on=["id_a", "id_b"])
    swap = interval_join(A1, B2).merge(interval_join(A2, B1), on=["id_a", "id_b"])
    return pd.concat([same, swap]).drop_duplicates().reset_index(drop=True)


def matched_ids(a: pd.DataFrame, b: pd.DataFrame, **kw) -> tuple[set, set]:
    """row positions of A that match any loop of B, and of B that match any loop of A."""
    p = loop_pairs(a, b, **kw)
    return set(p["id_a"]), set(p["id_b"])
