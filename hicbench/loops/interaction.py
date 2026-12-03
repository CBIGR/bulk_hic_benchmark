"""Genomic loci interaction evidence: recovery of ChIA-PET / HiChIP / PLAC-seq loops.

A called loop is supported by an assay (e.g. CTCF ChIA-PET, H3K27ac HiChIP) when BOTH of its anchors
overlap the two anchors of one reference loop (anchors padded by `offset` = 50 bp; match_mode
"recovery" in intervals.py). Per loop set and assay:

    loops with evidence     called loops matching >= 1 reference loop       (per-loop column <assay>)
    ref loops recovered     reference loops matched by >= 1 called loop
    recovery rate           ref loops recovered / all reference loops
    recovery efficiency     recovery rate / number of called loops x 1e6
"""
from __future__ import annotations

import pandas as pd

from ..io.loops import read_loop_file
from ..utils import LOG
from .intervals import loop_pairs


def read_references(spec: dict[str, str]) -> dict[str, pd.DataFrame]:
    refs = {}
    for name, path in spec.items():
        refs[name] = read_loop_file(path, caller="bedpe", autosomes_only=False, intra_only=False, dedupe=False)
        LOG.info("reference %-10s %d loops (%s)", name, len(refs[name]), path)
    return refs


def interaction_evidence(loops: pd.DataFrame, refs: dict[str, pd.DataFrame], offset: int = 50):
    """-> (DataFrame of 0/1 columns, one per assay; dict assay -> summary numbers)."""
    flags, summ = pd.DataFrame(index=loops.index), {}
    for name, ref in refs.items():
        p = loop_pairs(loops, ref, mode="recovery", offset=offset)
        hit = set(p["id_a"])
        flags[name] = [1 if i in hit else 0 for i in range(len(loops))]
        n_rec = p["id_b"].nunique()
        rate = n_rec / len(ref) if len(ref) else float("nan")
        summ[name] = {"loops with evidence": len(hit), "ref loops recovered": n_rec, "ref loops": len(ref),
                      "recovery rate": rate,
                      "recovery efficiency": rate / len(loops) * 1e6 if len(loops) else float("nan")}
    return flags, summ
