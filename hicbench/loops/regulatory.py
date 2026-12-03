"""Regulatory interaction evidence of a loop (CollecTRI, KnockTF, ChIP-Atlas).

evidence_mode = "pairwise" (default; revised manuscript, both anchors involved; a = one anchor, b = other):
    CollecTRI   a TF bound at anchor a (ChIP-Atlas) regulates a gene on anchor b (CollecTRI TF-target pair)
    KnockTF     a TF bound at anchor a whose knock-down significantly changes a gene on anchor b
    ChIP-Atlas  the same TF is bound at BOTH anchors
evidence_mode = "one_anchor" (first submission):
    CollecTRI   any anchor gene is a CollecTRI target (of any TF)
    KnockTF     a TF (CollecTRI regulator of an anchor gene, or ChIP-Atlas TF at an anchor) whose
                knock-down changes an anchor gene
    ChIP-Atlas  a ChIP-Atlas TF peak at either anchor

Output columns: is_matched_collecttri, is_matched_knockoff, is_matched_tf_chipatlas (0/1; names of the
original code) and evidence_collectri / evidence_knocktf / evidence_chipatlas (the supporting TFs or
TF>gene pairs, for inspection).
"""
from __future__ import annotations

import ast
import math

import pandas as pd

from ..utils import LOG

FLAGS = {"CollecTRI": "is_matched_collecttri", "KnockTF": "is_matched_knockoff",
         "ChIP-Atlas": "is_matched_tf_chipatlas"}


def _pairs_dict(tfs, genes) -> dict[str, set]:
    out: dict[str, set] = {}
    for t, g in zip(pd.Series(tfs).astype(str).str.upper(), pd.Series(genes).astype(str).str.upper()):
        out.setdefault(t, set()).add(g)
    return out


def load_collectri(path: str) -> dict[str, set]:
    """CollecTRI TF -> targets. `path`: csv/tsv with TF and target columns (source,target or TF,Gene),
    or 'download' (decoupler.get_collectri(organism='human', split_complexes=False), as in the manuscript)."""
    if path == "download":
        import decoupler as dc
        d = dc.get_collectri(organism="human", split_complexes=False)[["source", "target"]]
    else:
        d = pd.read_csv(path, sep=None, engine="python")
    tf_col, g_col = d.columns[0], d.columns[1]
    reg = _pairs_dict(d[tf_col], d[g_col])
    LOG.info("CollecTRI: %d TFs, %d pairs", len(reg), sum(map(len, reg.values())))
    return reg


def load_knocktf(path: str, tf_col: str = "TF", gene_col: str = "gene", label_col: str = "label",
                 padj_col: str = "adj.P.Val_limma", alpha: float = 0.05) -> dict[str, set]:
    """KnockTF significant TF -> target genes: rows with label == 1, or adjusted p < alpha if there is
    no label column (limma differential expression of knock-down vs control)."""
    d = pd.read_csv(path, sep=None, engine="python")
    if label_col in d:
        d = d[d[label_col] == 1]
    elif padj_col in d:
        d = d[d[padj_col] < alpha]
    reg = _pairs_dict(d[tf_col], d[gene_col])
    LOG.info("KnockTF: %d TFs with significant targets, %d pairs", len(reg), sum(map(len, reg.values())))
    return reg


def _genes(v) -> set:
    if isinstance(v, (list, set, tuple)):
        return {str(g).upper() for g in v}
    if isinstance(v, str) and v.startswith("["):
        try:
            return {str(g).upper() for g in ast.literal_eval(v)}
        except (ValueError, SyntaxError):
            return set()
    return set()


def _tfs(v) -> set:
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return set()
    return {t.strip().upper() for t in str(v).replace(";", ",").split(",") if t.strip() and t.strip().lower() != "nan"}


def _hits(tfs_a: set, genes_b: set, reg: dict) -> list[str]:
    return [f"{t}>{g}" for t in sorted(tfs_a) for g in sorted(genes_b & reg.get(t, set()))]


def add_regulatory_evidence(d: pd.DataFrame, collectri: dict, knocktf: dict, mode: str = "pairwise") -> pd.DataFrame:
    d = d.copy()
    target_to_tfs: dict[str, set] = {}
    for t, gs in collectri.items():
        for g in gs:
            target_to_tfs.setdefault(g, set()).add(t)
    cols = {k: [] for k in ["is_matched_collecttri", "is_matched_knockoff", "is_matched_tf_chipatlas",
                            "evidence_collectri", "evidence_knocktf", "evidence_chipatlas"]}
    for g1, g2, t1, t2 in zip(d["anchor1_genes"], d["anchor2_genes"], d["TF_anchor1"], d["TF_anchor2"]):
        g1, g2, t1, t2 = _genes(g1), _genes(g2), _tfs(t1), _tfs(t2)
        if mode == "pairwise":
            ct = _hits(t1, g2, collectri) + _hits(t2, g1, collectri)
            kt = _hits(t1, g2, knocktf) + _hits(t2, g1, knocktf)
            ca = sorted(t1 & t2)
        elif mode == "one_anchor":
            genes = g1 | g2
            regs = set().union(*[target_to_tfs.get(g, set()) for g in genes]) if genes else set()
            ct = sorted(f"{t}>{g}" for g in genes for t in target_to_tfs.get(g, set()))
            kt = _hits(regs | t1 | t2, genes, knocktf)
            ca = sorted(t1 | t2)
        else:
            raise ValueError("evidence_mode must be 'pairwise' or 'one_anchor'")
        for k, v in [("collectri", ct), ("knocktf", kt), ("chipatlas", ca)]:
            cols[f"evidence_{k}"].append(";".join(dict.fromkeys(v)))
        cols["is_matched_collecttri"].append(int(bool(ct)))
        cols["is_matched_knockoff"].append(int(bool(kt)))
        cols["is_matched_tf_chipatlas"].append(int(bool(ca)))
    for k, v in cols.items():
        d[k] = v
    return d
