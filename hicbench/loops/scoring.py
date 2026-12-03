"""Evidence scores of a loop set relative to the ground-truth (experimental Hi-C) loops of the same caller.

Per loop
    n_interaction_marks      number of assays (ChIA-PET / HiChIP) supporting the loop
    interaction_evidence_2   1 if >= min_marks (default 2) assays support the loop
    regulatory_weighted      3 x CollecTRI + 2 x KnockTF + 1 x ChIP-Atlas  (0..6, weights configurable)
    n_regulatory_db          number of databases supporting the loop

Per loop set (model x loop caller), separately for genomic loci INTERACTION and REGULATORY evidence:
    R  recovery relative to ground truth, mean over assays / databases
           interaction: recovery rate (ref loops recovered / ref loops) of the set / that of the GT loops
           regulatory : loops with evidence (in the E-P subset) / the same number for the GT loops
    P  precision vs ground truth, mean over assays / databases: loops WITH the evidence that match a GT loop
       (both anchors within `slack` = 1 kb) / loops with the evidence         (GT itself: P = 1)
    C  evidence per loop relative to ground truth
           interaction: fraction of loops with interaction_evidence_2 / that of the GT loops
           regulatory : mean regulatory_weighted / 6 / that of the GT loops
    score = geometric mean of R, P, C after clipping each to [floor, cap] = [0.01, 1] (missing -> floor)
            -> 1 = as good as the experimental Hi-C; a model scores high only when all three parts are good
Loop validity score = mean of the interaction and the regulatory score.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

DB_WEIGHTS = {"CollecTRI": 3, "KnockTF": 2, "ChIP-Atlas": 1}
FLAG = {"CollecTRI": "is_matched_collecttri", "KnockTF": "is_matched_knockoff", "ChIP-Atlas": "is_matched_tf_chipatlas"}


def add_scores(d: pd.DataFrame, marks: list[str], db_weights: dict = DB_WEIGHTS, min_marks: int = 2) -> pd.DataFrame:
    d = d.copy()
    d["n_interaction_marks"] = d[marks].sum(axis=1).astype(int) if marks else 0
    d["interaction_evidence_1"] = (d["n_interaction_marks"] >= 1).astype(int)
    d["interaction_evidence_2"] = (d["n_interaction_marks"] >= min_marks).astype(int)
    dbs = [k for k in db_weights if FLAG[k] in d]
    d["regulatory_weighted"] = sum(d[FLAG[k]].astype(int) * w for k, w in db_weights.items() if k in dbs)
    d["n_regulatory_db"] = sum(d[FLAG[k]].astype(int) for k in dbs) if dbs else 0
    d["any_evidence"] = ((d["interaction_evidence_1"] == 1) | (d["n_regulatory_db"] >= 1)).astype(int)
    return d


def _ratio(a, b):
    return a / b if b and np.isfinite(b) else np.nan


def set_summary(d: pd.DataFrame, gt: pd.DataFrame, matched_set: set, matched_gt: set, is_gt: bool,
                marks: list[str], ref_summ: dict, db_weights: dict, ep_subset: bool) -> dict:
    """Counts, recovery, precision / recall of one loop set (`matched_*`: row positions that match the
    other set, from loops.intervals.matched_ids)."""
    n = len(d)
    ep = d["enhancer_promoter"].astype(bool).to_numpy() if "enhancer_promoter" in d else np.ones(n, bool)
    gt_ep = gt["enhancer_promoter"].astype(bool).to_numpy() if "enhancer_promoter" in gt else np.ones(len(gt), bool)
    in_set = np.isin(np.arange(n), list(matched_set))
    in_gt = np.isin(np.arange(len(gt)), list(matched_gt))
    row = {"loops": n, "enhancer-promoter loops": int(ep.sum()),
           "loops matching ground truth": int(in_set.sum()),
           "precision (all loops)": 1.0 if is_gt else _ratio(in_set.sum(), n),
           "recall (all loops)": 1.0 if is_gt else _ratio(in_gt.sum(), len(gt))}
    # --------------------------------------------------- interaction evidence
    for m in marks:
        f, fg = d[m].to_numpy().astype(bool), gt[m].to_numpy().astype(bool)
        s = ref_summ[m]
        prec = 1.0 if is_gt else _ratio((f & in_set).sum(), f.sum())
        rec = 1.0 if is_gt else _ratio((fg & in_gt).sum(), fg.sum())
        row.update({f"{m}: loops with evidence": int(f.sum()), f"{m}: % loops": _ratio(100 * f.sum(), n),
                    f"{m}: ref loops recovered": s["ref loops recovered"], f"{m}: recovery rate": s["recovery rate"],
                    f"{m}: recovery efficiency": s["recovery efficiency"], f"{m}: precision": prec,
                    f"{m}: recall": rec, f"{m}: F1": _f1(prec, rec)})
    if marks:
        k = d["n_interaction_marks"]
        for i in range(len(marks) + 1):
            row[f"loops with {i} interaction assays"] = int((k == i).sum())
        row["loops with >= 1 interaction assay"] = int((k >= 1).sum())
        row["loops with >= 2 interaction assays"] = int((k >= 2).sum())
    # --------------------------------------------------- regulatory evidence
    for db in [x for x in db_weights if FLAG[x] in d]:
        f, fg = d[FLAG[db]].to_numpy().astype(bool), gt[FLAG[db]].to_numpy().astype(bool)
        sub, gsub = (f & ep, fg & gt_ep) if ep_subset else (f, fg)
        prec = 1.0 if is_gt else _ratio((sub & in_set).sum(), sub.sum())
        rec = 1.0 if is_gt else _ratio((gsub & in_gt).sum(), gsub.sum())
        row.update({f"{db}: loops with evidence": int(f.sum()),
                    f"{db}: loops with evidence (scored subset)": int(sub.sum()),
                    f"{db}: % loops": _ratio(100 * f.sum(), n), f"{db}: precision": prec,
                    f"{db}: recall": rec, f"{db}: F1": _f1(prec, rec)})
    if "n_regulatory_db" in d:
        k = d["n_regulatory_db"]
        row["loops with >= 1 database"] = int((k >= 1).sum())
        row["loops with >= 2 databases"] = int((k >= 2).sum())
        row["loops with all databases"] = int((k == len([x for x in db_weights if FLAG[x] in d])).sum())
    # --------------------------------------------------- combined
    if marks and "n_regulatory_db" in d:
        both = (d["n_interaction_marks"] >= 1) & (d["n_regulatory_db"] >= 1)
        row["loops with interaction AND regulatory evidence"] = int(both.sum())
        row["loops with any evidence"] = int(d["any_evidence"].sum())
        row["loops without evidence"] = int(n - d["any_evidence"].sum())
    row["_frac_interaction_2"] = _ratio(d["interaction_evidence_2"].sum(), n) if marks else np.nan
    row["_reg_weighted_per_loop"] = _ratio(d["regulatory_weighted"].sum() / sum(db_weights.values()), n)
    return row


def _f1(p, r):
    if p != p or r != r:
        return np.nan
    return 0.0 if p + r == 0 else 2 * p * r / (p + r)


def rpc_scores(summ: pd.DataFrame, gt_name: str, marks: list[str], dbs: list[str], ep_subset: bool,
               cap: float = 1.0, floor: float = 0.01) -> pd.DataFrame:
    """Add R, P, C and scores to the summary rows of ONE loop caller (rows = loop sets)."""
    s = summ.copy()
    g = s[s["set"] == gt_name]
    if g.empty:
        raise ValueError(f"ground-truth set {gt_name!r} not found")
    g = g.iloc[0]
    count = "loops with evidence (scored subset)"
    parts = {}
    if marks:
        parts["Interaction"] = (
            pd.concat([s[f"{m}: recovery rate"] / g[f"{m}: recovery rate"] for m in marks], axis=1).mean(axis=1),
            s[[f"{m}: precision" for m in marks]].mean(axis=1),
            s["_frac_interaction_2"] / g["_frac_interaction_2"])
    if dbs:
        parts["Regulatory"] = (
            pd.concat([s[f"{d}: {count}"] / g[f"{d}: {count}"] for d in dbs], axis=1).mean(axis=1),
            s[[f"{d}: precision" for d in dbs]].mean(axis=1),
            s["_reg_weighted_per_loop"] / g["_reg_weighted_per_loop"])
    scores = []
    for name, (R, P, C) in parts.items():
        R, P, C = [x.replace([np.inf, -np.inf], np.nan) for x in (R, P, C)]
        is_gt = s["set"] == gt_name               # the reference itself: 1 by definition (also when 0 / 0)
        R, P, C = R.where(~is_gt, 1.0), P.where(~is_gt, 1.0), C.where(~is_gt, 1.0)
        s[f"{name} R"], s[f"{name} P"], s[f"{name} C"] = R, P, C
        clipped = pd.concat([R, P, C], axis=1).fillna(0).clip(lower=floor, upper=cap)
        s[f"{name} score"] = np.exp(np.log(clipped).mean(axis=1))
        scores.append(f"{name} score")
    s["Loop validity score"] = s[scores].mean(axis=1) if scores else np.nan
    return s.drop(columns=["_frac_interaction_2", "_reg_weighted_per_loop"])
