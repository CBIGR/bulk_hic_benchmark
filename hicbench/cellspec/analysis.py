"""Do predicted loops capture cell-type-specific chromatin loops?

Input: loop calls of the SAME models (and of the experimental Hi-C = ground truth) in >= 2 cell lines,
for one or more loop callers (configs/cellspec_example.yaml):

    cells: [H1, IMR90, K562]
    ground_truth: Raw Hi-C
    callers:
      SIP:
        format: sip
        sets:                                    # set -> {cell: file}, or one path with {cell}
          Raw Hi-C:  "loops/sip/{cell}/raw/Loops.txt"
          C.Origami: {H1: ..., IMR90: ..., K562: ...}
    references:                                  # optional: ChIA-PET / HiChIP loops per assay and cell
      CTCF ChIA-PET: {H1: ..., IMR90: ..., K562: ...}

A loop = (chrom, bin of anchor-1 midpoint, bin of anchor-2 midpoint) at `resolution`; two loops match when
both bins are within `tolerance` bins. Loops outside [min_distance, max_distance] are dropped. Per caller,
only chromosomes present in the ground truth of all cell lines are used.

Analyses (tables in output_dir):
  00_loop_set_qc                    loops per set; sets whose files are byte-identical in all cell lines
  01_cross_cell_similarity          similarity of the loop sets of two cell lines (mean of both overlap
                                    fractions); invariance index = model similarity / GT similarity
                                    (> 1: the model changes less between cell lines than the real Hi-C)
  02_ground_truth_loop_categories   GT loops specific to one cell line / partially shared / shared
                                    (specific_mode union_callers: absent = no caller finds it in the other cells)
  03_cell_specificity_index         nCSI = (R_own - R_other) / (R_own + R_other) on the SAME cell-specific GT
                                    loops: R_own = recall by the prediction for that cell, R_other = mean recall
                                    by the predictions for the other cells. 0 = cell-invariant model.
                                    p: one-sided exact paired (binomial) test on discordant loops, BH;
                                    95 % CI: chromosome-block bootstrap
  04_cross_cell_baseline_F1         loop F1 of the model vs F1 of simply copying another cell's real loops
  05_reference_cell_specificity     nCSI on loops that a ChIA-PET / HiChIP assay finds only in one cell line
                                    (top n_ref strongest reference loops per cell)
  07_cell_specificity_scorecard     one row per set: similarity, invariance index, nCSI (Hi-C, references),
                                    recall of shared / own-specific loops, F1 / cross-cell baseline
"""
from __future__ import annotations

import hashlib
import itertools
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests

from ..io.loops import read_loop_file
from ..utils import LOG, save_table, save_workbook

DEFAULT_OPTIONS = {"resolution": 10000, "tolerance": 1, "min_distance": 10000, "max_distance": 2_000_000,
                   "min_loops": 30, "specific_mode": "union_callers", "n_boot": 1000, "seed": 1, "n_ref": 10000}


def _md5(path):
    h = hashlib.md5()
    if os.path.isdir(path):
        return None
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class CellSpecificityAnalysis:
    def __init__(self, config: dict):
        self.cfg = config
        self.out = Path(config.get("output_dir", "results/cellspec"))
        self.fmt = config.get("format", "csv")
        self.overwrite = bool(config.get("overwrite", False))
        self.cells = list(config["cells"])
        self.gt = config.get("ground_truth", "Raw Hi-C")
        self.callers = config["callers"]
        self.refs = config.get("references") or {}
        o = {**DEFAULT_OPTIONS, **(config.get("options") or {})}
        self.res, self.tol = int(o["resolution"]), int(o["tolerance"])
        self.min_d, self.max_d, self.min_loops = int(o["min_distance"]), int(o["max_distance"]), int(o["min_loops"])
        self.mode, self.n_boot, self.n_ref = o["specific_mode"], int(o["n_boot"]), int(o["n_ref"])
        self.rng = np.random.default_rng(int(o["seed"]))
        self.offsets = [(i, j) for i in range(-self.tol, self.tol + 1) for j in range(-self.tol, self.tol + 1)]
        names = []
        for spec in self.callers.values():
            names += [s for s in spec["sets"] if s not in names]
        self.models = [s for s in names if s != self.gt]
        self.all_sets = self.models + [self.gt]

    # ------------------------------------------------------------------ keys / matching
    def to_keys(self, chrom, s1, e1, s2, e2):
        a = ((np.asarray(s1) + np.asarray(e1)) // 2) // self.res
        b = ((np.asarray(s2) + np.asarray(e2)) // 2) // self.res
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        return list(zip(np.asarray(chrom).astype(str), lo.astype(int), hi.astype(int)))

    def hit(self, keys, target) -> np.ndarray:
        if not target or not len(keys):
            return np.zeros(len(keys), dtype=bool)
        return np.fromiter((any((c, a + i, b + j) in target for i, j in self.offsets) for c, a, b in keys),
                           dtype=bool, count=len(keys))

    def dist_ok(self, keys):
        d = np.array([(b - a) * self.res for _, a, b in keys]) if keys else np.array([])
        return (d >= self.min_d) & (d <= self.max_d)

    # ------------------------------------------------------------------ loading
    def _path(self, spec, cell):
        if isinstance(spec, dict):
            return spec.get(cell)
        return spec.format(cell=cell)

    def load(self):
        self.loops, qc = {}, []
        for tool, spec in self.callers.items():
            for name, sp in spec["sets"].items():
                for cell in self.cells:
                    f = self._path(sp, cell)
                    if not f or not (os.path.exists(f) or any(ch in f for ch in "*?")):
                        qc.append({"tool": tool, "cell": cell, "set": name, "file": f, "n_loops": np.nan, "md5": None})
                        continue
                    d = read_loop_file(f, caller=spec.get("format", "auto"))
                    d["key"] = self.to_keys(d["chr1"], d["x1"], d["x2"], d["y1"], d["y2"])
                    d = d[self.dist_ok(d["key"].tolist())].drop_duplicates("key").reset_index(drop=True)
                    d["chrom"] = [k[0] for k in d["key"]]
                    self.loops[(tool, cell, name)] = d
                    qc.append({"tool": tool, "cell": cell, "set": name, "file": f, "n_loops": len(d), "md5": _md5(f)})
        qc = pd.DataFrame(qc)
        self.common_chr = {}
        for tool in self.callers:
            sets = [set(self.loops[(tool, c, self.gt)]["chrom"]) for c in self.cells if (tool, c, self.gt) in self.loops]
            self.common_chr[tool] = set.intersection(*sets) if sets else set()
        for k in list(self.loops):
            self.loops[k] = self.loops[k][self.loops[k]["chrom"].isin(self.common_chr[k[0]])].reset_index(drop=True)
        qc["n_loops_used"] = [len(self.loops[(r.tool, r.cell, r.set)]) if (r.tool, r.cell, r.set) in self.loops
                              else np.nan for r in qc.itertuples()]
        n_files = qc.dropna(subset=["md5"]).groupby(["tool", "set"])["md5"].nunique().rename("n_distinct_files")
        qc = qc.merge(n_files, on=["tool", "set"], how="left")
        qc["identical_in_all_cells"] = qc["n_distinct_files"] == 1
        self.keyset = {k: set(v["key"]) for k, v in self.loops.items()}
        LOG.info("chromosomes used per caller: %s", {t: len(c) for t, c in self.common_chr.items()})
        return qc

    # ------------------------------------------------------------------ analyses
    def invariance(self):
        rows = []
        for tool in self.callers:
            for name in self.all_sets:
                for c1, c2 in itertools.combinations(self.cells, 2):
                    A, B = self.keyset.get((tool, c1, name)), self.keyset.get((tool, c2, name))
                    if A is None or B is None or min(len(A), len(B)) < self.min_loops:
                        continue
                    o12, o21 = self.hit(list(A), B).mean(), self.hit(list(B), A).mean()
                    rows.append({"tool": tool, "set": name, "pair": f"{c1}-{c2}", "n1": len(A), "n2": len(B),
                                 "overlap_1in2": o12, "overlap_2in1": o21, "similarity": (o12 + o21) / 2})
        inv = pd.DataFrame(rows)
        s = inv.groupby(["tool", "set"])["similarity"].mean().reset_index()
        gt = s[s["set"] == self.gt].set_index("tool")["similarity"]
        s["invariance_index"] = s["similarity"] / s["tool"].map(gt)
        return inv, s

    def gt_union(self, cell, tool):
        if self.mode == "same_caller":
            return self.keyset.get((tool, cell, self.gt), set())
        return set().union(*[self.keyset.get((t, cell, self.gt), set()) for t in self.callers])

    def gt_categories(self):
        self.gt_cat, rows = {}, []
        for tool in self.callers:
            for cell in self.cells:
                if (tool, cell, self.gt) not in self.keyset:
                    continue
                keys = sorted(self.keyset[(tool, cell, self.gt)])
                others = [c for c in self.cells if c != cell]
                n_present = np.vstack([self.hit(keys, self.gt_union(o, tool)) for o in others]).sum(0)
                cat = {"specific": [k for k, n in zip(keys, n_present) if n == 0],
                       "partial": [k for k, n in zip(keys, n_present) if 0 < n < len(others)],
                       "shared": [k for k, n in zip(keys, n_present) if n == len(others)]}
                self.gt_cat[(tool, cell)] = cat
                rows.append({"tool": tool, "cell": cell, **{c: len(v) for c, v in cat.items()}, "total": len(keys)})
        return pd.DataFrame(rows)

    def paired_specificity(self, own, others, chroms, n_boot):
        r_own, r_oth = own.mean(), np.mean([o.mean() for o in others])
        ncsi = (r_own - r_oth) / (r_own + r_oth) if (r_own + r_oth) > 0 else np.nan
        b = sum(int((own & ~o).sum()) for o in others)       # own hit, other miss
        c = sum(int((~own & o).sum()) for o in others)       # own miss, other hit
        p = binomtest(b, b + c, 0.5, alternative="greater").pvalue if b + c > 0 else 1.0
        chroms = np.asarray(chroms)
        uniq = np.unique(chroms)
        idx = {ch: np.where(chroms == ch)[0] for ch in uniq}
        vals = [np.nan]
        for _ in range(n_boot):
            sel = np.concatenate([idx[ch] for ch in self.rng.choice(uniq, len(uniq), replace=True)])
            ro, rt = own[sel].mean(), np.mean([o[sel].mean() for o in others])
            vals.append((ro - rt) / (ro + rt) if (ro + rt) > 0 else np.nan)
        lo, hi = np.nanpercentile(vals, [2.5, 97.5]) if np.isfinite(vals).any() else (np.nan, np.nan)
        return r_own, r_oth, ncsi, lo, hi, b, c, p

    def cell_specificity(self):
        hits, rm = {}, []
        for tool in self.callers:
            for name in self.all_sets:
                for cx in self.cells:
                    P = self.keyset.get((tool, cx, name))
                    if P is None:
                        continue
                    for cy in self.cells:
                        if (tool, cy) not in self.gt_cat:
                            continue
                        for cat in ["specific", "shared"]:
                            if cat == "shared" and cy != cx:
                                continue
                            keys = self.gt_cat[(tool, cy)][cat]
                            m = self.hit(keys, P)
                            hits[(tool, name, cx, cy, cat)] = m
                            rm.append({"tool": tool, "set": name, "pred_cell": cx, "gt_cell": cy, "category": cat,
                                       "n_gt": len(keys), "n_recovered": int(m.sum()),
                                       "recall": m.mean() if len(keys) else np.nan, "n_pred": len(P)})
        rows = []
        for tool in self.callers:
            for name in self.all_sets:
                for cy in self.cells:
                    own = hits.get((tool, name, cy, cy, "specific"))
                    others = [hits[(tool, name, cx, cy, "specific")] for cx in self.cells
                              if cx != cy and (tool, name, cx, cy, "specific") in hits]
                    if own is None or not others or not len(own):
                        continue
                    chroms = [k[0] for k in self.gt_cat[(tool, cy)]["specific"]]
                    r_own, r_oth, ncsi, lo, hi, b, c, p = self.paired_specificity(
                        own, others, chroms, self.n_boot if name != self.gt else 0)
                    sh = hits.get((tool, name, cy, cy, "shared"))
                    n_pred = len(self.keyset[(tool, cy, name)])
                    rows.append({"tool": tool, "set": name, "cell": cy, "n_pred": n_pred,
                                 "n_other_predictions": len(others), "reliable": n_pred >= self.min_loops,
                                 "n_specific_gt": len(own), "recall_own_specific": r_own,
                                 "recall_other_specific": r_oth,
                                 "recall_shared": sh.mean() if sh is not None and len(sh) else np.nan,
                                 "nCSI": ncsi, "nCSI_lo": lo, "nCSI_hi": hi,
                                 "own_only_hits": b, "other_only_hits": c, "p_paired": p})
        csi = pd.DataFrame(rows)
        mask = csi["set"] != self.gt
        csi["p_adj"] = np.nan
        if mask.any():
            csi.loc[mask, "p_adj"] = multipletests(csi.loc[mask, "p_paired"].fillna(1), method="fdr_bh")[1]
        return pd.DataFrame(rm), csi

    def _prf(self, pred, truth):
        if not pred or not truth:
            return np.nan, np.nan, np.nan
        p, r = self.hit(list(pred), truth).mean(), self.hit(list(truth), pred).mean()
        return p, r, (2 * p * r / (p + r) if p + r else 0.0)

    def baseline(self):
        rows = []
        for tool in self.callers:
            for cx in self.cells:
                T = self.keyset.get((tool, cx, self.gt))
                if T is None:
                    continue
                for name in self.models:
                    P = self.keyset.get((tool, cx, name))
                    if P is None:
                        continue
                    p, r, f = self._prf(P, T)
                    rows.append({"tool": tool, "cell": cx, "predictor": name, "kind": "model", "precision": p,
                                 "recall": r, "F1": f, "n_pred": len(P)})
                for cy in self.cells:
                    if cy == cx or (tool, cy, self.gt) not in self.keyset:
                        continue
                    p, r, f = self._prf(self.keyset[(tool, cy, self.gt)], T)
                    rows.append({"tool": tool, "cell": cx, "predictor": f"GT of {cy}", "kind": "cross-cell baseline",
                                 "precision": p, "recall": r, "F1": f, "n_pred": len(self.keyset[(tool, cy, self.gt)])})
        base = pd.DataFrame(rows)
        bl = base[base["kind"] == "cross-cell baseline"].groupby(["tool", "cell"])["F1"].mean().rename("baseline_F1")
        base = base.merge(bl, on=["tool", "cell"], how="left")
        base["F1_over_baseline"] = base["F1"] / base["baseline_F1"]
        return base

    def _read_ref(self, path, all_chr):
        first = pd.read_csv(path, sep="\t", nrows=1, header=None)
        has_header = not str(first.iloc[0, 1]).isdigit()
        d = pd.read_csv(path, sep="\t", header=0 if has_header else None)
        cols = list(d.columns)
        score = d[cols[6]] if len(cols) > 6 else pd.Series(1, index=d.index)       # PET / contact count
        out = pd.DataFrame({"chrom": d[cols[0]].astype(str), "c2": d[cols[3]].astype(str),
                            "score": pd.to_numeric(score, errors="coerce")})
        out["chrom"] = out["chrom"].where(out["chrom"].str.startswith("chr"), "chr" + out["chrom"])
        out["c2"] = out["c2"].where(out["c2"].str.startswith("chr"), "chr" + out["c2"])
        out["key"] = self.to_keys(out["chrom"], d[cols[1]], d[cols[2]], d[cols[4]], d[cols[5]])
        out = out[(out["chrom"] == out["c2"]) & out["chrom"].isin(all_chr)]
        out = out[self.dist_ok(out["key"].tolist())]
        return out.groupby("key", as_index=False)["score"].max()

    def references(self):
        refs = {a: {c: p for c, p in d.items() if p and os.path.exists(p)} for a, d in self.refs.items()}
        refs = {a: d for a, d in refs.items() if len(d) >= 2}
        if not refs:
            return None, None, None
        all_chr = set().union(*self.common_chr.values())
        R = {}
        for assay, d in refs.items():
            for cell, path in d.items():
                r = self._read_ref(path, all_chr)
                R[(assay, cell)] = {"all": set(r["key"]), "strong": list(r.nlargest(self.n_ref, "score")["key"])}
        spec, rows = {}, []
        for assay, d in refs.items():
            cells = list(d)
            for cx in cells:
                strong = R[(assay, cx)]["strong"]
                absent = np.ones(len(strong), dtype=bool)
                for cy in cells:
                    if cy != cx:
                        absent &= ~self.hit(strong, R[(assay, cy)]["all"])
                spec[(assay, cx)] = [k for k, a in zip(strong, absent) if a]
                rows.append({"assay": assay, "cell": cx, "n_strong": len(strong), "n_specific": int(absent.sum()),
                             "compared_with": ",".join(c for c in cells if c != cx)})
        refcat = pd.DataFrame(rows)
        rh, rec = {}, []
        for assay, d in refs.items():
            cells = list(d)
            for tool in self.callers:
                for name in self.all_sets:
                    for cy in cells:
                        sk = [k for k in spec[(assay, cy)] if k[0] in self.common_chr[tool]]
                        for cx in cells:
                            P = self.keyset.get((tool, cx, name))
                            if P is None:
                                continue
                            m = self.hit(sk, P)
                            rh[(assay, tool, name, cx, cy)] = m
                            rec.append({"assay": assay, "tool": tool, "set": name, "pred_cell": cx, "ref_cell": cy,
                                        "n_ref": len(sk), "n_recovered": int(m.sum()),
                                        "recall": m.mean() if len(sk) else np.nan, "n_pred": len(P)})
        rows = []
        for assay, d in refs.items():
            cells = list(d)
            for tool in self.callers:
                for name in self.all_sets:
                    for cy in cells:
                        own = rh.get((assay, tool, name, cy, cy))
                        others = [rh[(assay, tool, name, cx, cy)] for cx in cells
                                  if cx != cy and (assay, tool, name, cx, cy) in rh]
                        if own is None or not others or not len(own):
                            continue
                        chroms = [k[0] for k in spec[(assay, cy)] if k[0] in self.common_chr[tool]]
                        r_own, r_oth, ncsi, lo, hi, b, c, p = self.paired_specificity(own, others, chroms, 0)
                        rows.append({"assay": assay, "tool": tool, "set": name, "cell": cy,
                                     "n_pred": len(self.keyset[(tool, cy, name)]), "n_ref_specific": len(own),
                                     "recall_own": r_own, "recall_other": r_oth, "nCSI": ncsi,
                                     "own_only_hits": b, "other_only_hits": c, "p_paired": p})
        refcsi = pd.DataFrame(rows)
        if len(refcsi):
            refcsi["p_adj"] = multipletests(refcsi["p_paired"].fillna(1), method="fdr_bh")[1]
        return refcat, pd.DataFrame(rec), refcsi

    def scorecard(self, inv_sum, csi, base, refcsi):
        def mean_ok(df, col, flt=None):
            d = df if flt is None else df[flt]
            return d.groupby("set")[col].mean()
        sc = pd.DataFrame(index=self.all_sets)
        sc["cross-cell similarity (predicted loops)"] = inv_sum.groupby("set")["similarity"].mean()
        sc["invariance index (model / GT)"] = inv_sum.groupby("set")["invariance_index"].mean()
        sc["nCSI (Hi-C GT)"] = mean_ok(csi, "nCSI", csi["reliable"])
        sc["nCSI significant (BH < 0.05)"] = csi[csi["reliable"]].groupby("set")["p_adj"].apply(
            lambda s: f"{int((s < 0.05).sum())}/{len(s)}")
        if refcsi is not None and len(refcsi):
            ok = refcsi["n_pred"] >= self.min_loops
            sc["nCSI (ChIA-PET/HiChIP)"] = mean_ok(refcsi, "nCSI", ok)
        sc["recall shared (%)"] = mean_ok(csi, "recall_shared", csi["reliable"]) * 100
        sc["recall own-specific (%)"] = mean_ok(csi, "recall_own_specific", csi["reliable"]) * 100
        sc["F1 / cross-cell baseline"] = base[base["kind"] == "model"].groupby("predictor")["F1_over_baseline"].mean()
        sc.loc[self.gt, ["F1 / cross-cell baseline", "nCSI significant (BH < 0.05)"]] = np.nan
        return sc.reset_index().rename(columns={"index": "set"})

    # ------------------------------------------------------------------ main
    def run(self) -> dict[str, pd.DataFrame]:
        out = {"00_loop_set_qc": self.load()}
        inv, inv_sum = self.invariance()
        out["01_cross_cell_similarity_pairs"], out["01_cross_cell_similarity"] = inv, inv_sum
        out["02_ground_truth_loop_categories"] = self.gt_categories()
        out["03_recall_matrix_long"], csi = self.cell_specificity()
        out["03_cell_specificity_index"] = csi
        base = self.baseline()
        out["04_cross_cell_baseline_F1"] = base
        refcat, refrec, refcsi = self.references()
        if refcat is not None:
            out["05_reference_specific_loops"], out["05_reference_recall_long"] = refcat, refrec
            out["05_reference_cell_specificity"] = refcsi
        out["07_cell_specificity_scorecard"] = self.scorecard(inv_sum, csi, base, refcsi)
        fmts = ["csv", "xlsx"] if self.fmt == "both" else [self.fmt]
        for name, df in out.items():
            for f in fmts:
                save_table(df, self.out / name, fmt=f, overwrite=self.overwrite)
        save_workbook(out, self.out / "cell_specificity", self.overwrite)
        return out
