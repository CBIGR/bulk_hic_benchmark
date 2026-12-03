"""Compare predicted and ground-truth contact maps window by window.

Input : two map sets (hicbench/io/contact_maps.py) with the same windows (prediction, ground truth)
Output: <out_dir>/<model>_<dataset>_windows.csv       one row per window, one column per metric
        <out_dir>/<model>_<dataset>_chromosomes.csv   per chromosome: <metric>_mean, _se, _upper, _lower,
                                                      n_windows (+ fid)  <- input of `hicbench compare`
        <out_dir>/<model>_<dataset>_summary.csv       mean over chromosomes
        <out_dir>/<model>_<dataset>_distance.csv      (optional) mean r per distance (distance-stratified)

Metrics (choose with metrics=[...]):  mse, isl_pearson, oe, dsc, scc, fid
    dsc of a window = mean of its per-distance Pearson r; scc = HiCRep SCC of the window (h = scc_h);
    fid = one value per chromosome (all windows of the chromosome).
max_distance_bp limits mse / oe / dsc / scc to contacts closer than this distance (e.g. 1 Mb); the
insulation score always uses the whole window.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ..io.contact_maps import MapSet
from ..utils import LOG, mean_se, parse_chroms, save_table
from . import metrics as M

METRICS = ["mse", "isl_pearson", "oe", "dsc", "scc", "fid"]
DEFAULT_METRICS = ["mse", "isl_pearson", "oe", "dsc", "scc"]
EPS = 1e-7


class PerformanceEvaluator:
    def __init__(self, pred: str, gt: str, model: str, dataset: str, resolution: int | None = None,
                 metrics=None, chroms=None, resize_gt: bool = False, insulation_radius_bins: int = 50,
                 insulation_pseudocount: float = 30, max_distance_bp: int | None = None, scc_h: int = 0,
                 fid_feature: int = 64, save_distance_curve: bool = False):
        self.pred, self.gt = MapSet(pred, resolution), MapSet(gt, resolution)
        self.res = int(resolution or self.pred.resolution or self.gt.resolution or 0)
        if not self.res:
            raise ValueError("resolution unknown: give --res or a metadata.json in the map set")
        self.model, self.dataset = model, dataset
        self.metrics = [m for m in (metrics or DEFAULT_METRICS)]
        bad = set(self.metrics) - set(METRICS)
        if bad:
            raise ValueError(f"unknown metrics {bad}; choose from {METRICS}")
        self.chroms = [c for c in parse_chroms(chroms) if self.pred.has(c) and self.gt.has(c)]
        if not self.chroms:
            raise FileNotFoundError("no chromosome present in both prediction and ground truth")
        self.resize_gt = resize_gt
        self.ins_r, self.ins_pc = insulation_radius_bins, insulation_pseudocount
        self.max_bins = None if max_distance_bp is None else int(max_distance_bp // self.res)
        self.scc_h, self.fid_feature, self.save_curve = scc_h, fid_feature, save_distance_curve

    # ------------------------------------------------------------------ helpers
    def _pairs(self, chrom: str):
        P, T = self.pred.load(chrom), self.gt.load(chrom)
        common = sorted(set(P) & set(T))
        if len(common) < len(P):
            LOG.warning("%s: %d prediction windows without ground truth skipped", chrom, len(P) - len(common))
        out = []
        for s in common:
            p, t = np.nan_to_num(P[s].astype(float), nan=0.0), np.nan_to_num(T[s].astype(float), nan=0.0)
            if p.shape != t.shape:
                if not self.resize_gt:
                    raise ValueError(f"{chrom}:{s} shapes differ {p.shape} vs {t.shape} (use --resize-gt)")
                from skimage.transform import resize
                t = resize(t, p.shape, anti_aliasing=True)
            # constant maps break correlations: nudge one pixel (as the original evaluation did)
            if np.ptp(p) == 0:
                p[0, 0] += EPS
            if np.ptp(t) == 0:
                t[0, 0] += EPS
            out.append((s, p, t))
        return out

    # ------------------------------------------------------------------ main
    def evaluate_chromosome(self, chrom: str):
        pairs = self._pairs(chrom)
        if not pairs:
            return pd.DataFrame(), {}, None
        n = pairs[0][1].shape[0]
        mask = M.band_mask(n, self.max_bins) if self.max_bins is not None else None
        rows, curves = [], []
        for s, p, t in pairs:
            r = {"model_name": self.model, "dataset": self.dataset, "chromosome": chrom, "pos": s}
            if "mse" in self.metrics:
                r["mse"] = M.mse(p, t, mask)
            if "isl_pearson" in self.metrics:
                r["isl_pearson"] = M.insulation_pearson(p, t, self.ins_r, self.ins_pc)
            if "dsc" in self.metrics:
                curve = M.distance_stratified(p, t, self.max_bins)
                r["dsc"] = float(np.nanmean(curve)) if np.isfinite(curve).any() else np.nan
                if self.save_curve:
                    curves.append(pd.DataFrame({"chromosome": chrom, "pos": s, "dist_bins": np.arange(len(curve)),
                                                "r": curve}))
            if "scc" in self.metrics:
                r["scc"] = M.scc_window(p, t, self.res, self.scc_h, self.max_bins)
            rows.append(r)
        win = pd.DataFrame(rows)
        if "oe" in self.metrics:
            win["oe"] = M.observed_vs_expected([p for _, p, _ in pairs], [t for _, _, t in pairs], mask)
        extra = {}
        if "fid" in self.metrics:
            acc = M.FIDAccumulator(self.fid_feature)
            for _, p, t in pairs:
                acc.update(p, t)
            extra["fid"] = acc.compute()
        curve_df = pd.concat(curves, ignore_index=True) if curves else None
        return win, extra, curve_df

    def run(self, out_dir: str | None = None, fmt: str = "csv", overwrite: bool = False):
        wins, chrom_rows, curves = [], [], []
        for chrom in self.chroms:
            win, extra, curve = self.evaluate_chromosome(chrom)
            if win.empty:
                continue
            wins.append(win)
            row = {"model_name": self.model, "dataset": self.dataset, "chromosome": chrom, "n_windows": len(win)}
            for m in [x for x in self.metrics if x != "fid"]:
                st = mean_se(win[m])
                row.update({f"{m}_mean": st["mean"], f"{m}_se": st["se"], f"{m}_upper": st["upper"],
                            f"{m}_lower": st["lower"]})
            row.update(extra)
            chrom_rows.append(row)
            if curve is not None:
                curves.append(curve)
            LOG.info("%s %s %s: %d windows  %s", self.model, self.dataset, chrom, len(win),
                     "  ".join(f"{m}={row.get(f'{m}_mean', row.get(m, np.nan)):.3f}" for m in self.metrics))
        windows = pd.concat(wins, ignore_index=True)
        chroms = pd.DataFrame(chrom_rows)
        value_cols = [c for c in chroms.columns if c.endswith("_mean")] + (["fid"] if "fid" in chroms else [])
        summary = pd.DataFrame([{"model_name": self.model, "dataset": self.dataset, "n_chromosomes": len(chroms),
                                 **{c: chroms[c].mean() for c in value_cols}}])
        tables = {"windows": windows, "chromosomes": chroms, "summary": summary}
        if curves:
            cv = pd.concat(curves, ignore_index=True)
            tables["distance"] = (cv.groupby("dist_bins")["r"].agg(["mean", "std", "count"]).reset_index()
                                  .assign(dist_bp=lambda d: d["dist_bins"] * self.res))
        if out_dir:
            stem = Path(out_dir) / f"{self.model}_{self.dataset}"
            for name, df in tables.items():
                save_table(df, f"{stem}_{name}", fmt=fmt, overwrite=overwrite)
        return tables
