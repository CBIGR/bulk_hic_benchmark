"""Compare models on the per-chromosome performance tables, with significance tests.

Configuration (YAML, see configs/compare_example.yaml):

    output_dir: results/compare
    format: csv                     # csv | xlsx | both
    metrics: [isl_pearson, oe, scc, norm_inv_mse, dsc]      # any column <metric>_mean of the tables
    runs:                           # one entry per model x dataset (cell line)
      - model: C.Origami
        dataset: K562
        performance: results/perf/C.Origami_K562_chromosomes.csv     # hicbench performance output
        scc: results/scc/C.Origami_K562_scc.csv                      # optional (hicbench scc output)
        windows: results/perf/C.Origami_K562_windows.csv             # optional, for window-level tests
        train_chromosomes: [1, 3, 5]                                 # optional, chromosomes seen in training
        trained_cell_line: true                                      # optional
    options: {alpha: 0.05, pairwise_correction: holm, negative: clip, block_mb: 10, mixed_model: false}

Older tables (<model>_<dataset>_results.csv of the original scripts: model_name, dataset, chromosome,
isl_pearson_mean, ...) and the hicrep_scc.R output (chrom, scc) are read as well.

Tests (blocks = chromosomes, so models are compared on the same chromosomes):
  * per dataset x metric: Friedman test over all models; pairwise two-sided Wilcoxon signed-rank tests
    (paired by chromosome), corrected over the model pairs (Holm by default); a pair is called significant
    only if the Friedman test is significant
  * mean rank of every model (1 = best) per dataset x metric and overall
  * optional (windows given): per chromosome Kruskal-Wallis over the window values of all models (BH over
    chromosomes) + pairwise Mann-Whitney U (BH); chromosome-drop test = each chromosome vs the rest of the
    genome of the same model (10-Mb block means, one-sided Mann-Whitney U, BH; significant if p_adj < alpha)
  * optional: linear mixed model  value ~ C(model) + (1 | chromosome), likelihood-ratio test vs null model

Outputs: summary_by_model, friedman, wilcoxon_pairs, mean_ranks (+ kruskal_per_chromosome,
mannwhitney_pairs, chromosome_drop, mixed_model) and comparison.xlsx with all tables.
"""
from __future__ import annotations

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import friedmanchisquare, kruskal, mannwhitneyu, wilcoxon
from statsmodels.stats.multitest import multipletests

from ..utils import LOG, normalize_chrom, save_table, save_workbook, stars

DEFAULT_OPTIONS = {"alpha": 0.05, "pairwise_correction": "holm", "negative": "clip", "block_mb": 10,
                   "min_blocks": 3, "min_ref_blocks": 5, "mixed_model": False}
LOWER_IS_BETTER = {"mse", "fid"}
WINDOW_COLUMN = {"isl_pearson": "isl_pearson", "oe": "oe", "dsc": "dsc", "scc": "scc", "mse": "mse",
                 "norm_inv_mse": "mse"}


def _read_performance(path: str) -> pd.DataFrame:
    d = pd.read_csv(path)
    d = d.drop(columns=[c for c in d.columns if str(c).startswith("Unnamed")])
    d = d.rename(columns={"islp_mean": "isl_pearson_mean", "chroms": "chromosome", "chrom": "chromosome"})
    d["chromosome"] = d["chromosome"].map(normalize_chrom)
    return d


def _read_windows(path: str) -> pd.DataFrame:
    d = pd.read_csv(path)
    d = d.rename(columns={"chroms": "chromosome", "chrom": "chromosome"})
    d["chromosome"] = d["chromosome"].map(normalize_chrom)
    for c in set(WINDOW_COLUMN.values()):
        if c in d and d[c].dtype == object:          # old files: dsc stored as a text list per window
            d[c] = d[c].map(lambda v: np.nanmean([float(x) for x in str(v).strip("[]").split(",") if x.strip()])
                            if str(v).startswith("[") else pd.to_numeric(v, errors="coerce"))
    return d


class ModelComparison:
    def __init__(self, config: dict):
        self.cfg = config
        self.out = Path(config.get("output_dir", "results/compare"))
        self.fmt = config.get("format", "csv")
        self.overwrite = bool(config.get("overwrite", False))
        self.opt = {**DEFAULT_OPTIONS, **(config.get("options") or {})}
        self.metrics = list(config.get("metrics") or ["isl_pearson", "oe", "scc", "norm_inv_mse"])
        self.runs = config["runs"]
        self.alpha = float(self.opt["alpha"])

    # ------------------------------------------------------------------ data
    def collect(self) -> pd.DataFrame:
        parts = []
        for r in self.runs:
            d = _read_performance(r["performance"]) if r.get("performance") else pd.DataFrame()
            if r.get("scc"):
                s = pd.read_csv(r["scc"]).rename(columns={"chrom": "chromosome", "scc": "scc_mean"})
                s["chromosome"] = s["chromosome"].map(normalize_chrom)
                d = (d.drop(columns=[c for c in ["scc_mean"] if c in d]).merge(s[["chromosome", "scc_mean"]],
                                                                              on="chromosome", how="outer")
                     if len(d) else s[["chromosome", "scc_mean"]])
            d["model"], d["dataset"] = r["model"], r["dataset"]
            train = {normalize_chrom(c) for c in (r.get("train_chromosomes") or [])}
            d["chr_train"] = np.where(d["chromosome"].isin(train), "Train", "Unseen")
            d["cell_train"] = "Train" if r.get("trained_cell_line") else "Unseen"
            parts.append(d)
        data = pd.concat(parts, ignore_index=True)
        if "mse_mean" in data:                                       # normalised inverted MSE, per model
            inv = 1 / data["mse_mean"]
            g = inv.groupby(data["model"])
            data["norm_inv_mse_mean"] = (inv - g.transform("min")) / (g.transform("max") - g.transform("min"))
        neg = self.opt["negative"]
        for m in self.metrics:
            col = f"{m}_mean"
            if col not in data:
                LOG.warning("metric %s not found in the tables, skipped", m)
                continue
            if neg == "clip":
                data[col] = data[col].clip(lower=0)
            elif neg == "abs":
                data[col] = data[col].abs()
        self.metrics = [m for m in self.metrics if f"{m}_mean" in data]
        long = data.melt(id_vars=["model", "dataset", "chromosome", "chr_train", "cell_train"],
                         value_vars=[f"{m}_mean" for m in self.metrics], var_name="metric", value_name="value")
        long["metric"] = long["metric"].str.replace("_mean$", "", regex=True)
        return long.replace([np.inf, -np.inf], np.nan)

    # ------------------------------------------------------------------ chromosome-level tests
    def summary(self, long):
        g = long.groupby(["dataset", "metric", "model"])["value"]
        s = g.agg(n_chromosomes="count", mean="mean", sd="std", median="median").reset_index()
        s["se"] = s["sd"] / np.sqrt(s["n_chromosomes"])
        s["ci95_lower"], s["ci95_upper"] = s["mean"] - 1.96 * s["se"], s["mean"] + 1.96 * s["se"]
        sign = s["metric"].map(lambda m: 1 if m in LOWER_IS_BETTER else -1)
        s["rank"] = (s.assign(k=s["mean"] * sign).groupby(["dataset", "metric"])["k"].rank(method="min"))
        return s

    def friedman_wilcoxon(self, long):
        omni, pairs = [], []
        for (ds, metric), g in long.groupby(["dataset", "metric"]):
            wide = g.pivot_table(index="chromosome", columns="model", values="value").dropna()
            models = list(wide.columns)
            o = {"dataset": ds, "metric": metric, "test": "Friedman", "n_models": len(models),
                 "n_chromosomes": len(wide), "statistic": np.nan, "p": np.nan}
            if len(wide) >= 3 and len(models) >= 3:
                o["statistic"], o["p"] = friedmanchisquare(*[wide[m].values for m in models])
            omni.append(o)
            rows = []
            for m1, m2 in combinations(models, 2):
                d = wide[m1] - wide[m2]
                if len(d) < 3 or np.allclose(d, 0):
                    stat, p = np.nan, 1.0
                else:
                    stat, p = wilcoxon(wide[m1], wide[m2], alternative="two-sided")
                rows.append({"dataset": ds, "metric": metric, "model1": m1, "model2": m2,
                             "mean1": wide[m1].mean(), "mean2": wide[m2].mean(), "n": len(d), "statistic": stat,
                             "p": p})
            if rows:
                pr = pd.DataFrame(rows)
                pr["p_adj"] = multipletests(pr["p"].fillna(1), method=self.opt["pairwise_correction"])[1]
                omni_sig = (o["p"] < self.alpha) if len(models) >= 3 else True
                pr["significant"] = (pr["p_adj"] < self.alpha) & omni_sig
                better = np.where(pr["metric"].isin(LOWER_IS_BETTER), pr["mean1"] < pr["mean2"], pr["mean1"] > pr["mean2"])
                pr["better"] = np.where(pr["significant"], np.where(better, pr["model1"], pr["model2"]), "")
                pr["stars"] = [stars(p) if s else "ns" for p, s in zip(pr["p_adj"], pr["significant"])]
                pairs.append(pr)
        omni = pd.DataFrame(omni)
        omni["stars"] = omni["p"].map(stars)
        return omni, (pd.concat(pairs, ignore_index=True) if pairs else pd.DataFrame())

    def mean_ranks(self, long):
        rows = []
        for (ds, metric), g in long.groupby(["dataset", "metric"]):
            wide = g.pivot_table(index="chromosome", columns="model", values="value").dropna()
            asc = metric in LOWER_IS_BETTER
            r = wide.rank(axis=1, ascending=asc).mean()
            rows += [{"dataset": ds, "metric": metric, "model": m, "mean_rank": v} for m, v in r.items()]
        r = pd.DataFrame(rows)
        overall = r.groupby("model")["mean_rank"].mean().rename("overall_mean_rank").reset_index()
        wide = r.pivot_table(index="model", columns=["metric", "dataset"], values="mean_rank")
        wide.columns = [f"{m} | {d}" for m, d in wide.columns]
        return overall.merge(wide.reset_index(), on="model").sort_values("overall_mean_rank")

    def mixed_model(self, long):
        import statsmodels.formula.api as smf
        from scipy.stats import chi2
        rows = []
        for (ds, metric), g in long.groupby(["dataset", "metric"]):
            g = g.dropna(subset=["value"])
            if g["model"].nunique() < 2:
                continue
            try:
                full = smf.mixedlm("value ~ C(model)", g, groups=g["chromosome"]).fit(reml=False)
                null = smf.mixedlm("value ~ 1", g, groups=g["chromosome"]).fit(reml=False)
                lr = 2 * (full.llf - null.llf)
                dof = g["model"].nunique() - 1
                rows.append({"dataset": ds, "metric": metric, "LR": lr, "df": dof, "p": chi2.sf(lr, dof)})
            except Exception as e:                                       # noqa: BLE001
                LOG.warning("mixed model %s %s failed: %s", ds, metric, e)
        out = pd.DataFrame(rows)
        if len(out):
            out["stars"] = out["p"].map(stars)
        return out

    # ------------------------------------------------------------------ window-level tests
    def windows(self):
        parts = []
        for r in self.runs:
            if not r.get("windows"):
                continue
            w = _read_windows(r["windows"])
            w["model"], w["dataset"] = r["model"], r["dataset"]
            train = {normalize_chrom(c) for c in (r.get("train_chromosomes") or [])}
            w["chr_train"] = np.where(w["chromosome"].isin(train), "Train", "Unseen")
            parts.append(w)
        return pd.concat(parts, ignore_index=True) if parts else None

    def kruskal_tests(self, w):
        omni, pairs = [], []
        for metric in self.metrics:
            col = WINDOW_COLUMN.get(metric)
            if col not in w:
                continue
            for ds, wd in w.groupby("dataset"):
                block = []
                for chrom, g in wd.groupby("chromosome"):
                    groups = {m: gm[col].dropna().values for m, gm in g.groupby("model")}
                    groups = {m: v for m, v in groups.items() if len(v) >= 3}
                    if len(groups) < 3:
                        continue
                    try:
                        h, p = kruskal(*groups.values())
                    except ValueError:
                        h, p = np.nan, 1.0
                    block.append(({"dataset": ds, "metric": metric, "chromosome": chrom, "n_models": len(groups),
                                   "n_windows": int(sum(map(len, groups.values()))), "statistic": h, "p": p}, groups))
                if not block:
                    continue
                padj = multipletests([b[0]["p"] for b in block], method="fdr_bh")[1]
                for (b, groups), pa in zip(block, padj):
                    b["p_adj"], b["stars"] = pa, stars(pa)
                    omni.append(b)
                    if pa >= self.alpha:
                        continue
                    pr = [{"dataset": ds, "metric": metric, "chromosome": b["chromosome"], "model1": m1, "model2": m2,
                           "median1": np.median(groups[m1]), "median2": np.median(groups[m2]),
                           "p": mannwhitneyu(groups[m1], groups[m2], alternative="two-sided")[1]}
                          for m1, m2 in combinations(sorted(groups), 2)]
                    pr = pd.DataFrame(pr)
                    pr["p_adj"] = multipletests(pr["p"], method="fdr_bh")[1]
                    pr["stars"] = pr["p_adj"].map(stars)
                    pairs.append(pr)
        return pd.DataFrame(omni), (pd.concat(pairs, ignore_index=True) if pairs else pd.DataFrame())

    def chromosome_drop(self, w):
        """each chromosome vs the rest of the genome of the same model / dataset / training status."""
        bmb = float(self.opt["block_mb"])
        rows = []
        for metric in self.metrics:
            col = WINDOW_COLUMN.get(metric)
            if col not in w:
                continue
            sign = -1 if col in LOWER_IS_BETTER else 1                 # higher = better after this
            for (ds, model), wm in w.groupby(["dataset", "model"]):
                v = wm.assign(val=sign * wm[col], block=(wm["pos"] // (bmb * 1e6)).astype(int)).dropna(subset=["val"])
                blocks = v.groupby(["chromosome", "chr_train", "block"], as_index=False)["val"].mean()
                res = []
                for ch, b in blocks.groupby("chromosome"):
                    st = b["chr_train"].iloc[0]
                    ref = blocks[(blocks["chromosome"] != ch) & (blocks["chr_train"] == st)]
                    r = {"dataset": ds, "model": model, "metric": metric, "chromosome": ch, "chr_train": st,
                         "n_blocks": len(b), "n_ref_blocks": len(ref), "median_chr": sign * b["val"].median(),
                         "median_ref": sign * ref["val"].median(), "p": np.nan, "cliffs_delta": np.nan}
                    if len(b) >= self.opt["min_blocks"] and len(ref) >= self.opt["min_ref_blocks"]:
                        u, p = mannwhitneyu(b["val"], ref["val"], alternative="less")
                        r.update(p=p, cliffs_delta=2 * u / (len(b) * len(ref)) - 1)
                    res.append(r)
                res = pd.DataFrame(res)
                res["p_adj"] = np.nan
                ok = res["p"].notna()
                if ok.any():
                    res.loc[ok, "p_adj"] = multipletests(res.loc[ok, "p"], method="fdr_bh")[1]
                rows.append(res)
        out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()
        if len(out):
            out["median_diff"] = out["median_chr"] - out["median_ref"]
            out["significant_drop"] = out["p_adj"] < self.alpha
            out["stars"] = [stars(p) if s else "" for p, s in zip(out["p_adj"], out["significant_drop"])]
        return out

    # ------------------------------------------------------------------ main
    def run(self) -> dict[str, pd.DataFrame]:
        long = self.collect()
        out = {"values_long": long, "summary_by_model": self.summary(long)}
        out["friedman"], out["wilcoxon_pairs"] = self.friedman_wilcoxon(long)
        out["mean_ranks"] = self.mean_ranks(long)
        if self.opt["mixed_model"]:
            out["mixed_model"] = self.mixed_model(long)
        w = self.windows()
        if w is not None:
            out["kruskal_per_chromosome"], out["mannwhitney_pairs"] = self.kruskal_tests(w)
            out["chromosome_drop"] = self.chromosome_drop(w)
        fmts = ["csv", "xlsx"] if self.fmt == "both" else [self.fmt]
        for name, df in out.items():
            for f in fmts:
                save_table(df, self.out / name, fmt=f, overwrite=self.overwrite)
        save_workbook({k: v for k, v in out.items() if k != "values_long"}, self.out / "comparison", self.overwrite)
        return out
