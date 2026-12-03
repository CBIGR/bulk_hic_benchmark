"""Loop evidence analysis: loop calls of predicted maps vs loop calls of the experimental (ground-truth) map.

Configuration (YAML, see configs/loops_example.yaml):

    output_dir: results/loops_K562
    format: csv                      # csv | xlsx | both (summary tables); per-loop tables: loop_table_format
    ground_truth: Raw Hi-C           # name of the ground-truth set inside every caller
    callers:                         # caller -> {format, sets: {set name: loop file}}
      SIP:      {format: sip,      sets: {Raw Hi-C: .../raw/Loops.txt, C.Origami: .../corigami/Loops.txt}}
      HiCCUPS:  {format: hiccups,  sets: {...}}
    resources:                       # only needed for loop files that are not annotated yet
      gtf: gencode.v48.basic.annotation.gtf.gz
      enhancers: enhancer_K562.bed
      chipatlas: Oth.Bld.10.AllAg.K-562.bed
      collectri: collectri.csv       # or "download" (decoupler)
      knocktf: knocktf_K562.csv      # gene, TF, label (1 = significant knock-down target)
    interaction_evidence:            # assay -> reference loops (BEDPE)
      H3K4me3: ...  H3K4me1: ...  H3K27ac: ...  RAD21: ...  Pol II: ...  CTCF: ...
    options: {evidence_mode: pairwise, match_slack: 1000, recovery_offset: 50, regulatory_subset: enhancer_promoter,
              min_marks: 2, db_weights: {CollecTRI: 3, KnockTF: 2, ChIP-Atlas: 1}, cap: 1.0, floor: 0.01}

Outputs (output_dir):
    loop_summary.(csv|xlsx)          one row per caller x loop set: counts, recovery, precision / recall,
                                     R / P / C and scores (interaction, regulatory, loop validity)
    loop_scores_by_set.(csv|xlsx)    the scores averaged over loop callers (one row per loop set / model)
    loops_annotated/<caller>/<set>.csv   every loop with its anchor annotation and evidence columns
    loop_analysis.xlsx               all summary tables in one workbook (if openpyxl is installed)
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from ..io.loops import read_loop_file
from ..utils import LOG, save_table, save_workbook
from .annotation import ANNOT_COLS, AnchorAnnotator, enhancer_promoter
from .interaction import interaction_evidence, read_references
from .intervals import matched_ids
from .regulatory import FLAGS, add_regulatory_evidence, load_collectri, load_knocktf
from .scoring import DB_WEIGHTS, FLAG, add_scores, rpc_scores, set_summary

DEFAULT_OPTIONS = {"evidence_mode": "pairwise", "match_slack": 1000, "match_grid": None, "recovery_offset": 50,
                   "regulatory_subset": "enhancer_promoter", "min_marks": 2, "db_weights": DB_WEIGHTS,
                   "cap": 1.0, "floor": 0.01, "autosomes_only": True, "loop_table_format": "csv"}


def snap(d: pd.DataFrame, grid: int | None) -> pd.DataFrame:
    """anchor coordinates rounded to a common grid (only for matching with the ground truth).
    Use when models predict at another resolution than the ground truth (e.g. 8192 bp vs 10 kb);
    match_grid: 10000 reproduces the manuscript (np.round, i.e. half to even)."""
    if not grid:
        return d
    d = d.copy()
    for c in ["x1", "x2", "y1", "y2"]:
        d[c] = (np.round(d[c] / grid) * grid).astype(np.int64)
    return d


class LoopEvidenceAnalysis:
    def __init__(self, config: dict):
        self.cfg = config
        self.out = Path(config.get("output_dir", "results/loops"))
        self.fmt = config.get("format", "csv")
        self.gt = config.get("ground_truth", "Raw Hi-C")
        self.callers = config["callers"]
        self.res = config.get("resources", {}) or {}
        self.refs_spec = config.get("interaction_evidence", {}) or {}
        self.opt = {**DEFAULT_OPTIONS, **(config.get("options") or {})}
        self.overwrite = bool(config.get("overwrite", False))
        for c, spec in self.callers.items():
            if self.gt not in spec["sets"]:
                raise ValueError(f"caller {c}: ground-truth set {self.gt!r} missing")

    # ------------------------------------------------------------------ steps
    def load(self) -> dict[tuple[str, str], pd.DataFrame]:
        tables = {}
        for caller, spec in self.callers.items():
            for name, path in spec["sets"].items():
                d = read_loop_file(path, caller=spec.get("format", "auto"), keep_extra=True,
                                   autosomes_only=self.opt["autosomes_only"])
                tables[(caller, name)] = d
                LOG.info("%-9s %-14s %7d loops  (%s)", caller, name, len(d), path)
        return tables

    def annotate(self, tables):
        ann = AnchorAnnotator(self.res.get("gtf"), self.res.get("enhancers"), self.res.get("chipatlas"),
                              int(self.opt.get("promoter_window", 2000)))
        keyed = {f"{c}\t{s}": d for (c, s), d in tables.items()}
        keyed = ann.annotate(keyed)
        return {tuple(k.split("\t")): d for k, d in keyed.items()}

    def regulatory(self, tables):
        if not (self.res.get("collectri") and self.res.get("knocktf")):
            have = all(set(FLAGS.values()) <= set(d.columns) for d in tables.values())
            if not have:
                raise ValueError("resources.collectri and resources.knocktf are needed for regulatory evidence")
            LOG.warning("no CollecTRI / KnockTF given: the regulatory flags already in the loop files are used")
            return tables
        collectri = load_collectri(self.res["collectri"])
        knocktf = load_knocktf(self.res["knocktf"], **(self.res.get("knocktf_columns") or {}))
        return {k: add_regulatory_evidence(d, collectri, knocktf, self.opt["evidence_mode"]) for k, d in tables.items()}

    # ------------------------------------------------------------------ main
    def run(self) -> dict[str, pd.DataFrame]:
        tables = self.load()
        tables = self.annotate(tables)
        tables = self.regulatory(tables)
        refs = read_references(self.refs_spec) if self.refs_spec else {}
        marks = list(refs)
        weights = {k: v for k, v in self.opt["db_weights"].items()}
        dbs = [k for k in weights if FLAG[k] in next(iter(tables.values()))]
        ep_subset = self.opt["regulatory_subset"] == "enhancer_promoter"

        rows, annotated = [], {}
        for caller in self.callers:
            sets = {s: d for (c, s), d in tables.items() if c == caller}
            ref_summ = {}
            for name, d in sets.items():
                d = d.reset_index(drop=True)
                d["enhancer_promoter"] = enhancer_promoter(d)
                flags, ref_summ[name] = interaction_evidence(d, refs, int(self.opt["recovery_offset"]))
                for m in marks:
                    d[m] = flags[m].values
                sets[name] = add_scores(d, marks, weights, int(self.opt["min_marks"]))
            gt = sets[self.gt]
            caller_rows = []
            for name, d in sets.items():
                is_gt = name == self.gt
                if is_gt:
                    ms, mg = set(range(len(d))), set(range(len(gt)))
                else:
                    grid = self.opt.get("match_grid")
                    ms, mg = matched_ids(snap(d, grid), snap(gt, grid), mode="slack",
                                         slack=int(self.opt["match_slack"]))
                d["matches_ground_truth"] = [int(i in ms) for i in range(len(d))]
                r = set_summary(d, gt, ms, mg, is_gt, marks, ref_summ[name], weights, ep_subset)
                caller_rows.append({"caller": caller, "set": name, "is_ground_truth": is_gt, **r})
                annotated[(caller, name)] = d
            summ = rpc_scores(pd.DataFrame(caller_rows), self.gt, marks, dbs, ep_subset,
                              cap=float(self.opt["cap"]), floor=float(self.opt["floor"]))
            rows.append(summ)
            LOG.info("%s: %s", caller, ", ".join(f"{s} {v:.2f}" for s, v in zip(summ["set"], summ["Loop validity score"])))

        summary = pd.concat(rows, ignore_index=True)
        score_cols = [c for c in summary.columns if c.endswith((" R", " P", " C", " score"))]
        by_set = (summary.groupby("set", sort=False)[score_cols].mean()
                  .sort_values("Loop validity score", ascending=False).reset_index())
        by_set.insert(1, "n_callers", summary.groupby("set", sort=False).size().reindex(by_set["set"]).values)
        self.save(summary, by_set, annotated)
        return {"summary": summary, "scores_by_set": by_set, "loops": annotated}

    # ------------------------------------------------------------------ output
    def save(self, summary, by_set, annotated):
        fmts = ["csv", "xlsx"] if self.fmt == "both" else [self.fmt]
        for f in fmts:
            save_table(summary, self.out / "loop_summary", fmt=f, overwrite=self.overwrite)
            save_table(by_set, self.out / "loop_scores_by_set", fmt=f, overwrite=self.overwrite)
        lf = self.opt["loop_table_format"]
        for (caller, name), d in annotated.items():
            safe = "".join(ch if ch.isalnum() or ch in "-._" else "_" for ch in name)
            front = ["chr1", "x1", "x2", "chr2", "y1", "y2"]
            cols = front + [c for c in d.columns if c not in front]
            save_table(d[cols], self.out / "loops_annotated" / caller / safe, fmt=lf, overwrite=self.overwrite)
        save_workbook({"summary": summary, "scores_by_set": by_set}, self.out / "loop_analysis", self.overwrite)


__all__ = ["LoopEvidenceAnalysis", "ANNOT_COLS"]
