"""Whole-chromosome SCC between ground truth and prediction.

engine = "python"  hicbench.scc.hicrep (banded, memory-light), reads .hic (hic-straw) / .cool / .mcool /
                   a hicbench map set (windows put together; values back to counts)
engine = "r"       runs the bundled hicrep_scc.R (R + hicrep 1.11.0 + strawr / rhdf5): the exact script
                   used for the manuscript

Both write the same two tables:
    <out>.csv           one row per chromosome: chrom, scc, std, n_bins, nnz_gt, nnz_pred, n_strata,
                        n_strata_used, res, h, lbr, ubr, gt, pred
    <out>_strata.csv    one row per chromosome x distance: dist_bins, dist_bp, n_pairs, corr, wei, wei_frac
                        (the SCC of any distance range, e.g. 0-1 Mb, can be recomputed from these:
                         SCC = sum(wei * corr) / sum(wei) over the strata of that range)
"""
from __future__ import annotations

import os
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

from ..io.sources import log_source, open_source
from ..utils import LOG, out_path, parse_chroms
from .hicrep import scc_sparse

R_SCRIPT = Path(__file__).with_name("hicrep_scc.R")


class SCCRunner:
    def __init__(self, gt: str, pred: str, resolution: int, h: int = 20, lbr: int = 0, ubr: int = 2_000_000,
                 chroms=None, engine: str = "python", norm: str = "NONE", balance: bool = False,
                 mask_to_pred: bool = False, chrom_sizes: str | None = None, rscript: str = "Rscript",
                 r_lib: str | None = None, tile: int = 1000):
        self.gt, self.pred, self.res = gt, pred, int(resolution)
        self.h, self.lbr, self.ubr = int(h), int(lbr), int(ubr)
        self.chroms = parse_chroms(chroms)
        self.engine, self.norm, self.balance, self.mask = engine, norm, balance, mask_to_pred
        self.chrom_sizes, self.rscript, self.r_lib, self.tile = chrom_sizes, rscript, r_lib, tile

    # ------------------------------------------------------------------ python
    def _run_python(self) -> tuple[pd.DataFrame, pd.DataFrame]:
        g = open_source(self.gt, self.res, balance=self.balance, norm=self.norm, chrom_sizes=self.chrom_sizes)
        p = open_source(self.pred, self.res, balance=self.balance, norm=self.norm, chrom_sizes=self.chrom_sizes)
        log_source(g, "GT  ")
        log_source(p, "PRED")
        rows, strata = [], []
        for chrom in self.chroms:
            if chrom not in g.chroms or chrom not in p.chroms:
                LOG.info("%s: not in both maps, skipped", chrom)
                continue
            t0 = time.time()
            mg, mp = g.matrix(chrom), p.matrix(chrom)
            if mg.shape != mp.shape:
                raise ValueError(f"{chrom}: sizes differ (GT {mg.shape[0]}, pred {mp.shape[0]} bins); "
                                 "check genome / chrom sizes")
            if self.mask:                                     # compare only where the model predicted
                mg = mg.multiply(mp != 0).tocsr()
            r = scc_sparse(mg, mp, self.res, self.h, self.lbr, self.ubr, tile=self.tile)
            rows.append({"chrom": chrom, "scc": r["scc"], "std": r["std"], "n_bins": mg.shape[0],
                         "nnz_gt": mg.nnz, "nnz_pred": mp.nnz, "n_strata": r["n_strata"],
                         "n_strata_used": r["n_strata_used"], "res": self.res, "h": self.h, "lbr": self.lbr,
                         "ubr": self.ubr, "gt": os.path.basename(str(self.gt).rstrip("/")),
                         "pred": os.path.basename(str(self.pred).rstrip("/"))})
            st = r["strata"].assign(chrom=chrom, res=self.res, h=self.h)
            strata.append(st[["chrom", "dist_bins", "dist_bp", "n_pairs", "corr", "wei", "wei_frac", "res", "h"]])
            LOG.info("%-6s scc = %.4f  std = %.4f  (%d bins, %.1f s)", chrom, r["scc"], r["std"],
                     mg.shape[0], time.time() - t0)
        if not rows:
            raise RuntimeError("no chromosome processed")
        return pd.DataFrame(rows), pd.concat(strata, ignore_index=True)

    # ------------------------------------------------------------------ R
    def _run_r(self, out_csv: str) -> tuple[pd.DataFrame, pd.DataFrame]:
        if shutil.which(self.rscript) is None:
            raise FileNotFoundError(f"{self.rscript} not found (engine r needs R with hicrep)")
        cmd = [self.rscript, str(R_SCRIPT), "--gt", self.gt, "--pred", self.pred, "--res", str(self.res),
               "--h", str(self.h), "--lbr", str(self.lbr), "--ubr", str(self.ubr),
               "--chroms", ",".join(self.chroms), "--norm", self.norm, "--out", out_csv]
        if self.balance:
            cmd.append("--balance")
        if self.mask:
            cmd.append("--mask_to_pred")
        if self.r_lib:
            cmd += ["--lib", self.r_lib]
        LOG.info("running: %s", " ".join(cmd))
        subprocess.run(cmd, check=True)
        strata_csv = out_csv[:-4] + "_strata.csv"
        return pd.read_csv(out_csv), pd.read_csv(strata_csv)

    # ------------------------------------------------------------------ main
    def run(self, out: str, overwrite: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
        out_csv = out_path(out if out.endswith(".csv") else out + ".csv", overwrite)
        if self.engine == "r":
            res, strata = self._run_r(out_csv)
        elif self.engine == "python":
            res, strata = self._run_python()
            res.to_csv(out_csv, index=False)
            strata.to_csv(out_csv[:-4] + "_strata.csv", index=False)
        else:
            raise ValueError("engine must be 'python' or 'r'")
        LOG.info("mean SCC over %d chromosomes: %.4f", len(res), np.nanmean(res["scc"]))
        LOG.info("saved %s and %s", out_csv, out_csv[:-4] + "_strata.csv")
        return res, strata


def scc_from_strata(strata: pd.DataFrame, min_bp: int = 0, max_bp: int | None = None) -> pd.DataFrame:
    """SCC per chromosome restricted to a distance range, from a saved *_strata.csv table."""
    s = strata[(strata["dist_bp"] >= min_bp) & ((strata["dist_bp"] <= max_bp) if max_bp is not None else True)]
    s = s.dropna(subset=["corr", "wei"])
    return (s.assign(cw=s["corr"] * s["wei"]).groupby("chrom")
            .apply(lambda g: pd.Series({"scc": g["cw"].sum() / g["wei"].sum(), "n_strata_used": len(g)}),
                   include_groups=False)
            .reset_index())
