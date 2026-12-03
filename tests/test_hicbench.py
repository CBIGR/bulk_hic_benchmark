"""Tests on small synthetic data (run: pytest tests/  or  python tests/test_hicbench.py)."""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from hicbench.io import adapters as A
from hicbench.io.contact_maps import MapSet, assemble_chromosome, window_starts
from hicbench.io.loops import read_loop_file
from hicbench.loops.intervals import interval_join, loop_pairs
from hicbench.loops.regulatory import add_regulatory_evidence
from hicbench.loops.scoring import add_scores, rpc_scores
from hicbench.performance import metrics as M
from hicbench.performance.evaluator import PerformanceEvaluator
from hicbench.scc.hicrep import scc_dense, scc_sparse

RNG = np.random.default_rng(0)


def hic(n, scale=1.0):
    i, j = np.indices((n, n))
    m = np.log1p(RNG.poisson(scale * 200 / (1 + abs(i - j)) ** 1.1))
    return np.triu(m) + np.triu(m, 1).T


# ------------------------------------------------------------------------------------------ maps
def test_window_starts_last_window_aligned():
    s = window_starts(4_500_000, 10_000, 2_000_000)
    assert s == [0, 2_000_000, 2_500_000]          # last window ends at the last full bin


def test_assemble_last_window_wins():
    w = {0: np.ones((4, 4)), 20: np.full((4, 4), 2.0)}
    m = assemble_chromosome(w, 10, 6, agg="last", upper_only=False).toarray()
    assert m[2, 2] == 2 and m[0, 0] == 1 and m[5, 5] == 2


def test_npy_adapter_and_mapset(tmp_path=None):
    tmp = Path(tmp_path or tempfile.mkdtemp())
    (tmp / "npy").mkdir()
    for s in (0, 2_000_000):
        np.save(tmp / "npy" / f"chr21_{s}.npy", hic(200))
    A.from_npy_dir(str(tmp / "npy"), str(tmp / "maps"), resolution=10_000, chroms="chr21")
    ms = MapSet(tmp / "maps")
    assert ms.chroms == ["chr21"] and ms.starts("chr21") == [0, 2_000_000] and ms.resolution == 10_000
    assert json.loads((tmp / "maps" / "metadata.json").read_text())["transform"] == "log1p"


def test_strip_to_pixels_coordinates():
    b, res = 3, 10
    mat = np.arange(2 * 2 * b, dtype=float).reshape(2, 2 * b)       # 2 rows (centre bins 5 and 6 for first=20)
    px = A.strip_to_pixels(mat, res, window_bp=30, first=20)
    row0 = px[(px["i"] == 2) & (px["j"] == 5)]                     # first column of row 0: (c - b, c)
    assert len(row0) == 1 and row0["v"].iloc[0] == 0.0


# ------------------------------------------------------------------------------------------ metrics
def test_metrics_basic_properties():
    p = hic(120)
    assert M.mse(p, p) == 0
    assert abs(M.insulation_pearson(p, p) - 1) < 1e-12
    q = hic(120)
    assert np.allclose(M.observed_vs_expected([p, q], [p, q]), [1.0, 1.0])     # identical maps -> r = 1
    assert np.nanmin(M.distance_stratified(p, p)) > 0.999


def test_scc_identical_maps_is_one_and_tiling_invariant():
    a = hic(300)
    assert abs(scc_dense(a, a, 10_000, h=2, ubr=1_000_000)["scc"] - 1) < 1e-12
    b = hic(300)
    r1 = scc_sparse(sp.csr_matrix(a), sp.csr_matrix(b), 10_000, h=3, ubr=1_500_000, tile=37)["scc"]
    r2 = scc_sparse(sp.csr_matrix(a), sp.csr_matrix(b), 10_000, h=3, ubr=1_500_000, tile=300)["scc"]
    assert abs(r1 - r2) < 1e-12


def test_performance_evaluator(tmp_path=None):
    tmp = Path(tmp_path or tempfile.mkdtemp())
    pred = {s: hic(100) for s in (0, 1_000_000, 2_000_000)}
    gt = {s: 0.5 * v + 0.5 * hic(100) for s, v in pred.items()}
    MapSet.write(tmp / "pred", "chr22", pred, {"resolution": 10_000, "transform": "log1p"})
    MapSet.write(tmp / "gt", "chr22", gt, {"resolution": 10_000, "transform": "log1p"})
    t = PerformanceEvaluator(str(tmp / "pred"), str(tmp / "gt"), "M", "D", chroms="chr22").run()
    assert len(t["windows"]) == 3
    assert {"mse_mean", "isl_pearson_mean", "oe_mean", "dsc_mean", "scc_mean"} <= set(t["chromosomes"].columns)


# ------------------------------------------------------------------------------------------ loops
def _loops(rows):
    return pd.DataFrame(rows, columns=["chr1", "x1", "x2", "chr2", "y1", "y2"])


def test_loop_matching_slack_and_orientation():
    a = _loops([["chr1", 100_000, 110_000, "chr1", 500_000, 510_000]])
    b = _loops([["chr1", 110_500, 120_000, "chr1", 510_900, 520_000]])     # 500 / 900 bp away
    assert len(loop_pairs(a, b, mode="slack", slack=1000)) == 1
    assert len(loop_pairs(a, b, mode="slack", slack=400)) == 0
    swapped = _loops([["chr1", 500_000, 510_000, "chr1", 100_000, 110_000]])
    assert len(loop_pairs(a, swapped, mode="slack", slack=0)) == 1


def test_recovery_padding_is_closed_interval():
    a = _loops([["chr1", 0, 10_000, "chr1", 50_000, 60_000]])
    b = _loops([["chr1", 10_098, 20_000, "chr1", 60_098, 70_000]])        # gap of 98 bp: matched with offset 50
    assert len(loop_pairs(a, b, mode="recovery", offset=50)) == 1
    c = _loops([["chr1", 10_099, 20_000, "chr1", 60_099, 70_000]])
    assert len(loop_pairs(a, c, mode="recovery", offset=50)) == 0


def test_interval_join_half_open():
    a = pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10], "id": [0]})
    b = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [10, 9], "end": [20, 20], "id": [0, 1]})
    assert interval_join(a, b)["id_b"].tolist() == [1]


def test_regulatory_pairwise_vs_one_anchor():
    d = pd.DataFrame({"anchor1_genes": ["['G1']"], "anchor2_genes": ["['G2']"], "TF_anchor1": ["TFA"],
                      "TF_anchor2": ["TFA,TFB"]})
    coll, knock = {"TFA": {"G2"}}, {"TFB": {"G1"}}
    p = add_regulatory_evidence(d, coll, knock, "pairwise").iloc[0]
    assert (p.is_matched_collecttri, p.is_matched_knockoff, p.is_matched_tf_chipatlas) == (1, 1, 1)
    d2 = d.assign(TF_anchor1="TFC")
    p2 = add_regulatory_evidence(d2, coll, knock, "pairwise").iloc[0]
    assert (p2.is_matched_collecttri, p2.is_matched_tf_chipatlas) == (0, 0)


def test_scores_ground_truth_is_one():
    summ = pd.DataFrame({"set": ["GT", "M"], "A: recovery rate": [0.2, 0.1], "A: precision": [1.0, 0.5],
                         "_frac_interaction_2": [0.4, 0.2], "_reg_weighted_per_loop": [0.1, 0.1],
                         "D: loops with evidence (scored subset)": [10, 5], "D: precision": [1.0, 0.2]})
    s = rpc_scores(summ, "GT", ["A"], ["D"], True)
    assert np.isclose(s.loc[0, "Loop validity score"], 1.0)
    assert np.isclose(s.loc[1, "Interaction score"], (0.5 * 0.5 * 0.5) ** (1 / 3))


def test_add_scores_counts():
    d = pd.DataFrame({"m1": [1, 1, 0], "m2": [1, 0, 0], "is_matched_collecttri": [1, 0, 0],
                      "is_matched_knockoff": [0, 1, 0], "is_matched_tf_chipatlas": [1, 1, 0]})
    s = add_scores(d, ["m1", "m2"])
    assert s["interaction_evidence_2"].tolist() == [1, 0, 0]
    assert s["regulatory_weighted"].tolist() == [4, 3, 0]


def test_read_loop_formats(tmp_path=None):
    tmp = Path(tmp_path or tempfile.mkdtemp())
    (tmp / "sip.txt").write_text("chromosome1\tx1\tx2\tchromosome2\ty1\ty2\tcolor\tFDR\n"
                                 "1\t100\t200\t1\t900\t1000\t0,0,0\t0.01\n")
    (tmp / "mustache.tsv").write_text("BIN1_CHR\tBIN1_START\tBIN1_END\tBIN2_CHROMOSOME\tBIN2_START\tBIN2_END\tFDR\tDETECTION_SCALE\n"
                                      "chr2\t900\t1000\tchr2\t100\t200\t0.02\t1.5\n")
    s = read_loop_file(str(tmp / "sip.txt"))
    m = read_loop_file(str(tmp / "mustache.tsv"))
    assert s.iloc[0]["chr1"] == "chr1" and "q" in s
    assert m.iloc[0]["x1"] == 100                                           # anchors ordered left -> right


if __name__ == "__main__":
    import inspect
    import sys
    n = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and inspect.isfunction(fn):
            fn()
            n += 1
            print("ok", name)
    print(f"{n} tests passed")
    sys.exit(0)
