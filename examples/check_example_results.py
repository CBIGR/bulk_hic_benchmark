"""Check that the framework finds the known answer of the synthetic example (examples/run_example.sh).

GoodModel = map of the cell line + noise, BlurModel = blurred map with weak loops,
SeqModel = average map of the 3 cell lines, identical for every cell line.
"""
import sys
from pathlib import Path

import pandas as pd

O = Path(sys.argv[1] if len(sys.argv) > 1 else "results_example")
ok = True


def check(label, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {label}  {detail}")


# 1-2. map accuracy ------------------------------------------------------------------------------
perf = pd.concat(pd.read_csv(f) for f in (O / "performance").glob("*_summary.csv")).set_index(["model_name", "dataset"])
oe = perf["oe_mean"].groupby(level=0).mean()
check("GoodModel has the best O/E correlation", oe.idxmax() == "GoodModel", oe.round(3).to_dict())
mse = perf["mse_mean"].groupby(level=0).mean()
check("GoodModel has the lowest MSE", mse.idxmin() == "GoodModel", mse.round(3).to_dict())
check("0-500 kb run written", any((O / "performance_500kb").glob("*_summary.csv")))

# 3-4. conversion + SCC -------------------------------------------------------------------------
check(".cool files written", len(list((O / "hic").glob("*.cool"))) == 3 * 3 * 2 + 3)
scc = pd.concat(pd.read_csv(f).assign(run=f.stem) for f in (O / "scc").glob("*_scc.csv"))
scc["model"] = scc["run"].str.split("_").str[0]
m = scc.groupby("model")["scc"].mean()
check("GoodModel has the highest SCC", m.idxmax() == "GoodModel", m.round(3).to_dict())
check("SCC strata tables written", len(list((O / "scc").glob("*_strata.csv"))) == 9)

# 5. loops --------------------------------------------------------------------------------------
s = pd.read_csv(O / "loops_CellA" / "loop_scores_by_set.csv").set_index("set")
check("ground truth loop validity score = 1", abs(s.loc["Raw Hi-C", "Loop validity score"] - 1) < 1e-9)
models = s.drop(index="Raw Hi-C")["Loop validity score"]
check("GoodModel has the best loop validity score", models.idxmax() == "GoodModel", models.round(3).to_dict())
full = pd.read_csv(O / "loops_CellA" / "loops_annotated" / "SIP" / "GoodModel.csv")
need = {"anchor1_genes", "TF_anchor1", "CTCF", "H3K27ac", "is_matched_collecttri", "matches_ground_truth"}
check("per-loop evidence table has the evidence columns", need <= set(full.columns))
check("some loops have regulatory evidence", full["n_regulatory_db"].sum() > 0)

# 6. cell-type specificity ------------------------------------------------------------------------
sc = pd.read_csv(O / "cellspec" / "07_cell_specificity_scorecard.csv").set_index("set")
check("SeqModel nCSI = 0 (one map for every cell line)", abs(sc.loc["SeqModel", "nCSI (Hi-C GT)"]) < 1e-9)
check("GoodModel nCSI > 0.3", sc.loc["GoodModel", "nCSI (Hi-C GT)"] > 0.3, round(sc.loc["GoodModel", "nCSI (Hi-C GT)"], 3))
check("SeqModel invariance index > 1", sc.loc["SeqModel", "invariance index (model / GT)"] > 1,
      round(sc.loc["SeqModel", "invariance index (model / GT)"], 2))
qc = pd.read_csv(O / "cellspec" / "00_loop_set_qc.csv")
ident = qc[qc["identical_in_all_cells"]]["set"].unique().tolist()
check("SeqModel files flagged identical in all cell lines", ident == ["SeqModel"], ident)

# 7. comparison ---------------------------------------------------------------------------------
fr = pd.read_csv(O / "compare" / "friedman.csv")
check("Friedman tests for 3 cell lines x 5 metrics", len(fr) == 15)
rk = pd.read_csv(O / "compare" / "mean_ranks.csv")
check("GoodModel has the best overall mean rank", rk.iloc[0]["model"] == "GoodModel", rk.set_index("model")["overall_mean_rank"].round(2).to_dict())
for t in ["wilcoxon_pairs", "summary_by_model", "mixed_model", "kruskal_per_chromosome", "chromosome_drop"]:
    check(f"compare/{t}.csv written", (O / "compare" / f"{t}.csv").exists())

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")
sys.exit(0 if ok else 1)
