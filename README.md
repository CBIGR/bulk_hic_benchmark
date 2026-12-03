# hicbench — benchmarking deep-learning Hi-C contact-map prediction

`hicbench` is the evaluation framework of the manuscript *"Evaluation of deep learning tools for chromatin
contact prediction"* (Nguyen & Vermeirssen). It compares predicted contact maps with
experimental Hi-C at three levels:

| level | question | command |
|---|---|---|
| **map** | how close is the predicted map to the experimental map? | `hicbench performance`, `hicbench scc` |
| **loop** | are the loops called on the predicted map real chromatin interactions? | `hicbench loops` |
| **cell type** | does the model predict cell-type-specific loops, or one average map? | `hicbench cellspec` |
| **comparison** | which model is better, and is the difference significant? | `hicbench compare` |

Two utilities connect the steps: `hicbench adapt` (model output → one standard format) and
`hicbench convert` (predicted map → `.hic` / `.cool` for loop callers and SCC).

```
 model output ──adapt──► map set (npz) ──performance──► per-window / per-chromosome metrics ──┐
 experimental Hi-C ─adapt─┘      │                                                             ├─compare─► tests, ranks
                                 └──convert──► .hic / .cool ──scc──► SCC per chromosome ────────┘
                                                   │
                                                   └── loop callers (SIP, HiCCUPS, Mustache, LASCA)
                                                          │
                              loop files ──loops──► evidence summary, R/P/C scores, annotated loops
                              loop files of several cell lines ──cellspec──► nCSI, invariance, scorecard
```

All definitions are identical to the analyses of the manuscript. The framework reproduces the published
tables exactly (see [Validation](#validation)).

---

## 1. Installation

```bash
git clone https://github.com/CBIGR/bulk_hic_benchmark.git
cd bulk_hic_benchmark
conda env create -f environment.yml          # or: pip install -e ".[excel,hic]"
conda activate hicbench
hicbench --help
```

Optional extras: `pip install -e ".[fid]"` (FID: torch, torchmetrics), `".[hic]"` (read `.hic` with
hic-straw), `".[excel]"` (xlsx output), `".[collectri]"` (download CollecTRI with decoupler).
`hicbench convert` needs Java and a juicer tools jar. `hicbench scc --engine r` needs R with
`hicrep`, `strawr` and `rhdf5`.

Tests: `pytest tests/` (unit tests + the example pipeline below).

### Quick test with the example data

`example_data/` is a small synthetic data set (3.5 MB) for trying every module:

* 5 chromosomes (chr18–chr22, 14 Mb) at 10 kb;
* 3 cell lines with cell-specific TADs, 20 shared loops and 6 cell-specific loops each;
* loop calls in the formats of SIP, HiCCUPS, Mustache and LASCA, plus gene, enhancer, ChIP-Atlas,
  CollecTRI, KnockTF and ChIA-PET / HiChIP files.

Three models with a known answer are included, each in a different input format:

| model | what it predicts | format |
|---|---|---|
| `GoodModel` | the map of the cell line + noise | one `.npy` per window |
| `BlurModel` | a blurred map with weak loops | Epiphany-like long table |
| `SeqModel` | the *average* map of the 3 cell lines, identical files for every cell line (like a sequence-only model) | one `.npy` per window |

```bash
bash examples/run_example.sh                                  # ~2 min, results in results_example/
JUICER=/path/to/juicer_tools.jar bash examples/run_example.sh # also builds .hic files
```

The script runs adapt → performance → convert → scc → loops → cellspec → compare and then
`examples/check_example_results.py`. The checks confirm that:

* GoodModel has the best O/E, MSE, SCC, loop validity score and mean rank;
* the ground truth scores 1;
* SeqModel has nCSI = 0, an invariance index > 1, and its files are flagged as identical in all cell lines.

`example_data/make_example_data.py` regenerates the data (deterministic).

---

## 2. Input formats

### 2.1 Contact maps: the *map set*

Every map-level command works on a **map set**: a folder with one `npz` file per chromosome.

```
maps/C.Origami_K562_pred/
├── chr1.npz          key = window start (bp, as text), value = square matrix of that window
├── chr2.npz
└── metadata.json     {"resolution": 8192, "transform": "log1p", "name": "..."}
```

`transform: log1p` means the values are `log(count + 1)`, the convention of all benchmarked models.
Prediction and ground truth must have the same windows (same keys and matrix size).

`hicbench adapt` writes a map set from the output of each model or from experimental Hi-C:

| kind | input | used for |
|---|---|---|
| `npy-dir` | folder with one `.npy` per window (`{prefix}{chrom}_{start}.npy`) | C.Origami, HiCDiffusion, GRACHIP, HiCompass |
| `npz-keys` | one npz per chromosome, window start as key (e.g. `gt_chr1.npz`) | ground-truth files of the original scripts |
| `pairs` | long table per chromosome `start1 start2 value` (pattern with `{chrom}`) | Epiphany |
| `strip` | ChromaFold strip output (`prediction_<cell>_<chrom>.npz`, rows × 2b) | ChromaFold |
| `contact` | `.cool` / `.mcool` / `.hic` | ground truth from experimental Hi-C |

```bash
hicbench adapt npy-dir pred/corigami/K562/npy  maps/corigami_K562_pred --res 8192
hicbench adapt contact data/K562.mcool         maps/corigami_K562_gt   --res 10000 --like maps/corigami_K562_pred
hicbench adapt pairs "epiphany/K562/{chrom}_assembled_chromosome_for_HiC.tsv.gz" maps/epiphany_K562_pred \
         --res 10000 --window-bp 1000000
hicbench adapt strip "chromafold/K562/prediction_K562_{chrom}.npz" maps/chromafold_K562_pred \
         --res 10000 --window-bp 2000000 --strip-first 2000000 --transform log1p
```

With `--like`, the ground truth gets exactly the windows of the prediction. When the prediction is on
another grid (C.Origami / HiCDiffusion: 8,192 bp, 256 bins), the same genomic span is cut from the 10-kb
Hi-C and resized to 256 × 256, as in the original evaluation. Without `--like`, windows are generated with
`--window-bp`, `--first` and `--step`. The last window is shifted so that it ends at the last full bin.

### 2.2 Loop files

`hicbench loops` and `hicbench cellspec` read the native output of the loop callers. The format is
detected from the header or given with `format:`.

| format | file |
|---|---|
| `sip` | SIP `Loops.txt` |
| `hiccups` | HiCCUPS `merged_loops.bedpe` |
| `mustache` | Mustache `.tsv` |
| `lasca` | LASCA `.bedpe` (a folder or glob with one file per chromosome is fine) |
| `bedpe` | any file whose first six columns are `chr1 start1 end1 chr2 start2 end2` |
| `annotated` | a loop table with anchor annotation columns (written by `hicbench loops`) |

Loops are made intra-chromosomal, autosomal and left-to-right (anchor 1 < anchor 2). A q-value / FDR column
is kept as `q` when present.

### 2.3 Resources for loop evidence (cell-line matched, hg38)

| resource | used for | source (manuscript) |
|---|---|---|
| GENCODE GTF | genes and promoters (TSS ± 2 kb) at loop anchors | GENCODE v48 basic |
| enhancer BED | enhancers at loop anchors | cell-line enhancer annotation |
| ChIP-Atlas peaks | TF binding at loop anchors | ChIP-Atlas 3.0, `Oth.<cell group>.10.AllAg.<cell>.bed` |
| CollecTRI | TF → target gene pairs | decoupler `get_collectri(organism="human")` |
| KnockTF | TF knock-down targets (`gene, TF, label`; label 1 = significant) | KnockTF 2.0 + limma |
| ChIA-PET / HiChIP / PLAC-seq loops | genomic loci interaction evidence | ENCODE, 4DN, GEO (H3K4me3, H3K4me1, H3K27ac, RAD21, Pol II, CTCF) |

---

## 3. Map accuracy: `hicbench performance`

```bash
hicbench performance --pred maps/corigami_K562_pred --gt maps/corigami_K562_gt \
    --model C.Origami --dataset K562 --out results/performance \
    --metrics mse,isl_pearson,oe,dsc,scc        # add fid for the Fréchet Inception Distance
```

| metric | definition (per window) |
|---|---|
| `mse` | mean squared error over all pixels |
| `isl_pearson` | Pearson *r* between the insulation-score tracks; score of bin *l* = (max(mean upstream square, mean downstream square) + pc) / (mean cross square + pc), squares of 50 bins, pc = 30 × mean of the window |
| `oe` | observed/expected correlation: Pearson *r* after subtracting the mean map of all windows of the chromosome (the "expected") from prediction and ground truth |
| `dsc` | distance-stratified correlation: Pearson *r* on every diagonal, averaged over diagonals (the per-distance curve with `--distance-curve`) |
| `scc` | HiCRep SCC of the window (no smoothing; `--scc-h`) |
| `fid` | Fréchet Inception Distance per chromosome (Inception features of dimension 64, windows min–max scaled per column) |

Options: `--max-distance 1000000` limits MSE, O/E, distance-stratified *r* and SCC to contacts closer than
1 Mb. `--insulation-radius-bins` and `--insulation-pseudocount` change the insulation score, and
`--resize-gt` resizes ground-truth windows to the prediction size.

Outputs (in `--out`; `--format csv|tsv|xlsx`; existing files are never overwritten unless `--overwrite`):

| file | content |
|---|---|
| `<model>_<dataset>_windows.csv` | one row per window, one column per metric |
| `<model>_<dataset>_chromosomes.csv` | per chromosome: `<metric>_mean`, `_se`, `_upper`, `_lower` (95 % CI), `n_windows`, `fid`; input of `compare` |
| `<model>_<dataset>_summary.csv` | mean over chromosomes |
| `<model>_<dataset>_distance.csv` | mean *r* per distance (with `--distance-curve`) |

---

## 4. Contact map → `.hic` / `.cool`: `hicbench convert`

```bash
hicbench convert --maps maps/corigami_K562_pred --prefix results/hic/corigami_K562 \
    --chrom-sizes hg38.chrom.sizes --juicer-jar juicer_tools_1.22.01.jar --java-mem 32g [--cool]
```

The windows of each chromosome are joined (where windows overlap, the later window wins; `--agg mean`
averages instead). Two BEDPE files in juicer's *short with score* format are written:

* `<prefix>_count.bedpe`: counts, `expm1` of the stored `log(count + 1)`.
* `<prefix>_norm.bedpe`: the values as stored.

Each BEDPE is then turned into a `.hic` file with `java -jar juicer_tools.jar pre -d -r <res> -k KR`.
`--no-hic` writes only the BEDPE files, and `--cool` also writes `.cool` files. Negative values are
shifted to 0.

Only one triangle is written. The original scripts wrote both triangles, which doubles every off-diagonal
contact; use `--both-triangles` to reproduce those files exactly. Chromosome names follow the chrom.sizes
file (`--chr-names`).

---

## 5. Whole-chromosome SCC: `hicbench scc`

```bash
hicbench scc --gt results/hic/corigami_K562_gt_count.hic --pred results/hic/corigami_K562_count.hic \
    --res 8192 --h 20 --ubr 2000000 --out results/scc/C.Origami_K562_scc
```

HiCRep stratum-adjusted correlation coefficient (Yang et al., Genome Res 2017), per chromosome:

* For each distance *d* ≤ `ubr`, *r_d* = Pearson *r* of the smoothed diagonal *d* of both maps. Cells that
  are 0 in both maps are removed.
* The weight is *w_d* = *n_d* · var(rank → normal score).
* SCC = Σ *w_d r_d* / Σ *w_d*.
* Smoothing is the 2-D mean filter of size (2h+1)² (h = 20 in the manuscript, raw counts).

Inputs can be `.hic` (hic-straw), `.cool` / `.mcool`, or a map set.

* **`--engine python`** (default): a banded implementation of `hicrep::get.scc`. Only the band near the
  diagonal is made dense, so a whole chromosome at 10 kb needs a few hundred MB.
* **`--engine r`**: runs the bundled `hicrep_scc.R` (hicrep 1.11.0), the script used for the manuscript.

Outputs:

* `<out>.csv`: SCC and its standard deviation per chromosome.
* `<out>_strata.csv`: *r_d* and *w_d* for every distance. The SCC of any distance range, e.g. 0–1 Mb, is
  Σ *w_d r_d* / Σ *w_d* over that range (`hicbench.scc.runner.scc_from_strata`).

Compare ground truth and prediction **on the same footprint**. When the prediction covers only windows, build
the ground-truth `.hic` from the same windows (`convert` of the ground-truth map set) or use `--mask-to-pred`.
Otherwise the regions between windows (0 in the prediction, contacts in the ground truth) lower the SCC.

---

## 6. Loop evidence: `hicbench loops`

```bash
hicbench loops --config configs/loops_example.yaml [--format both]
```

The config lists, per loop caller, the loop file of the ground truth (loops called on the experimental map)
and of every model, plus the resources of section 2.3. See `configs/loops_example.yaml`.

**Anchor annotation.** Every anchor gets:

* the genes whose body overlaps it;
* a promoter flag (overlaps a transcript TSS ± 2 kb);
* an enhancer flag (overlaps an enhancer);
* the ChIP-Atlas TFs with a peak in it.

A loop is enhancer–promoter (E-P) when it has an enhancer at one anchor and a promoter at the other, or both
at the same anchor.

**Genomic loci interaction evidence.** A loop is supported by an assay (e.g. CTCF ChIA-PET) when *both*
anchors overlap the two anchors of one reference loop. Anchors are padded by 50 bp, as in the FitHiChIP /
loop-caller benchmark recovery analysis.

* Recovery rate = reference loops recovered / reference loops.
* Recovery efficiency = recovery rate / number of loops × 10⁶.

**Regulatory interaction evidence** (`evidence_mode: pairwise`, the default; *a*, *b* = the two anchors):

| database | the loop is supported when |
|---|---|
| CollecTRI | a TF bound at anchor *a* (ChIP-Atlas) regulates a gene on anchor *b* |
| KnockTF | knock-down of a TF bound at anchor *a* changes a gene on anchor *b* |
| ChIP-Atlas | the same TF is bound at both anchors |

`evidence_mode: one_anchor` gives the definitions of the first submission (evidence at either anchor). The
supporting TF → gene pairs are written to the per-loop table.

**Scores.** These are computed per loop caller, relative to the ground-truth loops of the same caller:

| part | genomic loci interaction | regulatory interaction |
|---|---|---|
| **R** (recovery) | recovery rate / recovery rate of the ground truth, mean over assays | E-P loops with the evidence / the same for the ground truth, mean over databases |
| **P** (precision) | loops with the evidence that match a ground-truth loop (both anchors ≤ 1 kb) / loops with the evidence, mean over assays | the same within the E-P subset, mean over databases |
| **C** (content) | fraction of loops with ≥ 2 assays / the same for the ground truth | mean (3·CollecTRI + 2·KnockTF + 1·ChIP-Atlas) / 6 / the same for the ground truth |

* Each score is the geometric mean of R, P and C, each clipped to [0.01, 1], so the ground truth scores 1.
* **Loop validity score** = mean of the two scores.
* All weights, thresholds and the E-P restriction are options in the config.

Outputs (`output_dir`):

| file | content |
|---|---|
| `loop_summary.csv/.xlsx` | one row per caller × loop set, covering: total loops, E-P loops, loops matching the ground truth; per assay: loops with evidence, recovery rate, recovery efficiency, precision, recall, F1; distribution of loops by number of assays (0…6); per database: loops with evidence, precision, recall, F1; loops with ≥ 1 / ≥ 2 / all databases; loops with interaction **and** regulatory evidence; R, P, C, interaction score, regulatory score, loop validity score |
| `loop_scores_by_set.csv/.xlsx` | R, P, C and scores averaged over loop callers (one row per model) |
| `loops_annotated/<caller>/<set>.csv` | every loop with its anchor genes, promoter / enhancer flags, TFs, one 0/1 column per assay and database, supporting TF → gene pairs, number of assays, weighted regulatory score, `matches_ground_truth` |

`match_grid: 10000` rounds anchors to 10 kb before predicted loops are matched with ground-truth loops.
Use it when models predict on another grid than the ground truth (C.Origami / HiCDiffusion: 8,192 bp); the
manuscript precision values were computed this way.

---

## 7. Cell-type specificity: `hicbench cellspec`

```bash
hicbench cellspec --config configs/cellspec_example.yaml
```

The input is the loops of the same models (and of the experimental Hi-C) in two or more cell lines, from one
or more loop callers, plus optional ChIA-PET / HiChIP loops per cell line. Loops are compared as
(chromosome, anchor-1 bin, anchor-2 bin) at 10 kb, and match when both bins are within one bin.

| table | content |
|---|---|
| `00_loop_set_qc` | loops per set and cell line; sets whose file is byte-identical in all cell lines (one prediction for every cell line) |
| `01_cross_cell_similarity` | similarity of the loop sets of two cell lines (mean of both overlap fractions); **invariance index** = model similarity / ground-truth similarity (> 1: the model changes less between cell lines than the real Hi-C) |
| `02_ground_truth_loop_categories` | ground-truth loops specific to one cell line, partially shared, or shared by all |
| `03_cell_specificity_index` | **nCSI** = (R_own − R_other) / (R_own + R_other) on the *same* cell-specific ground-truth loops (see below) |
| `04_cross_cell_baseline_F1` | loop F1 of the model vs F1 of copying another cell line's real loops |
| `05_reference_cell_specificity` | nCSI on loops that a ChIA-PET / HiChIP assay finds only in one cell line (strongest 10,000 per cell) |
| `07_cell_specificity_scorecard` | one row per model: similarity, invariance index, nCSI (Hi-C, ChIA-PET/HiChIP), number of significant nCSI tests, recall of shared and own-specific loops, F1 / cross-cell baseline |

In the nCSI, R_own is the recall by the prediction for that cell line and R_other the mean recall by the
predictions for the other cell lines. A model that predicts the same map for every cell line gets nCSI = 0.
Each nCSI comes with:

* a one-sided exact paired (binomial) test on the discordant loops, BH-corrected;
* a 95 % CI from a chromosome-block bootstrap.

---

## 8. Model comparison: `hicbench compare`

```bash
hicbench compare --config configs/compare_example.yaml
```

The config lists one entry per model × dataset, with the `chromosomes.csv` of `performance`, the SCC table
of `scc`, optionally the `windows.csv` and the training chromosomes. The older `*_results.csv` tables and
the `hicrep_scc.R` output are read as well. `norm_inv_mse` (min–max scaled 1/MSE per model) is derived from
the MSE, and negative correlations are set to 0 (`negative: clip | abs | none`).

| test | detail | output |
|---|---|---|
| descriptive | mean, SD, SE, 95 % CI, median, rank per dataset × metric | `summary_by_model` |
| Friedman | all models, chromosomes as blocks, per dataset × metric | `friedman` |
| pairwise Wilcoxon signed-rank | paired by chromosome, two-sided, Holm over the model pairs; significant only if Friedman is significant | `wilcoxon_pairs` |
| mean rank | rank per chromosome, mean over chromosomes, datasets, metrics | `mean_ranks` |
| linear mixed model (optional) | value ~ C(model) + (1 \| chromosome), likelihood-ratio test | `mixed_model` |
| per chromosome (needs windows) | Kruskal–Wallis over the windows of all models (BH over chromosomes) + Mann–Whitney U (BH) | `kruskal_per_chromosome`, `mannwhitney_pairs` |
| chromosome drop (needs windows) | each chromosome vs the rest of the genome of the same model, dataset and training status; 10-Mb block means; one-sided Mann–Whitney U; BH; Cliff's δ | `chromosome_drop` |

All tables are also written to `comparison.xlsx` when openpyxl is installed.

---

## 9. Settings of the manuscript

| model | resolution | window | bins | ground truth | SCC `ubr` |
|---|---|---|---|---|---|
| C.Origami | 8,192 bp | 2,097,152 bp | 256 | 10-kb Hi-C resized to 256 × 256 | 2 Mb |
| HiCDiffusion | 8,192 bp | 2,097,152 bp | 256 | as C.Origami | 2 Mb |
| ChromaFold | 10 kb | 2 Mb | 200 | 10 kb | 2 Mb |
| GRACHIP | 10 kb | 2 Mb | 200 | 10 kb | 2 Mb |
| HiCompass | 10 kb | 2 Mb | 200 | 10 kb | 2 Mb |
| Epiphany | 10 kb | 1 Mb | 100 | 10 kb | 1 Mb |

Ground truth: raw counts, `log(count + 1)`. SCC: h = 20, raw counts. Loop callers, run on the `_count.hic`
files:

```bash
# SIP 1.6.5
java -jar SIP.jar hic <map>.hic hg38.chrom.sizes <out_dir> juicer_tools_1.13.02.jar -res <res> -t 2300 -fdr 0.1
# HiCCUPS (juicer tools 1.22.01)
java -jar juicer_tools_1.22.01.jar hiccups -k KR -r <res> -f 0.1 -t 1.5 -p 2 -i 5 -d 20000 <map>.hic <out_dir>
# Mustache 1.3.3
python -m mustache -f <map>.hic -r <res> -pt 0.1 -o <out>.tsv -cz hg38.chrom.sizes
# LASCA: LASCA_pipeline.LASCA_processing on the raw and KR matrices of each chromosome
#        (FDR=0.1, q=0.9, min_cluster=3, filter_bins=2, q_value_trhd=0.05, Intensity=True, bin_coverage=0.25)
```

Loop evidence: `evidence_mode: pairwise`, `match_slack: 1000`, `match_grid: 10000`, `recovery_offset: 50`,
`regulatory_subset: enhancer_promoter`, `min_marks: 2`, weights 3 / 2 / 1.

---

## Validation

On the manuscript data, the framework gives the same numbers as the analysis notebooks:

| module | compared with | difference |
|---|---|---|
| `performance` metrics | original `metric.py` / `insulation_score.py` | 0 (MSE, insulation *r*, O/E *r*, distance-stratified *r*) |
| `scc` | per-distance correlations of the hicrep algorithm; tiled vs dense computation | 0 / < 1e-13 |
| `loops` | R, P, C and the three scores of 6 models + ground truth × 4 loop callers (K562) | ≤ 4e-16 |
| `cellspec` | scorecard, nCSI, bootstrap CIs and p-values (82 tests) | 0 |
| `compare` | 20 Friedman tests, 300 Wilcoxon pairs, 440 Kruskal–Wallis tests, 2,640 chromosome-drop tests | 0 |

---

## Repository layout

```
hicbench/
  io/            contact_maps.py (map set), sources.py (.hic/.cool readers), adapters.py, loops.py (loop files)
  performance/   metrics.py, evaluator.py
  convert/       to_hic.py
  scc/           hicrep.py (banded SCC), runner.py, hicrep_scc.R
  loops/         intervals.py, annotation.py, regulatory.py, interaction.py, scoring.py, analysis.py
  cellspec/      analysis.py
  compare/       comparison.py
  cli.py         `hicbench` command
configs/         example configurations for your own data (loops, cellspec, compare)
example_data/    small synthetic data set + its configs (example_data/configs/) + generator script
examples/        run_example.sh (all modules on example_data), check_example_results.py,
                 run_one_model.sh (template for one model on real data)
tests/           unit tests and the example pipeline test
```

## Source code of the benchmarked models and loop callers

- C.Origami: [https://github.com/tanjimin/C.Origami](https://github.com/tanjimin/C.Origami)
- Epiphany: [https://github.com/arnavmdas/epiphany](https://github.com/arnavmdas/epiphany)
- HiCDiffusion: [https://github.com/SFGLab/HiCDiffusion](https://github.com/SFGLab/HiCDiffusion)
- ChromaFold: [https://github.com/viannegao/ChromaFold](https://github.com/viannegao/ChromaFold)
- GRACHIP: [https://github.com/Ruoyun-W/GRACHIP](https://github.com/Ruoyun-W/GRACHIP)
- HiCompass: [https://pypi.org/project/hicompass/](https://pypi.org/project/hicompass/)
- SIP: [https://github.com/PouletAxel/SIP/wiki/SIP-Quick-Start](https://github.com/PouletAxel/SIP/wiki/SIP-Quick-Start)
- HiCCUPS: [https://github.com/aidenlab/juicer/wiki/HiCCUPS](https://github.com/aidenlab/juicer/wiki/HiCCUPS)
- LASCA: [https://github.com/ArtemLuzhin/LASCA_pipeline](https://github.com/ArtemLuzhin/LASCA_pipeline)
- Mustache: [https://github.com/ay-lab/mustache](https://github.com/ay-lab/mustache)

## Citation

If you use this framework, please cite: Nguyen HTT, Vermeirssen V. *Evaluation of deep learning tools for
chromatin contact prediction* (full reference will be added on publication).

## License

MIT, see `LICENSE`.
