#!/usr/bin/env bash
# End-to-end example for one model and one cell line (paths are examples; adapt them).
#   1. prediction + ground truth -> standard map sets
#   2. map accuracy (MSE, insulation, O/E, distance-stratified r, window SCC [, FID])
#   3. prediction (and ground truth) -> .hic for the loop callers and for whole-chromosome SCC
#   4. whole-chromosome SCC (HiCRep, h = 20)
# Loop calling itself (SIP / HiCCUPS / Mustache / LASCA) runs on the .hic files, see README section 5;
# their output goes into `hicbench loops`, `hicbench cellspec`; the tables of step 2 + 4 into `hicbench compare`.
set -euo pipefail

MODEL=C.Origami
CELL=K562
RES=8192                     # C.Origami / HiCDiffusion: 8192 bp, 256 bins, 2,097,152-bp windows
PRED_NPY=predictions/corigami/${CELL}/npy           # one <chrom>_<start>.npy per window
GT_MCOOL=data/${CELL}.mcool                         # experimental Hi-C
SIZES=resources/hg38.chrom.sizes
JUICER=tools/juicer_tools_1.22.01.jar
OUT=results

# 1. standard map sets ---------------------------------------------------------------------------
hicbench adapt npy-dir "$PRED_NPY" "$OUT/maps/${MODEL}_${CELL}_pred" --res $RES --name "$MODEL"
# ground truth: exactly the prediction windows (--like), cut from the 10-kb .mcool as log(count + 1);
# because the prediction is on an 8192-bp grid, each 10-kb window is resized to 256 x 256 automatically
hicbench adapt contact "$GT_MCOOL" "$OUT/maps/${MODEL}_${CELL}_gt" --res 10000 \
         --like "$OUT/maps/${MODEL}_${CELL}_pred" --name "GT $CELL"
#   (other models: Epiphany -> `adapt pairs`, ChromaFold -> `adapt strip`, GRACHIP/HiCompass -> `adapt npy-dir`)

# 2. map accuracy -----------------------------------------------------------------------------------
hicbench performance --pred "$OUT/maps/${MODEL}_${CELL}_pred" --gt "$OUT/maps/${MODEL}_${CELL}_gt" \
         --model "$MODEL" --dataset "$CELL" --out "$OUT/performance" \
         --metrics mse,isl_pearson,oe,dsc,scc
# only contacts < 1 Mb:  add --max-distance 1000000

# 3. .hic files (count = expm1 of log values, norm = values as stored) ----------------------------------
hicbench convert --maps "$OUT/maps/${MODEL}_${CELL}_pred" --prefix "$OUT/hic/${MODEL}_${CELL}" \
         --chrom-sizes $SIZES --juicer-jar $JUICER --java-mem 32g
hicbench convert --maps "$OUT/maps/${MODEL}_${CELL}_gt" --prefix "$OUT/hic/${MODEL}_${CELL}_gt" \
         --chrom-sizes $SIZES --juicer-jar $JUICER --java-mem 32g --kinds count

# 4. whole-chromosome SCC (GT and prediction on the same footprint) ----------------------------------
hicbench scc --gt "$OUT/hic/${MODEL}_${CELL}_gt_count.hic" --pred "$OUT/hic/${MODEL}_${CELL}_count.hic" \
         --res $RES --h 20 --ubr 2000000 --out "$OUT/scc/${MODEL}_${CELL}_scc"
#   exact hicrep 1.11.0 numbers: add --engine r (needs R with hicrep, strawr, rhdf5)
