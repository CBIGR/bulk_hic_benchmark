#!/usr/bin/env bash
# Run every hicbench module on the synthetic example data (example_data/), from the repository root:
#     bash examples/run_example.sh                 # ~2 minutes; results in results_example/
#     JUICER=/path/juicer_tools.jar bash examples/run_example.sh     # also writes .hic files
# At the end, examples/check_example_results.py checks that the known answer is found.
set -euo pipefail
cd "$(dirname "$0")/.."

if command -v hicbench >/dev/null 2>&1; then H="hicbench"; else H="python -m hicbench"; fi
D=example_data
O=results_example
SIZES=$D/genome.chrom.sizes
CHROMS=chr18,chr19,chr20,chr21,chr22
CELLS="CellA CellB CellC"
rm -rf "$O"

echo "== 1. adapt: model outputs and experimental Hi-C -> map sets"
for cell in $CELLS; do
  $H adapt npy-dir "$D/predictions/GoodModel/$cell" "$O/maps/GoodModel_${cell}_pred" --res 10000 --chroms $CHROMS --name GoodModel
  $H adapt npy-dir "$D/predictions/SeqModel/$cell"  "$O/maps/SeqModel_${cell}_pred"  --res 10000 --chroms $CHROMS --name SeqModel
  $H adapt pairs "$D/predictions/BlurModel/$cell/{chrom}.tsv.gz" "$O/maps/BlurModel_${cell}_pred" --res 10000 \
         --window-bp 1000000 --chrom-sizes $SIZES --chroms $CHROMS --name BlurModel
  # ground truth: the windows of the prediction, cut from the .cool as log(count + 1)
  $H adapt contact "$D/hic/$cell.cool" "$O/maps/GT_${cell}" --res 10000 --like "$O/maps/GoodModel_${cell}_pred" \
         --chroms $CHROMS --name "GT $cell"
done

echo "== 2. performance: map accuracy"
for cell in $CELLS; do
  for m in GoodModel BlurModel SeqModel; do
    $H performance --pred "$O/maps/${m}_${cell}_pred" --gt "$O/maps/GT_${cell}" --model $m --dataset $cell \
           --out "$O/performance" --metrics mse,isl_pearson,oe,dsc,scc --distance-curve
  done
done
$H performance --pred "$O/maps/GoodModel_CellA_pred" --gt "$O/maps/GT_CellA" --model GoodModel_0-500kb \
       --dataset CellA --out "$O/performance_500kb" --metrics mse,oe,dsc,scc --max-distance 500000

echo "== 3. convert: map sets -> BEDPE -> .cool (and .hic with JUICER=...)"
HIC_ARGS="--no-hic"
if [[ -n "${JUICER:-}" ]]; then HIC_ARGS="--juicer-jar $JUICER --java-mem 4g"; fi
for cell in $CELLS; do
  $H convert --maps "$O/maps/GT_${cell}" --prefix "$O/hic/GT_${cell}" --chrom-sizes $SIZES --cool --kinds count $HIC_ARGS
  for m in GoodModel BlurModel SeqModel; do
    $H convert --maps "$O/maps/${m}_${cell}_pred" --prefix "$O/hic/${m}_${cell}" --chrom-sizes $SIZES --cool $HIC_ARGS
  done
done

echo "== 4. scc: whole-chromosome HiCRep SCC (GT and prediction on the same windows)"
for cell in $CELLS; do
  for m in GoodModel BlurModel SeqModel; do
    $H scc --gt "$O/hic/GT_${cell}_count.cool" --pred "$O/hic/${m}_${cell}_count.cool" --res 10000 --h 2 \
           --ubr 1000000 --chroms $CHROMS --out "$O/scc/${m}_${cell}_scc"
  done
done

echo "== 5. loops: loop evidence (CellA)"
$H loops --config $D/configs/loops_CellA.yaml

echo "== 6. cellspec: cell-type specificity (3 cell lines)"
$H cellspec --config $D/configs/cellspec.yaml

echo "== 7. compare: models x cell lines with significance tests"
$H compare --config $D/configs/compare.yaml

echo "== 8. check the expected results"
python examples/check_example_results.py "$O"
