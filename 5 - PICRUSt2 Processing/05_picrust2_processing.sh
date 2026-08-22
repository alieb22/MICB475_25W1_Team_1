# PICRUSt2 processing commands
# Paste these into a terminal from the project_2_final folder after QIIME 2.

conda deactivate
conda activate picrust2

mkdir -p "outputs/5 - PICRUSt2 Processing"

picrust2_pipeline.py \
  -s constants/qiime2/dna-sequences.fasta \
  -i constants/qiime2/feature-table.biom \
  -o "outputs/5 - PICRUSt2 Processing/picrust2_out" \
  --verbose \
  -p 4 \
  2>&1 | tee "outputs/5 - PICRUSt2 Processing/picrust2_pipeline.log"

cp \
  "outputs/5 - PICRUSt2 Processing/picrust2_out/pathways_out/path_abun_unstrat.tsv.gz" \
  constants/picrust2/path_abun_unstrat.tsv.gz
