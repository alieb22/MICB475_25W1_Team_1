# QIIME 2 processing commands
# Paste these into a terminal from the project_2_final folder.
# Update the manifest and classifier paths before running.

ms_manifest="/path/to/ms_manifest.tsv"
colombia_manifest="/path/to/colombia_manifest.tsv"
parkinsons_manifest="/path/to/parkinsons_manifest.tsv"
classifier="/path/to/silva_classifier.qza"

metadata="constants/metadata/merged_wrangled_metadata.tsv"
output="outputs/1 - QIIME2 Processing"

mkdir -p "$output/ms" "$output/colombia" "$output/parkinsons" "$output/merged"

# Import the three single-end datasets

qiime tools import \
  --type "SampleData[SequencesWithQuality]" \
  --input-format SingleEndFastqManifestPhred33V2 \
  --input-path "$ms_manifest" \
  --output-path "$output/ms/demux.qza"

qiime tools import \
  --type "SampleData[SequencesWithQuality]" \
  --input-format SingleEndFastqManifestPhred33V2 \
  --input-path "$colombia_manifest" \
  --output-path "$output/colombia/demux.qza"

qiime tools import \
  --type "SampleData[SequencesWithQuality]" \
  --input-format SingleEndFastqManifestPhred33V2 \
  --input-path "$parkinsons_manifest" \
  --output-path "$output/parkinsons/demux.qza"

# Keep only samples included in the harmonized metadata

qiime demux filter-samples \
  --i-demux "$output/ms/demux.qza" \
  --m-metadata-file "$metadata" \
  --p-where "dataset_origin='ms'" \
  --o-filtered-demux "$output/ms/filtered_demux.qza"

qiime demux filter-samples \
  --i-demux "$output/colombia/demux.qza" \
  --m-metadata-file "$metadata" \
  --p-where "dataset_origin='colombia'" \
  --o-filtered-demux "$output/colombia/filtered_demux.qza"

qiime demux filter-samples \
  --i-demux "$output/parkinsons/demux.qza" \
  --m-metadata-file "$metadata" \
  --p-where "dataset_origin='parkinsons'" \
  --o-filtered-demux "$output/parkinsons/filtered_demux.qza"

# Denoise each dataset with DADA2

qiime dada2 denoise-single \
  --i-demultiplexed-seqs "$output/ms/filtered_demux.qza" \
  --p-trim-left 0 \
  --p-trunc-len 151 \
  --o-representative-sequences "$output/ms/rep_seqs.qza" \
  --o-table "$output/ms/feature_table.qza" \
  --o-denoising-stats "$output/ms/denoising_stats.qza"

qiime dada2 denoise-single \
  --i-demultiplexed-seqs "$output/colombia/filtered_demux.qza" \
  --p-trim-left 0 \
  --p-trunc-len 251 \
  --o-representative-sequences "$output/colombia/rep_seqs.qza" \
  --o-table "$output/colombia/feature_table.qza" \
  --o-denoising-stats "$output/colombia/denoising_stats.qza"

qiime dada2 denoise-single \
  --i-demultiplexed-seqs "$output/parkinsons/filtered_demux.qza" \
  --p-trim-left 0 \
  --p-trunc-len 251 \
  --o-representative-sequences "$output/parkinsons/rep_seqs.qza" \
  --o-table "$output/parkinsons/feature_table.qza" \
  --o-denoising-stats "$output/parkinsons/denoising_stats.qza"

# Merge the feature tables and representative sequences

qiime feature-table merge \
  --i-tables "$output/colombia/feature_table.qza" \
  --i-tables "$output/parkinsons/feature_table.qza" \
  --i-tables "$output/ms/feature_table.qza" \
  --o-merged-table "$output/merged/feature_table.qza"

qiime feature-table merge-seqs \
  --i-data "$output/colombia/rep_seqs.qza" \
  --i-data "$output/parkinsons/rep_seqs.qza" \
  --i-data "$output/ms/rep_seqs.qza" \
  --o-merged-data "$output/merged/rep_seqs.qza"

# Assign taxonomy

qiime feature-classifier classify-sklearn \
  --i-classifier "$classifier" \
  --i-reads "$output/merged/rep_seqs.qza" \
  --o-classification "$output/merged/taxonomy.qza"

# Remove mitochondrial, chloroplast, and low-abundance features

qiime taxa filter-table \
  --i-table "$output/merged/feature_table.qza" \
  --i-taxonomy "$output/merged/taxonomy.qza" \
  --p-exclude mitochondria,chloroplast \
  --o-filtered-table "$output/merged/feature_table_no_mito_chloro.qza"

qiime taxa filter-seqs \
  --i-sequences "$output/merged/rep_seqs.qza" \
  --i-taxonomy "$output/merged/taxonomy.qza" \
  --p-exclude mitochondria,chloroplast \
  --o-filtered-sequences "$output/merged/rep_seqs_no_mito_chloro.qza"

qiime feature-table filter-features \
  --i-table "$output/merged/feature_table_no_mito_chloro.qza" \
  --p-min-frequency 10 \
  --p-min-samples 2 \
  --o-filtered-table "$output/merged/filtered_feature_table.qza"

qiime feature-table filter-seqs \
  --i-data "$output/merged/rep_seqs_no_mito_chloro.qza" \
  --i-table "$output/merged/filtered_feature_table.qza" \
  --o-filtered-data "$output/merged/filtered_rep_seqs.qza"

# Build the phylogenetic tree and alpha-rarefaction visualization

qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences "$output/merged/filtered_rep_seqs.qza" \
  --o-alignment "$output/merged/aligned_rep_seqs.qza" \
  --o-masked-alignment "$output/merged/masked_aligned_rep_seqs.qza" \
  --o-tree "$output/merged/unrooted_tree.qza" \
  --o-rooted-tree "$output/merged/rooted_tree.qza"

qiime diversity alpha-rarefaction \
  --i-table "$output/merged/filtered_feature_table.qza" \
  --i-phylogeny "$output/merged/rooted_tree.qza" \
  --p-max-depth 20000 \
  --m-metadata-file "$metadata" \
  --o-visualization "$output/merged/alpha_rarefaction.qzv"

# Export the compact files used by the R and PICRUSt2 steps

qiime tools export \
  --input-path "$output/merged/filtered_feature_table.qza" \
  --output-path constants/qiime2

qiime tools export \
  --input-path "$output/merged/taxonomy.qza" \
  --output-path constants/qiime2

qiime tools export \
  --input-path "$output/merged/rooted_tree.qza" \
  --output-path constants/qiime2

qiime tools export \
  --input-path "$output/merged/filtered_rep_seqs.qza" \
  --output-path constants/qiime2

biom convert \
  -i constants/qiime2/feature-table.biom \
  -o constants/qiime2/feature-table.tsv \
  --to-tsv
