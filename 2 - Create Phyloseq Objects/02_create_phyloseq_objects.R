# Create the phyloseq objects used by the three analysis aims.
# Inputs are compact QIIME 2 exports stored in constants/qiime2.

source(file.path("0 - Metadata Processing", "00_setup.R"))

feature_table <- utils::read.table(
  file.path(constant_paths$qiime2, "feature-table.tsv"),
  sep = "\t",
  header = TRUE,
  skip = 1,
  comment.char = "",
  check.names = FALSE
)
feature_matrix <- as.matrix(feature_table[, -1, drop = FALSE])
rownames(feature_matrix) <- feature_table[[1]]
otu <- phyloseq::otu_table(feature_matrix, taxa_are_rows = TRUE)

metadata <- utils::read.table(
  file.path(constant_paths$metadata, "merged_wrangled_metadata.tsv"),
  sep = "\t",
  header = TRUE,
  check.names = FALSE
)
metadata_table <- as.data.frame(metadata[, -1, drop = FALSE])
rownames(metadata_table) <- metadata[[1]]
sample_data <- phyloseq::sample_data(metadata_table)

taxonomy <- utils::read.table(
  file.path(constant_paths$qiime2, "taxonomy.tsv"),
  sep = "\t",
  header = TRUE,
  check.names = FALSE
)
names(taxonomy)[1] <- "FeatureID"
taxonomy <- taxonomy[taxonomy$FeatureID %in% rownames(feature_matrix), ]
taxonomy <- taxonomy[match(rownames(feature_matrix), taxonomy$FeatureID), ]
taxonomy_table <- taxonomy |>
  dplyr::select(-Confidence) |>
  tidyr::separate(
    col = Taxon,
    sep = "; ",
    into = c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")
  ) |>
  as.data.frame()
taxonomy_matrix <- as.matrix(taxonomy_table[, -1, drop = FALSE])
rownames(taxonomy_matrix) <- taxonomy$FeatureID
taxa <- phyloseq::tax_table(taxonomy_matrix)

tree <- ape::read.tree(file.path(constant_paths$qiime2, "tree.nwk"))
ps_raw <- phyloseq::phyloseq(otu, sample_data, taxa, tree)
ps_rarefied <- phyloseq::rarefy_even_depth(
  ps_raw,
  rngseed = 475,
  sample.size = 11500,
  verbose = FALSE
)
ps_glom <- phyloseq::tax_glom(ps_raw, taxrank = "Genus", NArm = FALSE)

stopifnot(phyloseq::nsamples(ps_raw) == 991L)
stopifnot(phyloseq::nsamples(ps_rarefied) == 829L)

saveRDS(ps_raw, file.path(constant_paths$phyloseq, "ps_raw.rds"))
saveRDS(ps_rarefied, file.path(constant_paths$phyloseq, "ps_rarefied.rds"))
saveRDS(ps_glom, file.path(constant_paths$phyloseq, "ps_glom.rds"))

cat("Phyloseq objects created: 991 processed and 829 rarefied samples\n")
