# Short checks for the inputs and outputs used in the final manuscript.

source(file.path("0 - Metadata Processing", "00_setup.R"))

required_inputs <- c(
  file.path(constant_paths$metadata, "merged_wrangled_metadata.rds"),
  file.path(constant_paths$qiime2, "feature-table.tsv"),
  file.path(constant_paths$qiime2, "taxonomy.tsv"),
  file.path(constant_paths$qiime2, "tree.nwk"),
  file.path(constant_paths$phyloseq, "ps_raw.rds"),
  file.path(constant_paths$phyloseq, "ps_rarefied.rds"),
  file.path(constant_paths$phyloseq, "ps_glom.rds"),
  file.path(constant_paths$picrust2, "path_abun_unstrat.tsv.gz"),
  file.path(constant_paths$picrust2, "metacyc_pathways_info.csv")
)

missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0L) {
  stop(
    "Missing analysis inputs: ",
    paste(basename(missing_inputs), collapse = ", "),
    call. = FALSE
  )
}

metadata <- readRDS(file.path(constant_paths$metadata, "merged_wrangled_metadata.rds"))
ps_raw <- readRDS(file.path(constant_paths$phyloseq, "ps_raw.rds"))
ps_rarefied <- readRDS(file.path(constant_paths$phyloseq, "ps_rarefied.rds"))
stopifnot(nrow(metadata) == 997L)
stopifnot(phyloseq::nsamples(ps_raw) == 991L)
stopifnot(phyloseq::nsamples(ps_rarefied) == 829L)

aim1_tables <- c(
  "sample_accounting.csv",
  "sample_accounting_by_country.csv",
  "alpha_diversity_spearman.csv",
  "alpha_diversity_kruskal.csv",
  "alpha_diversity_pairwise_wilcoxon.csv",
  "beta_diversity_permanova.csv"
)
aim1_table_paths <- file.path(output_paths$aim1, "tables", aim1_tables)
if (!all(file.exists(aim1_table_paths))) {
  stop("Missing Aim 1 tables.", call. = FALSE)
}

alpha <- read.csv(
  file.path(output_paths$aim1, "tables", "alpha_diversity_spearman.csv"),
  check.names = FALSE
)
beta <- read.csv(
  file.path(output_paths$aim1, "tables", "beta_diversity_permanova.csv"),
  check.names = FALSE
)
stopifnot(nrow(alpha) == 12L)
stopifnot(nrow(beta) == 6L)
stopifnot(all(c("p_raw", "p_adj", "significant") %in% names(alpha)))
stopifnot(all(c("p_raw", "p_adj", "significant") %in% names(beta)))
stopifnot(identical(alpha$significant, !is.na(alpha$p_adj) & alpha$p_adj < 0.05))
stopifnot(identical(beta$significant, !is.na(beta$p_adj) & beta$p_adj < 0.05))

aim2_tables <- c("phylum_relative_abundance.csv", "core_genera.csv")
aim2_table_paths <- file.path(output_paths$aim2, "tables", aim2_tables)
if (!all(file.exists(aim2_table_paths))) {
  stop("Missing Aim 2 tables.", call. = FALSE)
}

figure_5_path <- file.path(project_root, "4 - Aim 2 - Composition", "Figure_5.png")
if (!file.exists(figure_5_path)) stop("Missing frozen Figure 5.", call. = FALSE)
expected_figure_5_sha256 <- "e59e3cf06eaa66d935c1dfebab3454aea3a252e54fad47019eeabcd4c4f675c2"
observed_figure_5_sha256 <- system2(
  "shasum",
  c("-a", "256", shQuote(figure_5_path)),
  stdout = TRUE
)
observed_figure_5_sha256 <- strsplit(observed_figure_5_sha256, "[[:space:]]+")[[1]][[1]]
stopifnot(identical(observed_figure_5_sha256, expected_figure_5_sha256))

functional_tables <- c(
  "functional_permanova_global.csv",
  "functional_permanova_interaction.csv",
  "functional_permanova_by_country.csv",
  "functional_permanova_by_bmi.csv",
  "functional_deseq2.csv",
  "functional_pathway_correlations.csv"
)
functional_table_paths <- file.path(
  output_paths$aim3,
  "tables",
  functional_tables
)
if (!all(file.exists(functional_table_paths))) {
  stop("Missing functional-analysis tables.", call. = FALSE)
}

global_permanova <- read.csv(
  file.path(output_paths$aim3, "tables", "functional_permanova_global.csv"),
  check.names = FALSE
)
functional_deseq2 <- read.csv(
  file.path(output_paths$aim3, "tables", "functional_deseq2.csv"),
  check.names = FALSE
)
stopifnot(identical(
  global_permanova$term,
  c("country", "bmi_category", "country:bmi_category")
))
stopifnot(all(c("p_raw", "p_adj", "significant") %in% names(global_permanova)))
stopifnot(setequal(
  unique(functional_deseq2$comparison),
  c("Obese vs Normal Weight", "Overweight vs Normal Weight")
))
stopifnot(!any(functional_deseq2$comparison == "Obese vs Overweight"))

sensitivity_tables <- c("ms_only_sample_counts.csv", "ms_only_sensitivity.csv")
sensitivity_paths <- file.path(
  output_paths$supplemental,
  "tables",
  sensitivity_tables
)
if (!all(file.exists(sensitivity_paths))) {
  stop("Missing sensitivity-analysis tables.", call. = FALSE)
}

required_files <- c(
  file.path(output_paths$aim1, "figures", "Figure_1.png"),
  file.path(output_paths$aim1, "figures", "Figure_2.png"),
  file.path(output_paths$aim1, "figures", "Supplemental_Figure_1.png"),
  file.path(output_paths$aim2, "figures", "Figure_3.png"),
  file.path(output_paths$aim2, "figures", "Figure_4.png"),
  file.path(output_paths$aim3, "figures", "Figure_6.png"),
  file.path(output_paths$aim3, "figures", "Supplemental_Figure_2.png"),
  file.path(output_paths$supplemental, "Supplemental_Figure_3.png"),
  file.path(
    output_paths$final,
    c(
      paste0("Remtulla_et_al_2026_Fig", 1:6, "_Revised.png"),
      paste0(
        "Remtulla_et_al_2026_Supplemental_Figure_",
        1:3,
        "_Revised.png"
      )
    )
  )
)

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop(
    "Missing final outputs: ",
    paste(basename(missing_files), collapse = ", "),
    call. = FALSE
  )
}

expected_final_hashes <- c(
  Remtulla_et_al_2026_Fig1_Revised.png = "9419df7bb933df710a76220c5e4e95d7bbc22f91767e57616551486af659ddc8",
  Remtulla_et_al_2026_Fig2_Revised.png = "26fc597ae17f35275529552c878e83c2a8f1befafe2a5aa2a4af31e22d147e45",
  Remtulla_et_al_2026_Fig3_Revised.png = "80276c9f0ca9df14dc5ac63aa5ec83271d518dfedf856997bbc6408114dcecee",
  Remtulla_et_al_2026_Fig4_Revised.png = "527c960bc09596d018afc0b3ae24218898f348ab5f7d0a2e407f108c832e1cde",
  Remtulla_et_al_2026_Fig5_Revised.png = "e59e3cf06eaa66d935c1dfebab3454aea3a252e54fad47019eeabcd4c4f675c2",
  Remtulla_et_al_2026_Fig6_Revised.png = "7d5a2b9abd94e3432f264829cb9f0baac94a05a39cfdfcc590141dd6765dd3b1",
  Remtulla_et_al_2026_Supplemental_Figure_1_Revised.png = "bc4f218fbe523fc7cb05ee91a5a348c8f29715301a80cbbda387864a236d1674",
  Remtulla_et_al_2026_Supplemental_Figure_2_Revised.png = "a8a3fbd7dbe84facef9204776bbaf0a89364c1b43e8cf105f9f53bbf0c51a2d4",
  Remtulla_et_al_2026_Supplemental_Figure_3_Revised.png = "7e8b841b6b3be5b184b611594b6a2f28f891d45649c7ea7254f5139414538f03"
)
observed_final_hashes <- vapply(names(expected_final_hashes), function(filename) {
  result <- system2(
    "shasum",
    c("-a", "256", shQuote(file.path(output_paths$final, filename))),
    stdout = TRUE
  )
  strsplit(result, "[[:space:]]+")[[1]][[1]]
}, character(1))
stopifnot(identical(
  unname(observed_final_hashes),
  unname(expected_final_hashes)
))

png_dimensions <- function(path) {
  connection <- file(path, "rb")
  on.exit(close(connection))
  header <- readBin(connection, what = "raw", n = 24L)
  decode_uint32 <- function(bytes) sum(as.integer(bytes) * 256^(3:0))
  c(
    width = decode_uint32(header[17:20]),
    height = decode_uint32(header[21:24])
  )
}

s1_dimensions <- png_dimensions(
  file.path(output_paths$aim1, "figures", "Supplemental_Figure_1.png")
)
s2_dimensions <- png_dimensions(
  file.path(output_paths$aim3, "figures", "Supplemental_Figure_2.png")
)
s3_dimensions <- png_dimensions(
  file.path(output_paths$supplemental, "Supplemental_Figure_3.png")
)
stopifnot(s1_dimensions[["height"]] > s1_dimensions[["width"]])
stopifnot(s2_dimensions[["width"]] > s2_dimensions[["height"]])
stopifnot(s3_dimensions[["width"]] > s3_dimensions[["height"]])

s3_sha256 <- system2(
  "shasum",
  c(
    "-a", "256",
    shQuote(file.path(output_paths$supplemental, "Supplemental_Figure_3.png"))
  ),
  stdout = TRUE
)
s3_sha256 <- strsplit(s3_sha256, "[[:space:]]+")[[1]][[1]]
stopifnot(identical(
  s3_sha256,
  "7e8b841b6b3be5b184b611594b6a2f28f891d45649c7ea7254f5139414538f03"
))

cat("PASS: all final project outputs are present\n")
