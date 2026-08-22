# Run the complete R workflow using the prepared QIIME 2 and PICRUSt2 inputs.
# The shell workflows in steps 1 and 5 are not rerun here.

if (!file.exists("project_2_final.Rproj")) {
  stop("Run this script from the project_2_final folder.", call. = FALSE)
}

scripts <- c(
  file.path("0 - Metadata Processing", "00_setup.R"),
  file.path("0 - Metadata Processing", "01_metadata_wrangling.R"),
  file.path("2 - Create Phyloseq Objects", "02_create_phyloseq_objects.R"),
  file.path("3 - Aim 1 - Diversity", "03_diversity_analysis.R"),
  file.path("4 - Aim 2 - Composition", "04_composition_analysis.R"),
  file.path("6 - Aim 3 - Functional Analysis", "06_functional_analysis.R"),
  file.path(
    "8 - Sensitivity and Supplemental Analyses",
    "08_ms_sensitivity_analysis.R"
  ),
  file.path(
    "8 - Sensitivity and Supplemental Analyses",
    "08_supplemental_figure_3.R"
  ),
  file.path("7 - Final Figures", "07_assemble_final_figures.R"),
  file.path(
    "8 - Sensitivity and Supplemental Analyses",
    "08_check_final_outputs.R"
  )
)

for (script in scripts) {
  cat("\nRunning ", script, "\n", sep = "")
  source(script)
}

cat("\nAll final R analyses and checks completed successfully\n")
