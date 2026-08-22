# Regenerate Supplemental Figure 3 without changing the frozen Figure 5 image.

source(file.path("0 - Metadata Processing", "00_setup.R"))

figure_5_path <- file.path(project_root, "4 - Aim 2 - Composition", "Figure_5.png")
hash_before <- system2(
  "shasum",
  c("-a", "256", shQuote(figure_5_path)),
  stdout = TRUE
)
hash_before <- strsplit(hash_before, "[[:space:]]+")[[1]][[1]]

temporary_output <- tempfile("supplemental-figure-3-")
dir.create(temporary_output, recursive = TRUE)

# The original script creates several intermediate plots. Redirect those writes
# to a temporary folder and keep only the final supplemental figure.
original_ggsave <- ggplot2::ggsave
ggsave <- function(filename, ...) {
  original_ggsave(file.path(temporary_output, basename(filename)), ...)
}
write.csv <- function(x, file, ...) {
  utils::write.csv(x, file.path(temporary_output, basename(file)), ...)
}

source(file.path(
  "4 - Aim 2 - Composition",
  "04_figure_5_original_analysis.R"
))

supplemental_figure_3 <- (overweight_normal_volcano | obese_normal_volcano) +
  patchwork::plot_annotation(tag_levels = "A") &
  ggplot2::theme(
    plot.tag = ggplot2::element_text(size = 16, face = "bold")
  )

# ggrepel label placement can vary between R sessions. Keep the regenerated
# version for comparison, then copy the exact figure supplied with the paper.
destination <- file.path(
  output_paths$supplemental,
  "Supplemental_Figure_3_regenerated.png"
)
original_ggsave(
  destination,
  supplemental_figure_3,
  width = 16,
  height = 8,
  dpi = 600
)
unlink(temporary_output, recursive = TRUE)

submitted_figure <- file.path(
  project_root,
  "8 - Sensitivity and Supplemental Analyses",
  "Supplemental_Figure_3.png"
)
file.copy(
  submitted_figure,
  file.path(output_paths$supplemental, "Supplemental_Figure_3.png"),
  overwrite = TRUE
)

hash_after <- system2(
  "shasum",
  c("-a", "256", shQuote(figure_5_path)),
  stdout = TRUE
)
hash_after <- strsplit(hash_after, "[[:space:]]+")[[1]][[1]]
stopifnot(identical(hash_before, hash_after))

cat("Supplemental Figure 3 regenerated; Figure 5 is unchanged\n")
