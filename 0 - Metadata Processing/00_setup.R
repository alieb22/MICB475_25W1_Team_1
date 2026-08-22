# Shared setup for the final analysis scripts.
# Open project_2_final.Rproj or run scripts from the project_2_final folder.

project_root <- normalizePath(getwd(), mustWork = TRUE)
if (!file.exists(file.path(project_root, "project_2_final.Rproj"))) {
  stop("Run this analysis from the project_2_final folder.", call. = FALSE)
}

set.seed(475)

constant_paths <- list(
  metadata = file.path(project_root, "constants", "metadata"),
  qiime2 = file.path(project_root, "constants", "qiime2"),
  phyloseq = file.path(project_root, "constants", "phyloseq"),
  picrust2 = file.path(project_root, "constants", "picrust2")
)

output_paths <- list(
  aim1 = file.path(project_root, "outputs", "3 - Aim 1 - Diversity"),
  aim2 = file.path(project_root, "outputs", "4 - Aim 2 - Composition"),
  aim3 = file.path(project_root, "outputs", "6 - Aim 3 - Functional Analysis"),
  final = file.path(project_root, "outputs", "7 - Final Figures"),
  supplemental = file.path(
    project_root,
    "outputs",
    "8 - Sensitivity and Supplemental Analyses"
  )
)

invisible(lapply(c(constant_paths, output_paths), function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}))

bh_adjust <- function(p_values) {
  stats::p.adjust(p_values, method = "BH")
}

significance_stars <- function(p_values) {
  ifelse(
    is.na(p_values), "",
    ifelse(
      p_values < 0.001, "***",
      ifelse(p_values < 0.01, "**", ifelse(p_values < 0.05, "*", ""))
    )
  )
}

format_stat <- function(value, digits = 3) {
  ifelse(
    is.na(value), "NA",
    formatC(value, digits = digits, format = "fg", flag = "#")
  )
}

write_table <- function(data, output_folder, filename) {
  readr::write_csv(data, file.path(output_folder, filename), na = "")
}

save_plot <- function(plot, output_folder, filename, width, height, dpi = 600) {
  ggplot2::ggsave(
    filename = file.path(output_folder, filename),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi
  )
}

require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0L) {
    stop("Missing required R packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}

safe_output_path <- function(paths, ...) {
  destination <- normalizePath(
    file.path(paths$output_root, ...),
    mustWork = FALSE
  )
  output_root <- normalizePath(paths$output_root, mustWork = FALSE)
  if (!startsWith(destination, paste0(output_root, .Platform$file.sep))) {
    stop("Refusing to write outside the project output folder.", call. = FALSE)
  }
  destination
}

ensure_output_dirs <- function(paths) {
  directories <- c(paths$table_root, paths$figure_root, paths$log_root)
  invisible(lapply(directories, dir.create, recursive = TRUE, showWarnings = FALSE))
}

write_output_table <- function(data, paths, relative_path) {
  destination <- safe_output_path(paths, relative_path)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(data, destination, na = "")
}

save_output_plot <- function(plot, paths, relative_path, width, height, dpi = 600) {
  destination <- safe_output_path(paths, relative_path)
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    filename = destination,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    limitsize = FALSE
  )
}
