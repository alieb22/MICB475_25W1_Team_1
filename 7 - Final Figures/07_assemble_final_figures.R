# Collect the final main and supplemental figures under the manuscript filenames.

source(file.path("0 - Metadata Processing", "00_setup.R"))

figure_sources <- c(
  Remtulla_et_al_2026_Fig1_Revised.png = file.path(
    output_paths$aim1, "figures", "Figure_1.png"
  ),
  Remtulla_et_al_2026_Fig2_Revised.png = file.path(
    output_paths$aim1, "figures", "Figure_2.png"
  ),
  Remtulla_et_al_2026_Fig3_Revised.png = file.path(
    output_paths$aim2, "figures", "Figure_3.png"
  ),
  Remtulla_et_al_2026_Fig4_Revised.png = file.path(
    output_paths$aim2, "figures", "Figure_4.png"
  ),
  Remtulla_et_al_2026_Fig5_Revised.png = file.path(
    project_root, "4 - Aim 2 - Composition", "Figure_5.png"
  ),
  Remtulla_et_al_2026_Fig6_Revised.png = file.path(
    output_paths$aim3, "figures", "Figure_6.png"
  ),
  Remtulla_et_al_2026_Supplemental_Figure_1_Revised.png = file.path(
    output_paths$aim1, "figures", "Supplemental_Figure_1.png"
  ),
  Remtulla_et_al_2026_Supplemental_Figure_2_Revised.png = file.path(
    output_paths$aim3, "figures", "Supplemental_Figure_2.png"
  ),
  Remtulla_et_al_2026_Supplemental_Figure_3_Revised.png = file.path(
    output_paths$supplemental, "Supplemental_Figure_3.png"
  )
)

missing_sources <- figure_sources[!file.exists(figure_sources)]
if (length(missing_sources) > 0L) {
  stop(
    "Cannot assemble final figures; missing: ",
    paste(basename(missing_sources), collapse = ", "),
    call. = FALSE
  )
}

for (filename in names(figure_sources)) {
  copied <- file.copy(
    figure_sources[[filename]],
    file.path(output_paths$final, filename),
    overwrite = TRUE
  )
  if (!copied) stop("Could not copy ", filename, call. = FALSE)
}

cat("Final figure folder assembled: 6 main and 3 supplemental figures\n")
