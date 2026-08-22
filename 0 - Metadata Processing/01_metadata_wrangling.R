# Harmonize the metadata from the three source studies.
# Output: constants/metadata/merged_wrangled_metadata.tsv and .rds

source(file.path("0 - Metadata Processing", "00_setup.R"))

colombia_raw <- readr::read_tsv(
  file.path(constant_paths$metadata, "source_metadata", "colombia_metadata.txt"),
  show_col_types = FALSE
)
ms_raw <- readr::read_tsv(
  file.path(constant_paths$metadata, "source_metadata", "ms_metadata.tsv"),
  show_col_types = FALSE
)
parkinsons_raw <- readr::read_tsv(
  file.path(constant_paths$metadata, "source_metadata", "parkinsons_metadata.txt"),
  show_col_types = FALSE
)

colombia_metadata <- colombia_raw |>
  dplyr::rename(`sample-id` = `#SampleID`, bmi = BMI, age = age_years) |>
  dplyr::mutate(
    dataset_origin = "colombia",
    bmi_category = cut(
      bmi,
      breaks = c(0, 18.5, 25, 30, Inf),
      labels = c("underweight", "normal_weight", "overweight", "obese"),
      right = FALSE
    ),
    bmi = round(bmi, 1),
    city = dplyr::case_when(
      stringr::str_detect(city, "Barranquilla") ~ "barranquilla",
      stringr::str_detect(city, "Bogota") ~ "bogota",
      stringr::str_detect(city, "Bucaramanga") ~ "bucaramanga",
      stringr::str_detect(city, "Cali") ~ "cali",
      stringr::str_detect(city, "Medellin") ~ "medellin",
      TRUE ~ NA_character_
    ),
    country = "colombia",
    continent = "south_america"
  ) |>
  dplyr::select(
    `sample-id`, dataset_origin, bmi, bmi_category, sex,
    age, city, country, continent
  )

ms_metadata <- ms_raw |>
  dplyr::rename(city = site_x) |>
  dplyr::mutate(
    dataset_origin = "ms",
    bmi_category = cut(
      bmi,
      breaks = c(0, 18.5, 25, 30, Inf),
      labels = c("underweight", "normal_weight", "overweight", "obese"),
      right = FALSE
    ),
    bmi = round(bmi, 1),
    sex = dplyr::case_when(
      sex == "F" ~ "female",
      sex == "M" ~ "male",
      TRUE ~ NA_character_
    ),
    city = dplyr::case_when(
      stringr::str_detect(city, "San Francisco") ~ "san_francisco",
      stringr::str_detect(city, "Boston") ~ "boston",
      stringr::str_detect(city, "New York") ~ "new_york",
      stringr::str_detect(city, "Pittsburgh") ~ "pittsburgh",
      stringr::str_detect(city, "Edinburgh") ~ "edinburgh",
      stringr::str_detect(city, "San Sebastian") ~ "san_sebastian",
      stringr::str_detect(city, "Buenos Aires") ~ "buenos_aires",
      TRUE ~ NA_character_
    ),
    country = dplyr::case_when(
      city %in% c("san_francisco", "boston", "new_york", "pittsburgh") ~ "usa",
      city == "edinburgh" ~ "scotland",
      city == "san_sebastian" ~ "spain",
      city == "buenos_aires" ~ "argentina",
      TRUE ~ NA_character_
    ),
    continent = dplyr::case_when(
      country == "usa" ~ "north_america",
      country %in% c("scotland", "spain") ~ "europe",
      country == "argentina" ~ "south_america",
      TRUE ~ NA_character_
    )
  ) |>
  dplyr::filter(disease == "Control") |>
  dplyr::select(
    `sample-id`, dataset_origin, bmi, bmi_category, sex,
    age, city, country, continent
  )

parkinsons_metadata <- parkinsons_raw |>
  dplyr::rename(`sample-id` = `#SampleID`, bmi = BMI, age = Age, sex = Sex) |>
  dplyr::mutate(
    dataset_origin = "parkinsons",
    bmi_category = cut(
      bmi,
      breaks = c(0, 18.5, 25, 30, Inf),
      labels = c("underweight", "normal_weight", "overweight", "obese"),
      right = FALSE
    ),
    bmi = round(bmi, 1),
    sex = dplyr::case_when(
      sex == "Female" ~ "female",
      sex == "Male" ~ "male",
      TRUE ~ NA_character_
    ),
    city = "vancouver",
    country = "canada",
    continent = "north_america"
  ) |>
  dplyr::filter(Disease == "Control") |>
  dplyr::select(
    `sample-id`, dataset_origin, bmi, bmi_category, sex,
    age, city, country, continent
  )

merged_metadata <- dplyr::bind_rows(
  colombia_metadata,
  ms_metadata,
  parkinsons_metadata
) |>
  tidyr::drop_na() |>
  dplyr::filter(bmi_category != "underweight") |>
  dplyr::mutate(
    `sample-id` = as.character(`sample-id`),
    dataset_origin = factor(dataset_origin),
    bmi = as.numeric(bmi),
    bmi_category = factor(bmi_category),
    sex = factor(sex),
    age = as.numeric(age),
    city = factor(city),
    country = factor(country),
    continent = factor(continent)
  )

stopifnot(nrow(merged_metadata) == 997L)
readr::write_tsv(
  merged_metadata,
  file.path(constant_paths$metadata, "merged_wrangled_metadata.tsv")
)
saveRDS(
  merged_metadata,
  file.path(constant_paths$metadata, "merged_wrangled_metadata.rds")
)

cat("Metadata processing complete: ", nrow(merged_metadata), " samples\n", sep = "")
