#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop(
    "Usage: Rscript sequencing_depth_votu_detection.R <analysis_root_directory> <output_directory>",
    call. = FALSE
  )
}

analysis_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

required_packages <- c(
  "readr", "dplyr", "tidyr", "tibble", "ggplot2", "patchwork", "scales", "ggrepel"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required R packages: ", paste(missing_packages, collapse = ", "),
    ". Install them before running this script.",
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

source_files <- c(
  reads_qc = file.path(analysis_root, "Table_S1_reads_qc_host_removal.tsv"),
  assembly = file.path(analysis_root, "Table_S2_assembly_metaquast.tsv"),
  virus_flow = file.path(analysis_root, "Table_S3_virus_identification_flow.tsv"),
  checkv_votu = file.path(analysis_root, "Table_S4_checkv_votu_info.tsv"),
  votu_master = file.path(analysis_root, "votu_master.tsv")
)
missing_source_files <- source_files[!file.exists(source_files)]
if (length(missing_source_files) > 0L) {
  stop("Missing source files: ", paste(missing_source_files, collapse = ", "), call. = FALSE)
}

read_table <- function(path) {
  readr::read_tsv(path, show_col_types = FALSE, progress = FALSE, name_repair = "minimal")
}
reads_qc <- read_table(source_files[["reads_qc"]])
assembly <- read_table(source_files[["assembly"]])
virus_flow <- read_table(source_files[["virus_flow"]])
checkv_votu <- read_table(source_files[["checkv_votu"]])
votu_master <- read_table(source_files[["votu_master"]])

check_columns <- function(x, required, label) {
  missing <- setdiff(required, names(x))
  if (length(missing) > 0L) {
    stop(label, " is missing fields: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}
check_columns(
  reads_qc,
  c(
    "Sample", "Group", "Host_removal_reference", "Clean_R1_reads", "Clean_R2_reads",
    "Clean_read_pairs", "Clean_total_reads_including_orphans", "Clean_orphan_reads",
    "Clean_total_bases_Gbp", "Clean_read_pair_retention_percent",
    "Clean_total_read_retention_percent"
  ),
  "Table S1"
)
check_columns(
  assembly,
  c("Sample", "Group", "Contigs_ge_1000bp", "Total_length_bp", "N50_bp"),
  "Table S2"
)
check_columns(
  virus_flow,
  c("Stage_order", "Stage", "Primary_count", "Primary_unit", "Threshold_or_rule"),
  "Table S3"
)
check_columns(
  checkv_votu,
  c("vOTU", "checkv_quality", "completeness", "contamination", "Samples_detected_rel_abun_gt0"),
  "Table S4"
)
check_columns(votu_master, c("vOTU"), "vOTU master table")

group_order <- c("H", "F1", "L1", "F2", "L2", "FG")
group_colors <- c(
  H = "#7F7F7F", F1 = "#0072B2", L1 = "#56B4E9",
  F2 = "#D55E00", L2 = "#E69F00", FG = "#009E73"
)
expected_samples <- c(
  "H_1", "H_2",
  "F1_1", "F1_2", "F1_3",
  "L1_1", "L1_2", "L1_3",
  "F2_1", "F2_2", "F2_3",
  "L2_1", "L2_2", "L2_3",
  "FG_1", "FG_2", "FG_3"
)

if (nrow(reads_qc) != 17L || anyDuplicated(reads_qc$Sample) || !setequal(reads_qc$Sample, expected_samples)) {
  stop("Table S1 must contain the expected 17 unique samples.", call. = FALSE)
}
if (nrow(assembly) != 17L || anyDuplicated(assembly$Sample) || !setequal(assembly$Sample, expected_samples)) {
  stop("Table S2 must contain the same 17 unique samples as Table S1.", call. = FALSE)
}
if (any(reads_qc$Group != sub("_.*$", "", reads_qc$Sample)) ||
    any(assembly$Group != sub("_.*$", "", assembly$Sample))) {
  stop("Group labels are inconsistent with sample identifiers in Table S1 or S2.", call. = FALSE)
}
if (anyNA(match(reads_qc$Sample, assembly$Sample))) {
  stop("Table S1 and Table S2 sample names do not align.", call. = FALSE)
}

reads_numeric_fields <- c(
  "Clean_R1_reads", "Clean_R2_reads", "Clean_read_pairs",
  "Clean_total_reads_including_orphans", "Clean_orphan_reads", "Clean_total_bases_Gbp"
)
reads_numeric <- as.matrix(reads_qc[, reads_numeric_fields, drop = FALSE])
storage.mode(reads_numeric) <- "numeric"
if (anyNA(reads_numeric) || any(!is.finite(reads_numeric)) || any(reads_numeric < 0)) {
  stop("Table S1 clean-read fields must be finite, non-missing and non-negative.", call. = FALSE)
}
if (any(abs(reads_qc$Clean_total_reads_including_orphans -
            (2 * reads_qc$Clean_read_pairs + reads_qc$Clean_orphan_reads)) > 0)) {
  stop("Clean_total_reads_including_orphans does not equal 2*Clean_read_pairs + Clean_orphan_reads.", call. = FALSE)
}
if (any(reads_qc$Clean_R1_reads != reads_qc$Clean_read_pairs) ||
    any(reads_qc$Clean_R2_reads != reads_qc$Clean_read_pairs)) {
  stop("Clean R1/R2 read counts do not match Clean_read_pairs.", call. = FALSE)
}

assembly_numeric_fields <- c("Contigs_ge_1000bp", "Total_length_bp", "N50_bp")
assembly_numeric <- as.matrix(assembly[, assembly_numeric_fields, drop = FALSE])
storage.mode(assembly_numeric) <- "numeric"
if (anyNA(assembly_numeric) || any(!is.finite(assembly_numeric)) || any(assembly_numeric < 0)) {
  stop("Selected Table S2 assembly fields must be finite and non-negative.", call. = FALSE)
}

if (nrow(virus_flow) != 12L || anyDuplicated(virus_flow$Stage_order)) {
  stop("Table S3 must contain 12 uniquely ordered virus-identification stages.", call. = FALSE)
}
final_flow_row <- virus_flow %>% filter(Stage_order == max(Stage_order))
if (nrow(final_flow_row) != 1L || final_flow_row$Primary_count != 308L ||
    !grepl("vOTU representatives", final_flow_row$Stage, fixed = TRUE)) {
  stop("Table S3 final stage must contain 308 vOTU representatives.", call. = FALSE)
}

if (nrow(checkv_votu) != 308L || anyNA(checkv_votu$vOTU) || anyDuplicated(checkv_votu$vOTU)) {
  stop("Table S4 must contain 308 unique vOTUs.", call. = FALSE)
}
if (nrow(votu_master) != 308L || anyNA(votu_master$vOTU) || anyDuplicated(votu_master$vOTU)) {
  stop("vOTU master table must contain 308 unique vOTUs.", call. = FALSE)
}
if (!setequal(checkv_votu$vOTU, votu_master$vOTU)) {
  stop("The vOTU identifiers in Table S4 and votu_master.tsv do not match.", call. = FALSE)
}

raw_count_columns <- grep("^raw_counts_", names(votu_master), value = TRUE)
relative_columns <- grep("^rel_abun_", names(votu_master), value = TRUE)
raw_samples <- sub("^raw_counts_", "", raw_count_columns)
relative_samples <- sub("^rel_abun_", "", relative_columns)
if (length(raw_count_columns) != 17L || !setequal(raw_samples, expected_samples)) {
  stop("votu_master.tsv raw-count columns do not match the expected 17 samples.", call. = FALSE)
}
if (length(relative_columns) != 17L || !setequal(relative_samples, expected_samples)) {
  stop("votu_master.tsv relative-abundance columns do not match the expected 17 samples.", call. = FALSE)
}

raw_count_matrix <- as.matrix(votu_master[, raw_count_columns, drop = FALSE])
storage.mode(raw_count_matrix) <- "numeric"
rownames(raw_count_matrix) <- votu_master$vOTU
colnames(raw_count_matrix) <- raw_samples
relative_matrix <- as.matrix(votu_master[, relative_columns, drop = FALSE])
storage.mode(relative_matrix) <- "numeric"
rownames(relative_matrix) <- votu_master$vOTU
colnames(relative_matrix) <- relative_samples
if (anyNA(raw_count_matrix) || any(!is.finite(raw_count_matrix)) || any(raw_count_matrix < 0) ||
    anyNA(relative_matrix) || any(!is.finite(relative_matrix)) || any(relative_matrix < 0)) {
  stop("vOTU count and relative-abundance matrices must be finite and non-negative.", call. = FALSE)
}
if (any(abs(raw_count_matrix - round(raw_count_matrix)) > 1e-10)) {
  stop("Raw vOTU counts must be integer-valued.", call. = FALSE)
}

raw_detection <- raw_count_matrix > 0
relative_detection <- relative_matrix > 0
relative_detection <- relative_detection[, colnames(raw_detection), drop = FALSE]
if (!identical(raw_detection, relative_detection)) {
  differing_cells <- sum(raw_detection != relative_detection)
  stop(
    "Detection mismatch between raw_counts > 0 and rel_abun > 0: ",
    differing_cells, " vOTU-sample cells.",
    call. = FALSE
  )
}
detected_votu_counts <- colSums(raw_detection)

checkv_prevalence_from_master <- rowSums(relative_detection)
names(checkv_prevalence_from_master) <- rownames(relative_detection)
checkv_reported_prevalence <- setNames(
  checkv_votu$Samples_detected_rel_abun_gt0,
  checkv_votu$vOTU
)
checkv_reported_prevalence <- checkv_reported_prevalence[names(checkv_prevalence_from_master)]
if (anyNA(checkv_reported_prevalence) ||
    any(checkv_reported_prevalence != checkv_prevalence_from_master)) {
  stop("Table S4 prevalence counts do not reproduce the per-sample detections in votu_master.tsv.", call. = FALSE)
}

sample_order <- reads_qc %>%
  transmute(
    sample_id = Sample,
    group = factor(Group, levels = group_order),
    replicate = as.integer(sub("^.*_", "", Sample))
  ) %>%
  arrange(group, replicate) %>%
  pull(sample_id)

per_sample <- reads_qc %>%
  transmute(
    sample_id = Sample,
    group = Group,
    biological_source = ifelse(Host_removal_reference == "human", "Human donor reference", "Mouse recipient"),
    host_removal_reference = Host_removal_reference,
    clean_R1_reads = Clean_R1_reads,
    clean_R2_reads = Clean_R2_reads,
    clean_read_pairs = Clean_read_pairs,
    clean_orphan_reads = Clean_orphan_reads,
    clean_total_reads_including_orphans = Clean_total_reads_including_orphans,
    clean_total_reads_million = Clean_total_reads_including_orphans / 1e6,
    clean_total_bases_Gbp = Clean_total_bases_Gbp,
    clean_read_pair_retention_percent = Clean_read_pair_retention_percent,
    clean_total_read_retention_percent = Clean_total_read_retention_percent
  ) %>%
  left_join(
    assembly %>%
      transmute(
        sample_id = Sample,
        assembly_contigs_ge_1000bp = Contigs_ge_1000bp,
        assembly_total_length_bp = Total_length_bp,
        assembly_N50_bp = N50_bp
      ),
    by = "sample_id"
  ) %>%
  mutate(
    detected_votu_count_raw_counts_gt0 = as.integer(detected_votu_counts[sample_id]),
    detected_votu_fraction_of_catalog = detected_votu_count_raw_counts_gt0 / nrow(votu_master),
    group = factor(group, levels = group_order),
    replicate = as.integer(sub("^.*_", "", sample_id)),
    sample_id = factor(sample_id, levels = sample_order)
  ) %>%
  arrange(sample_id)

if (nrow(per_sample) != 17L || anyNA(per_sample) ||
    any(per_sample$detected_votu_count_raw_counts_gt0 < 0 | per_sample$detected_votu_count_raw_counts_gt0 > 308)) {
  stop("Integrated per-sample table failed validation.", call. = FALSE)
}
readr::write_tsv(
  per_sample %>% mutate(sample_id = as.character(sample_id), group = as.character(group)),
  file.path(output_dir, "clean_reads_and_detected_votus_per_sample.tsv")
)

group_summary <- per_sample %>%
  group_by(group) %>%
  summarise(
    n = n(),
    mean_clean_total_reads = mean(clean_total_reads_including_orphans),
    sd_clean_total_reads = sd(clean_total_reads_including_orphans),
    mean_clean_total_reads_million = mean(clean_total_reads_million),
    sd_clean_total_reads_million = sd(clean_total_reads_million),
    mean_detected_votu_count = mean(detected_votu_count_raw_counts_gt0),
    sd_detected_votu_count = sd(detected_votu_count_raw_counts_gt0),
    min_detected_votu_count = min(detected_votu_count_raw_counts_gt0),
    max_detected_votu_count = max(detected_votu_count_raw_counts_gt0),
    .groups = "drop"
  ) %>%
  arrange(group)
readr::write_tsv(
  group_summary %>% mutate(group = as.character(group)),
  file.path(output_dir, "clean_reads_and_detected_votus_group_summary.tsv")
)

format_p <- function(p) {
  ifelse(p < 0.001, "<0.001", paste0("=", formatC(p, format = "f", digits = 3)))
}

run_correlations <- function(x, scope_name, scope_label, depth_metric, depth_label) {
  pearson <- stats::cor.test(
    x[[depth_metric]], x$detected_votu_count_raw_counts_gt0,
    method = "pearson"
  )
  spearman <- suppressWarnings(stats::cor.test(
    x[[depth_metric]], x$detected_votu_count_raw_counts_gt0,
    method = "spearman", exact = FALSE
  ))
  bind_rows(
    tibble(
      scope = scope_name,
      scope_label = scope_label,
      depth_metric = depth_metric,
      depth_label = depth_label,
      method = "Pearson",
      n = nrow(x),
      estimate = unname(pearson$estimate),
      statistic = unname(pearson$statistic),
      df = unname(pearson$parameter),
      p_value = pearson$p.value
    ),
    tibble(
      scope = scope_name,
      scope_label = scope_label,
      depth_metric = depth_metric,
      depth_label = depth_label,
      method = "Spearman",
      n = nrow(x),
      estimate = unname(spearman$estimate),
      statistic = unname(spearman$statistic),
      df = NA_real_,
      p_value = spearman$p.value
    )
  )
}

scope_list <- list(
  mouse_recipients_primary = per_sample %>% filter(group != "H"),
  all_samples_exploratory = per_sample
)
scope_labels <- c(
  mouse_recipients_primary = "Mouse recipients only (primary)",
  all_samples_exploratory = "All samples including H repeats (exploratory)"
)
depth_metrics <- c(
  clean_total_reads_including_orphans = "Clean total reads including orphans",
  clean_read_pairs = "Clean read pairs"
)
correlation_results <- bind_rows(lapply(names(scope_list), function(scope_name) {
  bind_rows(lapply(names(depth_metrics), function(depth_metric) {
    run_correlations(
      scope_list[[scope_name]],
      scope_name,
      scope_labels[[scope_name]],
      depth_metric,
      depth_metrics[[depth_metric]]
    )
  }))
}))
if (nrow(correlation_results) != 8L || anyNA(correlation_results$p_value) ||
    any(!is.finite(correlation_results$estimate))) {
  stop("Expected eight complete correlation-test rows.", call. = FALSE)
}
readr::write_tsv(correlation_results, file.path(output_dir, "clean_reads_votu_correlation_tests.tsv"))

linear_models <- bind_rows(lapply(names(scope_list), function(scope_name) {
  x <- scope_list[[scope_name]]
  fit <- stats::lm(detected_votu_count_raw_counts_gt0 ~ clean_total_reads_million, data = x)
  fit_summary <- summary(fit)
  coefficients <- fit_summary$coefficients
  tibble(
    scope = scope_name,
    scope_label = scope_labels[[scope_name]],
    n = nrow(x),
    intercept = coefficients["(Intercept)", "Estimate"],
    slope_detected_votus_per_million_clean_reads = coefficients["clean_total_reads_million", "Estimate"],
    slope_standard_error = coefficients["clean_total_reads_million", "Std. Error"],
    slope_t_statistic = coefficients["clean_total_reads_million", "t value"],
    slope_p_value = coefficients["clean_total_reads_million", "Pr(>|t|)"],
    r_squared = fit_summary$r.squared,
    adjusted_r_squared = fit_summary$adj.r.squared
  )
}))
readr::write_tsv(linear_models, file.path(output_dir, "clean_reads_votu_linear_models.tsv"))

input_qc <- tibble(
  table = c("Table S1", "Table S2", "Table S3", "Table S4", "votu_master.tsv"),
  role_in_analysis = c(
    "Clean reads after host removal and sample metadata",
    "Assembly metrics and sample-name cross-check",
    "Overall virus-identification flow and final vOTU count check",
    "Final CheckV/vOTU catalog and prevalence cross-check",
    "Per-sample raw counts and relative abundances for detection counting"
  ),
  observed_rows = c(nrow(reads_qc), nrow(assembly), nrow(virus_flow), nrow(checkv_votu), nrow(votu_master)),
  expected_rows = c(17L, 17L, 12L, 308L, 308L),
  status = "PASS"
)
readr::write_tsv(input_qc, file.path(output_dir, "sequencing_depth_input_qc.tsv"))

base_theme <- theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 8.7, color = "#444444", margin = margin(b = 5)),
    plot.caption = element_text(size = 8, color = "#555555", hjust = 0),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

plot_data <- per_sample %>%
  mutate(
    sample_id = factor(sample_id, levels = sample_order),
    group = factor(group, levels = group_order)
  )

p_reads <- ggplot(plot_data, aes(sample_id, clean_total_reads_million, fill = group)) +
  geom_col(width = 0.76, color = "white", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f", clean_total_reads_million)), vjust = -0.25, size = 2.7) +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_y_continuous(limits = c(0, max(plot_data$clean_total_reads_million) * 1.13), expand = expansion(mult = c(0, 0))) +
  labs(
    title = "A  Clean reads after host-sequence removal",
    subtitle = "Clean_total_reads_including_orphans = 2 x clean read pairs + orphan reads",
    x = NULL,
    y = "Clean reads (million)",
    caption = "H samples used a human host-removal reference; mouse recipient samples used a mouse reference."
  ) +
  base_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

p_votu <- ggplot(plot_data, aes(sample_id, detected_votu_count_raw_counts_gt0, fill = group)) +
  geom_col(width = 0.76, color = "white", linewidth = 0.3) +
  geom_text(aes(label = detected_votu_count_raw_counts_gt0), vjust = -0.25, size = 2.7) +
  scale_fill_manual(values = group_colors, guide = "none") +
  scale_y_continuous(limits = c(0, max(plot_data$detected_votu_count_raw_counts_gt0) * 1.13), expand = expansion(mult = c(0, 0))) +
  labs(
    title = "B  Detected vOTUs per sample",
    subtitle = "Detection threshold: raw mapped count > 0; rel_abun > 0 produced identical calls",
    x = NULL,
    y = "Detected vOTUs (n)",
    caption = paste0("Catalog denominator: ", nrow(votu_master), " final vOTUs from Table S4 / vOTU master.")
  ) +
  base_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))

correlation_annotation <- function(scope_name) {
  x <- correlation_results %>%
    filter(
      scope == scope_name,
      depth_metric == "clean_total_reads_including_orphans"
    )
  pearson <- x %>% filter(method == "Pearson")
  spearman <- x %>% filter(method == "Spearman")
  lm_row <- linear_models %>% filter(scope == scope_name)
  paste0(
    "Pearson r = ", sprintf("%.3f", pearson$estimate), ", P ", format_p(pearson$p_value), "\n",
    "Spearman rho = ", sprintf("%.3f", spearman$estimate), ", P ", format_p(spearman$p_value), "\n",
    "Linear-model R-squared = ", sprintf("%.3f", lm_row$r_squared)
  )
}

make_scatter <- function(x, scope_name, panel_title, panel_subtitle) {
  ggplot(x, aes(clean_total_reads_million, detected_votu_count_raw_counts_gt0, color = group)) +
    geom_smooth(
      aes(group = 1), method = "lm", formula = y ~ x,
      se = TRUE, color = "#444444", fill = "#BDBDBD", alpha = 0.25,
      linewidth = 0.7
    ) +
    geom_point(size = 2.8, alpha = 0.95) +
    ggrepel::geom_text_repel(
      aes(label = as.character(sample_id)),
      size = 2.6, color = "#333333", seed = 20260810,
      box.padding = 0.28, point.padding = 0.18,
      min.segment.length = 0, segment.color = "#B0B0B0",
      max.overlaps = Inf, show.legend = FALSE
    ) +
    annotate(
      "label",
      x = -Inf, y = Inf,
      hjust = -0.04, vjust = 1.08,
      label = correlation_annotation(scope_name),
      size = 3.0, label.size = 0.25,
      fill = scales::alpha("white", 0.88), color = "#222222"
    ) +
    scale_color_manual(values = group_colors, drop = TRUE) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    scale_y_continuous(expand = expansion(mult = c(0.10, 0.14))) +
    labs(
      title = panel_title,
      subtitle = panel_subtitle,
      x = "Clean total reads including orphans (million)",
      y = "Detected vOTUs (n)",
      color = "Group"
    ) +
    base_theme +
    theme(legend.position = "bottom")
}

p_scatter_all <- make_scatter(
  plot_data,
  "all_samples_exploratory",
  "C  Read depth and vOTU detection: all samples",
  "Exploratory analysis; H_1 and H_2 are repeats from the same donor"
)
p_scatter_mouse <- make_scatter(
  plot_data %>% filter(group != "H"),
  "mouse_recipients_primary",
  "D  Read depth and vOTU detection: mouse recipients",
  "Primary correlation analysis across the 15 independent day-14 recipient samples"
)

overview <- (p_reads | p_votu) / (p_scatter_all | p_scatter_mouse) +
  plot_annotation(
    title = "Sequencing depth and detected vOTU richness after host-sequence removal",
    subtitle = "Seventeen samples, 308-vOTU catalog and a detection threshold of raw mapped count > 0",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10, color = "#444444")
    )
  )

focused_correlation <- p_scatter_all | p_scatter_mouse
focused_correlation <- focused_correlation +
  plot_annotation(
    title = "Correlation between clean read depth and detected vOTU count",
    subtitle = "Pearson measures linear association; Spearman evaluates monotonic rank association",
    caption = paste(
      "Clean read depth uses Clean_total_reads_including_orphans from Table S1.",
      "Correlation does not establish that sequencing depth causes differences in vOTU richness.",
      sep = "\n"
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10, color = "#444444"),
      plot.caption = element_text(size = 8.5, color = "#555555", hjust = 0)
    )
  )

save_plot_pair <- function(plot, stem, width, height) {
  ggsave(
    file.path(output_dir, paste0(stem, ".png")), plot,
    width = width, height = height, units = "in", dpi = 300, bg = "white"
  )
  ggsave(
    file.path(output_dir, paste0(stem, ".pdf")), plot,
    width = width, height = height, units = "in", device = grDevices::cairo_pdf, bg = "white"
  )
}
save_plot_pair(overview, "sequencing_depth_votu_overview", width = 15.0, height = 11.3)
save_plot_pair(focused_correlation, "clean_reads_votu_correlation", width = 14.2, height = 6.8)

notes <- c(
  "Primary clean-read metric: Table S1 Clean_total_reads_including_orphans, verified as 2*Clean_read_pairs + Clean_orphan_reads.",
  "Per-sample vOTU detection threshold: raw_counts > 0 in votu_master.tsv.",
  "The raw-count detection matrix exactly matched rel_abun > 0 for all 308 x 17 vOTU-sample cells.",
  "Table S4 Samples_detected_rel_abun_gt0 was reproduced exactly from the per-sample detection matrix.",
  "Table S3 final virus-identification stage reports 308 representatives after ANI >= 95% clustering; this matches Table S4 and votu_master.tsv.",
  "Table S2 was used to verify the same 17 sample identifiers and to retain assembly contig count, total length and N50 in the per-sample output.",
  "Primary correlation scope: 15 mouse recipient samples because H_1 and H_2 are repeats from one human donor and are not independent donors.",
  "All-17-sample correlation is reported as exploratory only.",
  "Pearson and Spearman correlations are both reported; the figure regression line is an ordinary least-squares descriptive fit.",
  "A positive or negative association should not be interpreted as causal, and differences between human and mouse samples may confound the all-sample analysis."
)
writeLines(notes, file.path(output_dir, "sequencing_depth_votu_analysis_notes.txt"), useBytes = TRUE)
capture.output(sessionInfo(), file = file.path(output_dir, "sequencing_depth_votu_session_info.txt"))

message("Sequencing-depth/vOTU analysis complete. Results written to: ", output_dir)
