# Figure 2 final artwork only. Existing alpha-diversity data/statistics are read-only.
# Run with R 4.4.1: Rscript make_Figure2_alpha_diversity_final.R
invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
suppressPackageStartupMessages(library(readr))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(tidyr))
suppressPackageStartupMessages(library(vegan))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(jsonlite))

root <- "G:/2026_ME/codex_result2"
out <- file.path(root, "alpha_diversity_final")
qa <- file.path(out, "qa/Figure2_final")
dir.create(qa, recursive=TRUE, showWarnings=FALSE)
stopifnot(getRversion() == numeric_version("4.4.1"))
master_path <- file.path(root, "votu_master.tsv")
alpha_path <- file.path(out, "01_alpha_diversity_per_sample.csv")
mapping_path <- file.path(out, "00_sample_group_mapping.csv")
summary_path <- file.path(out, "02_alpha_diversity_group_summary.csv")
selected_md5 <- "4ab94ed28197cdc4d8b4ddcd8dbca0b0"
stopifnot(unname(tools::md5sum(master_path)) == selected_md5)

new_files <- c("Figure2_alpha_diversity_8panels.pdf", "Figure2_alpha_diversity_8panels.png",
  "Figure2_main_Shannon_only.pdf", "Figure2_main_Shannon_only.png",
  "figure_legend_Figure2.md", "figure_legend_Figure2.docx",
  "make_Figure2_alpha_diversity_final.R", "Figure2_plot_notes.md")
legacy <- list.files(out, full.names=TRUE, recursive=FALSE)
legacy <- legacy[!dir.exists(legacy) & !basename(legacy) %in% new_files &
  !grepl("^~\\$", basename(legacy))]
protected <- c(master_path, legacy)
hash_before <- tools::md5sum(protected)
csv_write <- function(x, name) readr::write_excel_csv(x, file.path(qa, name), na="NA")

groups <- c("F1", "F2", "FG", "L1", "L2")
expected <- unlist(lapply(groups, function(g) paste0(g, "_", 1:3)), use.names=FALSE)
metrics <- c("Shannon", "Observed", "Simpson_1minusD", "Pielou")
metric_labels <- c(Shannon="Shannon diversity (ln)", Observed="Observed vOTUs",
  Simpson_1minusD="Simpson diversity (1\u2212D)", Pielou="Pielou evenness")
palette <- c(F1="#4C8CA8", F2="#D49A55", FG="#579D86", L1="#899AC3", L2="#B98090")

master <- readr::read_tsv(master_path, col_types=cols(.default=col_character()),
  name_repair="minimal", show_col_types=FALSE, progress=FALSE)
stopifnot(nrow(master)==308L, !anyDuplicated(master$vOTU),
  !anyNA(master$vOTU), all(nzchar(master$vOTU)), !anyDuplicated(names(master)))
rel_cols <- names(master)[startsWith(names(master), "rel_abun_")]
stopifnot(length(rel_cols)==17L,
  setequal(sub("^rel_abun_", "", rel_cols), c(expected, "H_1", "H_2")))
chosen_cols <- paste0("rel_abun_", expected)
raw_rel <- matrix(as.numeric(as.matrix(master[, chosen_cols])), nrow=308L)
colnames(raw_rel) <- expected
stopifnot(all(is.finite(raw_rel)), all(raw_rel>=0), all(colSums(raw_rel)>0))
# Normalize only a temporary copy for verification; plotted values come from the
# unchanged, already verified per-sample alpha-diversity file.
p <- sweep(raw_rel, 2, colSums(raw_rel), "/")
stopifnot(max(abs(colSums(p)-1)) <= 1e-8)
recomputed <- data.frame(sample_id=expected, Observed=colSums(p>0),
  Shannon=vegan::diversity(t(p), index="shannon"),
  Simpson_1minusD=vegan::diversity(t(p), index="simpson"))
recomputed$Pielou <- with(recomputed, ifelse(Observed>1, Shannon/log(Observed), NA_real_))

alpha <- readr::read_csv(alpha_path, show_col_types=FALSE, progress=FALSE)
mapping <- readr::read_csv(mapping_path, show_col_types=FALSE, progress=FALSE)
old_summary <- readr::read_csv(summary_path, show_col_types=FALSE, progress=FALSE)
stopifnot(nrow(alpha)==15L, !anyDuplicated(alpha$sample_id),
  setequal(alpha$sample_id, expected), nrow(mapping)==15L,
  !anyDuplicated(mapping$sample_id), setequal(mapping$sample_id, expected))
alpha <- alpha[match(expected, alpha$sample_id), ]
mapping <- mapping[match(expected, mapping$sample_id), ]
stopifnot(identical(as.character(alpha$group), sub("_[123]$", "", expected)),
  identical(as.character(alpha$group), as.character(mapping$group)),
  identical(as.character(alpha$preservation_method), as.character(mapping$preservation_method)),
  all(table(factor(alpha$group, levels=groups))==3L),
  !any(grepl("^H_", alpha$sample_id)))
stopifnot(all(is.finite(as.matrix(alpha[, metrics]))),
  all(alpha$Observed==round(alpha$Observed)), all(alpha$Shannon>=0),
  all(alpha$Simpson_1minusD>=0 & alpha$Simpson_1minusD<=1),
  all(alpha$Pielou>=0 & alpha$Pielou<=1))
audit <- bind_rows(lapply(metrics, function(m) data.frame(
  sample_id=expected, Metric=m, Existing=alpha[[m]],
  Recomputed_from_root_rel_abun=recomputed[[m]],
  absolute_difference=abs(alpha[[m]]-recomputed[[m]]))))
stopifnot(max(audit$absolute_difference) < 1e-12)
csv_write(audit, "metric_verification.csv")

long <- alpha |> pivot_longer(all_of(metrics), names_to="Metric", values_to="value")
long$group <- factor(long$group, levels=groups)
summary <- long |> group_by(Metric, group, preservation_method) |>
  summarise(n=n(), mean=mean(value), SD=sd(value), .groups="drop")
summary_check <- left_join(summary, old_summary |> select(Metric, group,
  prior_mean=mean, prior_SD=SD), by=c("Metric", "group"))
stopifnot(!anyNA(summary_check$prior_mean),
  max(abs(summary_check$mean-summary_check$prior_mean))<1e-12,
  max(abs(summary_check$SD-summary_check$prior_SD))<1e-12)
csv_write(summary_check, "mean_SD_verification.csv")

# Distinct, reproducible horizontal offsets show all three mice even when their
# y coordinates nearly coincide. These offsets do not change any observation.
set.seed(20261012)
offsets <- bind_rows(lapply(groups, function(g) data.frame(
  sample_id=paste0(g,"_",1:3), x_offset=sample(c(-.17, .08, .20)))))
long <- left_join(long, offsets, by="sample_id")
csv_write(long, "Figure2_plot_individual_data.csv")
csv_write(summary, "Figure2_plot_mean_SD.csv")

range_for <- function(m) {
  obs <- long$value[long$Metric==m]
  sm <- summary[summary$Metric==m, ]
  values <- c(obs, sm$mean-sm$SD, sm$mean+sm$SD)
  if(m=="Simpson_1minusD") values <- c(values, 1)
  rr <- range(values)
  pad <- diff(rr)*.07
  step <- switch(m, Shannon=.25, Observed=5, Simpson_1minusD=.05, Pielou=.05)
  c(floor((rr[1]-pad)/step)*step, ceiling((rr[2]+pad)/step)*step)
}
y_ranges <- setNames(lapply(metrics, range_for), metrics)
panel_spec <- bind_rows(lapply(seq_along(metrics), function(i) data.frame(
  Panel=LETTERS[(2*i-1):(2*i)], Metric=metrics[i],
  Preservation=c("Frozen", "Lyophilized"),
  ymin=y_ranges[[metrics[i]]][1], ymax=y_ranges[[metrics[i]]][2],
  sample_count=c(9L,6L), n_per_group=3L)))
csv_write(panel_spec, "Figure2_panel_specifications.csv")

make_panel <- function(m, storage, letter) {
  gg <- if(storage=="Frozen") c("F1","F2","FG") else c("L1","L2")
  dd <- long[long$Metric==m & long$preservation_method==storage, ]
  ss <- summary[summary$Metric==m & summary$preservation_method==storage, ]
  dd$x_group <- match(as.character(dd$group), gg)
  dd$x_point <- dd$x_group + dd$x_offset
  ss$x_group <- match(as.character(ss$group), gg)
  pp <- ggplot() +
    geom_violin(data=dd, aes(x=x_group, y=value, group=group, fill=group, color=group),
      alpha=.30, width=.72, trim=TRUE, scale="width", adjust=1,
      linewidth=.42, show.legend=FALSE) +
    geom_errorbar(data=ss, aes(x=x_group, ymin=mean-SD, ymax=mean+SD),
      width=.055, linewidth=.50, color="black") +
    geom_segment(data=ss, aes(x=x_group-.115, xend=x_group+.115, y=mean, yend=mean),
      linewidth=.70, color="black") +
    geom_point(data=dd, aes(x=x_point, y=value, fill=group), shape=21,
      size=2.50, stroke=.35, color="black", alpha=1, show.legend=FALSE) +
    scale_color_manual(values=palette) + scale_fill_manual(values=palette) +
    scale_x_continuous(breaks=seq_along(gg), labels=gg,
      limits=c(.45, length(gg)+.55), expand=expansion(mult=0)) +
    scale_y_continuous(limits=y_ranges[[m]], expand=expansion(mult=0),
      breaks=function(z) pretty(z, n=4)) +
    labs(title=paste(storage, "preservation"), subtitle="n = 3 mice per group",
      x=NULL, y=metric_labels[[m]], tag=letter) +
    theme_classic(base_size=10, base_family="Arial") +
    theme(plot.title=element_text(size=11, face="bold", color="black", hjust=0),
      plot.subtitle=element_text(size=8.5, color="#454545", margin=margin(b=5)),
      axis.text=element_text(size=9.5, color="black"),
      axis.title.y=element_text(size=10, color="black", margin=margin(r=7)),
      axis.line=element_line(color="black", linewidth=.4),
      axis.ticks=element_line(color="black", linewidth=.4),
      panel.grid=element_blank(), legend.position="none",
      plot.tag=element_text(size=12, face="bold", color="black", hjust=0, vjust=1),
      plot.tag.position="topleft", plot.tag.location="margin",
      plot.margin=margin(8,10,7,10),
      plot.background=element_rect(fill="white", color=NA),
      panel.background=element_rect(fill="white", color=NA))
  if(m=="Simpson_1minusD") {
    # Reference line is drawn behind the violin, observations, and summaries.
    ref <- geom_hline(yintercept=1, color="#888888", linetype="dashed", linewidth=.4)
    pp$layers <- c(list(ref), pp$layers)
  }
  built <- ggplot_build(pp)
  point_layer <- if(m=="Simpson_1minusD") 5L else 4L
  stopifnot(nrow(built$data[[point_layer]])==nrow(dd),
    !anyNA(built$data[[point_layer]]$y),
    max(abs(sort(built$data[[point_layer]]$y)-sort(dd$value)))<1e-12)
  attr(pp,"audit_data") <- dd
  pp
}
panels <- lapply(seq_len(8), function(i) make_panel(panel_spec$Metric[i],
  panel_spec$Preservation[i], panel_spec$Panel[i]))
# Set the annotation theme globally while rendering. This avoids the legacy
# patchwork 1.3.0 modifyList() conversion of ggplot2 4.x S7 annotation themes.
# Each panel keeps its own explicit, left-aligned theme above.
old_theme <- theme_set(theme_classic(base_family="Arial") +
  theme(plot.title=element_text(family="Arial",size=15,face="bold",hjust=.5,
    color="black",margin=margin(b=8)),
    plot.background=element_rect(fill="white",color=NA)))
annotation <- plot_annotation(title="Overall viral community alpha diversity")
full_figure <- wrap_plots(panels, ncol=2, byrow=TRUE) + annotation
shannon_figure <- wrap_plots(panels[1:2], ncol=2, byrow=TRUE) + annotation
# The main-text version uses the exact same two ggplot objects and their data.
stopifnot(identical(attr(panels[[1]],"audit_data")$value,
  long$value[long$Metric=="Shannon" & long$preservation_method=="Frozen"]),
  identical(attr(panels[[2]],"audit_data")$value,
  long$value[long$Metric=="Shannon" & long$preservation_method=="Lyophilized"]))

save_figure <- function(figure, stem, width, height) {
  ggsave(file.path(out,paste0(stem,".pdf")), figure,
    width=width, height=height, units="in", device=cairo_pdf,
    family="Arial", bg="white")
  ggsave(file.path(out,paste0(stem,".png")), figure,
    width=width, height=height, units="in", device=ragg::agg_png,
    dpi=600, bg="white", limitsize=FALSE)
}
save_figure(full_figure, "Figure2_alpha_diversity_8panels", 7.8, 10.6)
save_figure(shannon_figure, "Figure2_main_Shannon_only", 7.8, 3.85)
theme_set(old_theme)

legend_full <- paste0("**Figure 2. Overall viral community alpha diversity.** ",
  "Alpha diversity was calculated from the complete relative abundance matrix of 308 non-redundant viral operational taxonomic units (vOTUs), normalized within each sample. ",
  "Panels show Shannon diversity calculated with natural logarithms (A, B), observed vOTU richness (C, D), Simpson diversity (1\u2212D; E, F), and Pielou evenness (G, H). ",
  "The left column shows frozen preservation groups (F1, F2, and FG), and the right column shows lyophilized preservation groups (L1 and L2). ",
  "Each point represents one recipient mouse (n = 3 per group; 15 mice in total). H_1 and H_2 are technical references from the same human donor and are excluded. ",
  "Lightly shaded violins provide a smoothed visual aid to the observed distributions; with n = 3, their shapes should not be interpreted as reliable estimates of population density. ",
  "Violin densities are trimmed to the observed range in each group. Black horizontal lines and error bars indicate the arithmetic mean and mean \u00b1 sample standard deviation, respectively. ",
  "For each metric, the two columns use identical y-axis limits. The dashed gray line in the Simpson panels marks 1; individual Simpson values lie within 0\u20131, whereas mean \u00b1 SD intervals are displayed without truncation and can extend beyond this range. ",
  "No significance stars, P-value brackets, or comparison lines are shown. Existing statistical results are unchanged; cage, batch, and pairing information remain unconfirmed. ",
  "These metrics describe overall viral community alpha diversity and do not establish donor transmission, bacterial abundance, or metabolite levels. Higher alpha diversity does not by itself indicate greater recovery of donor-reference phages.")
legend_main <- paste0("**Figure 2, main-text version. Shannon diversity of the overall viral community.** ",
  "Shannon diversity (natural logarithms) is shown for frozen preservation groups (A: F1, F2, and FG) and lyophilized preservation groups (B: L1 and L2). ",
  "Values and plotting data are identical to panels A and B of the eight-panel figure and were obtained from all 308 non-redundant vOTUs. ",
  "Shaded violins are descriptive visual aids only, individual points show recipient mice (n = 3 per group), and black horizontal lines and error bars indicate mean \u00b1 sample SD. ",
  "Both panels share the same y-axis limits. H technical references are excluded. No significance annotations are displayed, and existing statistical results are unchanged. ",
  "These metrics describe overall viral community alpha diversity and do not establish donor transmission, bacterial abundance, or metabolite levels.")
writeLines(c("# Figure 2 legend", "", legend_full, "", "# Shannon-only version legend",
  "", legend_main), file.path(out,"figure_legend_Figure2.md"), useBytes=TRUE)

notes <- c("# Figure 2 final plotting notes", "",
  "Shannon is placed in the first row because it is the primary alpha-diversity outcome; observed richness, Simpson diversity, and Pielou evenness provide complementary descriptions.", "",
  "Each group shows a lightly shaded violin (alpha = 0.30), all three unchanged mouse observations, a black mean line, and black mean ± sample SD error bars. Sample SD uses the n−1 denominator. Violins use ggplot2 geom_violin, scale = width, adjust = 1, and trim = TRUE. Their smoothed shapes are illustrative at n = 3; interpretation should prioritize the individual observations, mean, and dispersion.", "",
  "The same metric has exactly the same y-axis limits in the frozen and lyophilized panels, computed from all observations and untruncated mean ± SD endpoints. Simpson observations are within 0–1; the SD interval can exceed 1. A gray dashed line marks y = 1.", "",
  "No significance stars, P-value brackets, or comparison lines were added. The task contained conflicting statements about stars; the explicit overall prohibition was followed. This task changes artwork only and does not recalculate or replace the existing inferential tests. Cage, batch, and pairing information remain unknown.", "",
  paste0("Input: ",master_path,"; MD5: ",selected_md5,". Only the rel_abun_* columns for 15 recipients were used for root-data verification; H_1 and H_2 were excluded from all panels."), "",
  "Plotted values were read from 01_alpha_diversity_per_sample.csv. Four metrics were independently recomputed in memory from the root file solely to check consistency, without writing or replacing an abundance matrix. Per-sample values and group mean/SD agree with the existing verified results to < 1e−12.", "",
  "Panel order: A/B Shannon; C/D Observed; E/F Simpson; G/H Pielou. All 15 samples appear once for each metric (60 plotted observations total); the Shannon-only version reuses the same panel objects and 15 observations.", "",
  "Arial is used throughout. The eight-panel figure is 7.8 × 10.6 inches (4680 × 6360 px at 600 dpi); the Shannon-only figure is 7.8 × 3.85 inches (4680 × 2310 px at 600 dpi). PDFs use Cairo vector output; PNGs use ragg at 600 dpi.", "",
  "The fixed seed is 20261012. Three separated horizontal offsets are permuted within each group, preventing coincident y values from hiding mice; y values are never jittered. The palette is unchanged: F1 #4C8CA8, F2 #D49A55, FG #579D86, L1 #899AC3, L2 #B98090.", "",
  "Run: Rscript make_Figure2_alpha_diversity_final.R (R 4.4.1). The script produces both PDF/PNG versions, the Markdown legend, plotting notes, and numeric audit files. The companion Python helper in qa/Figure2_final exports the identical legend text to DOCX.")
writeLines(notes, file.path(out,"Figure2_plot_notes.md"), useBytes=TRUE)
python_runtime <- "C:/Users/xue22/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
docx_helper <- file.path(qa,"make_legend_docx.py")
stopifnot(file.exists(python_runtime),file.exists(docx_helper))
docx_status <- system2(python_runtime,shQuote(docx_helper))
stopifnot(docx_status==0L,file.exists(file.path(out,"figure_legend_Figure2.docx")))

hash_after <- tools::md5sum(protected)
integrity <- data.frame(Path=protected, MD5_before=unname(hash_before),
  MD5_after=unname(hash_after), Unchanged=unname(hash_before)==unname(hash_after))
stopifnot(all(integrity$Unchanged))
csv_write(integrity,"source_and_primary_integrity.csv")
csv_write(data.frame(sample_id=alpha$sample_id, group=as.character(alpha$group),
  preservation_method=alpha$preservation_method, Included_in_figure=TRUE,
  Independence_confirmed=mapping$independence_confirmed), "sample_mapping_verified.csv")
csv_write(data.frame(Sample=expected, relative_columns=chosen_cols,
  original_sum=colSums(raw_rel), verification_normalized_sum=colSums(p)),
  "input_column_verification.csv")
checks <- list(R_version=as.character(getRversion()), catalog_size=nrow(master),
  samples=nrow(alpha), groups=groups, n_per_group=as.list(table(alpha$group)),
  H_excluded=TRUE, only_rel_abun_columns=TRUE,
  maximum_metric_difference=max(audit$absolute_difference),
  maximum_mean_difference=max(abs(summary_check$mean-summary_check$prior_mean)),
  maximum_SD_difference=max(abs(summary_check$SD-summary_check$prior_SD)),
  shared_y_ranges=y_ranges, main_and_full_Shannon_identical=TRUE,
  significance_annotations="none", violin_n=3L, trim=TRUE,
  protected_original_files=length(protected), all_original_files_unchanged=TRUE)
write_json(checks,file.path(qa,"numeric_validation.json"),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(qa,"sessionInfo_Figure2.txt"))
cat("Figure 2 complete: 308 vOTUs, 15 recipients, four unchanged metrics; originals preserved.\n")
