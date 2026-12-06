# ================================================================
# Figure 3 | Stratified frozen vs lyophilized (A-C)
# R 4.4.1 | existing verified tables only | no tests are rerun
#
# IMPORTANT
#   1. Audited local copy: actual R execution and visual QA are recorded.
#   2. Read actual TSV headers and set MAP below if a field is ambiguous.
#   3. All historical numeric results are QC checks, NOT plotting inputs.
#   4. The Figure 3B relative-abundance panel has been intentionally REMOVED.
#   5. No Family taxonomy table is used (avoids root/S3/S4 mixing).
# ================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

ROOT <- "G:/2026_ME/codex_result2"
invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
stopifnot(as.character(getRversion()) == "4.4.1")
options(digits=17)
OUT <- file.path(ROOT, "Figure3_Hreference_final", "Figure3_stratified_20261013")
INPUT <- list(
  samples = file.path(ROOT, "donor_votu_retention_results", "donor_retention_per_sample.tsv"),
  groups = file.path(ROOT, "donor_votu_retention_results", "donor_retention_group_summary.tsv"),
  overlap = file.path(ROOT, "viral_family_H_overlap_results", "H_recipient_overlap_overall.tsv"),
  patterns = file.path(ROOT, "viral_family_H_overlap_results", "H_reference_intersection_pattern_summary.tsv"),
  reference = file.path(ROOT, "donor_votu_retention_results", "H_donor_reference_votus.tsv"),
  kw = file.path(ROOT, "donor_votu_retention_results", "donor_retention_kruskal_wallis.tsv"),
  dunn = file.path(ROOT, "donor_votu_retention_results", "donor_retention_dunn.tsv")
)
OLD_UPSET_CORRECTED <- file.path(ROOT, "donor_reference_shared_results_20261012",
                                   "figures", "H_reference_UpSet_corrected.png")

# For files with unanticipated real headers, Codex should INSPECT the
# printed column names and fill ONLY the corresponding map entries.
# Values are exact column names in existing TSV files; NULL=auto-detect.
MAP <- list(
  sample_id = "sample_id",
  sample_group = "group",
  detected_count = "shared_H_donor_votu_count",
  detection_percent = "donor_votu_retention_percent",
  group_group = "group",
  core_count = "group_persistent_H_donor_votu_count_all_3_replicates",
  group_n = "n_recipient_samples",
  detected_mean = "mean_sample_shared_H_donor_votu_count",
  detected_sd = "sd_sample_shared_H_donor_votu_count",
  detection_percent_mean = "mean_sample_donor_retention_percent",
  detection_percent_sd = "sd_sample_donor_retention_percent",
  overlap_group = "recipient_group",
  union_shared_count = "shared_votus",
  jaccard = "jaccard_index",
  pattern = "recipient_intersection_pattern",
  pattern_count = "total_votus"
)

GROUPS <- c("F1", "F2", "FG", "L1", "L2")
COLORS <- c(F1="#287E78", F2="#C58A48", FG="#7467A7",
            L1="#BE6B86", L2="#708F61")
N_REFERENCE <- 131L
EXPECTED_UNION <- c(F1=80L, F2=76L, FG=70L, L1=68L, L2=73L)
EXPECTED_CORE  <- c(F1=67L, F2=61L, FG=65L, L1=57L, L2=65L)
EXPECTED_DETECT_MEAN <- c(F1=72, F2=69, FG=67.3333333333,
                          L1=61.3333333333, L2=67.6666666667)


missing_files <- unlist(INPUT)[!file.exists(unlist(INPUT))]
if (length(missing_files)) {
  stop("These verified input files do not exist:\n", paste(missing_files, collapse="\n"),
       "\nDo NOT invent substitutes; inspect the existing output locations.")
}
if (!file.exists(OLD_UPSET_CORRECTED)) {
  warning("Corrected Oct-12 UpSet comparison image not found. ",
          "Check its location before approving publication artwork.")
}
source_paths <- unlist(INPUT, use.names=TRUE)
source_md5_before <- unname(tools::md5sum(source_paths))

read_tsv_strict <- function(path) {
  readr::read_tsv(path, show_col_types=FALSE, progress=FALSE,
                  name_repair="minimal")
}
raw <- lapply(INPUT, read_tsv_strict)
if (nrow(raw$reference) != N_REFERENCE || anyDuplicated(raw$reference$vOTU) || anyNA(raw$reference$vOTU)) {
  stop("H-reference TSV is not 131 rows; inspect whether the correct reference file was selected")
}

normalize <- function(x) {
  tolower(gsub("(^_+|_+$)", "", gsub("[^A-Za-z0-9]+", "_", x)))
}
choose <- function(data, field, explicit=NULL, candidates=character(0),
                   regex=NULL, optional=FALSE) {
  nm <- names(data)
  if (!is.null(explicit)) {
    if (!explicit %in% nm) stop(field, ": manually specified field is absent: ", explicit)
    return(explicit)
  }
  keys <- normalize(nm)
  direct <- unique(which(keys %in% normalize(candidates)))
  if (length(direct) == 1L) return(nm[direct])
  if (length(direct) > 1L) {
    stop("Ambiguous ",field, " columns: ", paste(nm[direct],collapse=", "),
         ". Specify MAP$... explicitly after checking source tables.")
  }
  if (!is.null(regex)) {
    guess <- grep(regex, keys, perl=TRUE)
    if (length(guess) == 1L) return(nm[guess])
    if (length(guess) > 1L) {
      stop("Ambiguous ", field, " columns by pattern: ",
           paste(nm[guess], collapse=", "), ". Set MAP explicitly.")
    }
  }
  if (optional) return(NULL)
  stop("Cannot resolve field: ", field,
       "\nAvailable headers: ", paste(nm,collapse=" | "),
       "\nInspect actual TSV and set MAP for this field; do not guess.")
}
num <- function(x, what) {
  z <- if(is.numeric(x)) x else suppressWarnings(as.numeric(gsub("%", "", trimws(as.character(x)), fixed=TRUE)))
  if (anyNA(z) || any(!is.finite(z))) stop(what, ": missing/non-numeric values encountered")
  z
}
canon_group <- function(x) toupper(trimws(as.character(x)))

# ----------------------------------------------------------------
# A: preserve all 15 real individual observations
# ----------------------------------------------------------------
ss <- raw$samples
sample_col <- choose(ss, "sample ID", MAP$sample_id,
                     c("sample", "sample_id", "sampleid", "mouse_id", "mouse",
                       "recipient_id", "recipient", "sample_name"))
group_col <- choose(ss, "sample group", MAP$sample_group,
                    c("group", "treatment", "treatment_group", "group_id"),
                    optional=TRUE)
detect_col <- choose(ss, "H-reference detected vOTU count", MAP$detected_count,
                     c("h_reference_detected_votu_count", "h_reference_votu_count",
                       "h_reference_detected_count", "donor_reference_detected_count",
                       "donor_reference_votu_count", "donor_votu_richness",
                       "retained_h_votus", "retained_votu_count",
                       "n_h_reference_detected", "n_donor_votus",
                       "h_shared_votus", "donor_votu_count"),
                     regex="(h_ref|h_reference|donor_reference|donor).*?(detected|retained|shared|recovered|richness).*?(votu|count|number|^n$)|^(retained|shared)_.*votu.*(n|count)$")
ids <- gsub("-", "_", trimws(as.character(ss[[sample_col]])), fixed=TRUE)
ids <- toupper(ids)
expected_ids <- unlist(lapply(GROUPS, function(g) paste0(g,"_",1:3)), use.names=FALSE)
if (length(ids) != 15L || anyDuplicated(ids) || !setequal(ids, expected_ids)) {
  stop("Expect exactly 15 unique mouse IDs: ", paste(expected_ids,collapse=", "),
       ". Observed: ",paste(ids,collapse=", "))
}
group_from_id <- sub("_[0-9]+$", "", ids)
if (!is.null(group_col)) {
  from_file <- canon_group(ss[[group_col]])
  if (!identical(from_file, group_from_id)) {
    stop("Sample ID and group field conflict; investigate mapping before plotting")
  }
}
detect_n <- num(ss[[detect_col]], "Detected H-reference member count")
if (any(detect_n < 0 | detect_n > N_REFERENCE) || any(abs(detect_n-round(detect_n)) > 1e-8)) {
  stop("Detected vOTU counts must be integers in 0..131")
}
plot_sample <- tibble::tibble(sample_id=ids, group=group_from_id,
  detect_n=as.integer(round(detect_n)),
  detect_pct=num(ss[[MAP$detection_percent]],"Existing H-reference detection percent")) %>%
  mutate(group=factor(group,levels=GROUPS)) %>%
  arrange(group,sample_id) %>% group_by(group) %>%
  mutate(point_dx=c(-0.16, 0, 0.16)) %>% ungroup()
if (nrow(plot_sample)!=15 || any(table(plot_sample$group)!=3)) stop("Recipient replication QC failed")

# Reuse verified mean and sample SD fields; no new metrics or statistical tests.
gs_existing <- raw$groups
required_summary <- unlist(MAP[c("group_group","group_n","detected_mean","detected_sd",
  "detection_percent_mean","detection_percent_sd")])
if(!all(required_summary %in% names(gs_existing))) stop("Mapped group summary fields missing")
group_individual <- tibble::tibble(
  group=factor(canon_group(gs_existing[[MAP$group_group]]),levels=GROUPS),
  n=num(gs_existing[[MAP$group_n]],"Existing sample n"),
  detect_mean=num(gs_existing[[MAP$detected_mean]],"Existing detection-count mean"),
  detect_sd=num(gs_existing[[MAP$detected_sd]],"Existing detection-count SD"),
  detect_pct_mean=num(gs_existing[[MAP$detection_percent_mean]],"Existing detection-percent mean"),
  detect_pct_sd=num(gs_existing[[MAP$detection_percent_sd]],"Existing detection-percent SD")
) %>% arrange(group)
if(nrow(group_individual)!=5L || anyNA(group_individual) || anyDuplicated(group_individual$group) ||
   any(group_individual$n!=3)) stop("Existing summaries must be five unique groups with n=3")
observed_detect <- setNames(group_individual$detect_mean,as.character(group_individual$group))
if (any(abs(observed_detect[GROUPS]-EXPECTED_DETECT_MEAN[GROUPS])>0.015)) {
  stop("Individual H-reference detection counts fail the previously verified group means")
}


# ----------------------------------------------------------------
# C: join existing group-level set summaries by GROUP label
# ----------------------------------------------------------------
gs <- raw$groups
ov <- raw$overlap
gs_group <- choose(gs,"group summary group", MAP$group_group,
                   c("group","treatment_group","treatment"))
core_col <- choose(gs,"group core", MAP$core_count,
  c("group_core","group_core_n","group_core_count","core_n",
    "core_count","core_h_reference_votus","h_reference_group_core_n",
    "n_core_reference_votus","n_core_votus","core_votus_3of3",
    "core_recovered_votu_n","shared_all_three"),
  regex="(core|all_three|all_3|3_of_3|3of3).*?(n|count|votu|number)|^(n|count)_.*core")
ov_group <- choose(ov,"overlap group", MAP$overlap_group,
                   c("group","treatment_group","treatment"))
shared_col <- choose(ov,"H-reference intersection with full group union", MAP$union_shared_count,
  c("shared_votus","shared_votu_count","shared_votu_n","overlap_n",
    "h_reference_group_union_shared","h_reference_overlap_n",
    "intersection_n","shared_h_reference_votus","h_shared_votu_count",
    "h_group_union_intersection_count","h_group_union_shared_votus"),
  regex="(overlap|shared|intersect).*?(votu|count|number|^n$)|^(n|count)_.*(overlap|shared|intersect)")
jaccard_col <- choose(ov,"H-reference vs COMPLETE group-union Jaccard", MAP$jaccard,
  c("jaccard","jaccard_index","jaccard_similarity","jaccard_similarity_index"),
  regex="jaccard")
core_tab <- tibble::tibble(group=canon_group(gs[[gs_group]]),
                          core_n=num(gs[[core_col]],"Group core"))
overlap_tab <- tibble::tibble(group=canon_group(ov[[ov_group]]),
  union_shared_n=num(ov[[shared_col]],"H/group-union overlap"),
  jaccard=num(ov[[jaccard_col]],"H/group-union Jaccard"))
if (anyDuplicated(core_tab$group) || anyDuplicated(overlap_tab$group)) stop("Duplicate group rows in group-level input")
core_tab <- filter(core_tab,group %in% GROUPS)
overlap_tab <- filter(overlap_tab,group %in% GROUPS)
plot_group <- group_individual %>% mutate(group=as.character(group)) %>%
  left_join(core_tab,by="group") %>% left_join(overlap_tab,by="group") %>%
  mutate(group=factor(group,levels=GROUPS)) %>% arrange(group)
if (anyNA(plot_group$core_n) || anyNA(plot_group$union_shared_n) || anyNA(plot_group$jaccard)) {
  stop("Incomplete group-level join: check Group names and mapping")
}
if (any(abs(plot_group$core_n-EXPECTED_CORE[GROUPS])>1e-8) ||
    any(abs(plot_group$union_shared_n-EXPECTED_UNION[GROUPS])>1e-8)) {
  stop("Group union/core values disagree with audited values. Do not plot until resolved.")
}
if (any(plot_group$core_n > plot_group$union_shared_n) ||
    any(plot_group$jaccard < 0 | plot_group$jaccard > 1)) stop("Invalid set relation")

# ----------------------------------------------------------------
# D: build correctly aligned VECTOR UpSet directly from the verified
# 17 mutually exclusive patterns, not from flawed historical PNG.
# ----------------------------------------------------------------
pt <- raw$patterns
p_count_col <- choose(pt,"UpSet pattern frequency", MAP$pattern_count,
    c("count","n","n_votus","votu_count","intersection_size",
      "intersection_n","frequency","freq","size"),
    regex="(^n$|^count$|frequency|intersection.*(n|count|size)|votu.*count)")
p_counts <- num(pt[[p_count_col]],"UpSet intersection count")
if (any(p_counts < 0 | abs(p_counts-round(p_counts))>1e-8)) stop("Non-integer/negative UpSet counts")
# First preference: five explicit Boolean/0-3 membership columns.
norm_headers <- normalize(names(pt))
flag_cols <- lapply(GROUPS,function(g) {
  k <- tolower(g)
  cands <- c(k, paste0("detected_",k),paste0(k,"_detected"),
             paste0("present_",k),paste0(k,"_present"),paste0("group_",k))
  hits <- which(norm_headers %in% cands)
  if (length(hits)==1L) names(pt)[hits] else NA_character_
})
flag_cols <- unlist(flag_cols,use.names=FALSE)
if (all(!is.na(flag_cols))) {
  to_presence <- function(v) {
    s <- toupper(trimws(as.character(v)))
    z <- suppressWarnings(as.numeric(s))
    if (all(!is.na(z))) {
      if (any(z < 0 | z > 3 | abs(z-round(z))>1e-8))
        stop("UpSet group-membership fields must be 0/1 or 0..3 detected mice")
      return(z > 0)
    }
    if (!all(s %in% c("TRUE","FALSE","T","F","YES","NO","Y","N")))
      stop("Unrecognized UpSet membership entry")
    s %in% c("TRUE","T","YES","Y")
  }
  membership <- do.call(cbind,lapply(flag_cols,function(x) to_presence(pt[[x]])))
  colnames(membership) <- GROUPS
} else {
  p_col <- choose(pt,"UpSet named pattern", MAP$pattern,
                  c("pattern","intersection","combination","group_combination",
                    "set_combination","sets","group_pattern"),
                  regex="(pattern|combination|intersection|sets)")
  parse_one <- function(x) {
    y <- toupper(trimws(as.character(x)))
    if (grepl("^(NONE|NO GROUP|NO GROUPS|NOT DETECTED|UNDETECTED|EMPTY|0)$",y))
      return(setNames(rep(FALSE,5),GROUPS))
    if (grepl("^(ALL|ALL FIVE|ALL 5|5 GROUPS|FIVE GROUPS)$",y))
      return(setNames(rep(TRUE,5),GROUPS))
    tokens <- strsplit(gsub("[^A-Z0-9]+"," ",y)," +")[[1]]
    selected <- intersect(tokens,GROUPS)
    if (!length(selected)) stop("Cannot understand UpSet pattern: ",x)
    setNames(GROUPS %in% selected,GROUPS)
  }
  membership <- t(vapply(pt[[p_col]],parse_one,logical(5)))
  colnames(membership) <- GROUPS
}
pattern_keys <- apply(1L*membership,1,paste0,collapse="")
if (anyDuplicated(pattern_keys)) stop("Duplicate UpSet membership patterns; summary must be EXCLUSIVE")
if (nrow(pt) != 17L || sum(p_counts) != N_REFERENCE) {
  stop("Expected 17 exclusive patterns summing to 131 vOTUs")
}
none_flag <- rowSums(membership)==0
all_flag <- rowSums(membership)==5
if (sum(p_counts[none_flag]) != 37 || sum(p_counts[all_flag]) != 59) {
  stop("UpSet all-five/none counts must be 59 and 37 respectively")
}
for (g in GROUPS) {
  n_g <- sum(p_counts[membership[,g]])
  if (n_g != EXPECTED_UNION[[g]]) {
    stop("UpSet membership total for ", g, " = ", n_g,
         ", inconsistent with group union overlap = ",EXPECTED_UNION[[g]])
  }
}
plot_patterns <- tibble::tibble(count=as.integer(p_counts),
                                key=pattern_keys, nsets=rowSums(membership),
                                kind=ifelse(all_flag,"allfive",ifelse(none_flag,"none","other")))
plot_patterns <- bind_cols(plot_patterns,as_tibble(membership)) %>%
  arrange(factor(kind,levels=c("allfive","other","none")),desc(count),desc(nsets),key) %>%
  mutate(x=row_number())
# An index shared across bars, connecting lines and dots prevents UpSet drift.
mat_sorted <- as.matrix(plot_patterns[,GROUPS,drop=FALSE])
long_membership <- tibble::tibble(
  x=rep(plot_patterns$x,each=length(GROUPS)),
  group=rep(GROUPS,times=nrow(plot_patterns)),
  active=as.vector(t(mat_sorted))) %>%
  mutate(y=unname(setNames(c(-9,-17,-25,-33,-41),GROUPS)[group]))
segments <- long_membership %>% filter(active) %>% group_by(x) %>%
  summarise(ymin=min(y),ymax=max(y),n=dplyr::n(),.groups="drop") %>% filter(n>1)

# ----------------------------------------------------------------
# Figure building
# ----------------------------------------------------------------

# ----------------------------------------------------------------
# Figure building: A detection split into Frozen vs Lyophilized;
# B group-union/core split in exactly the same way; C unified UpSet.
# ----------------------------------------------------------------
BASE_FONT <- "Arial" # Windows Arial; Codex: verify embedded font in PDF
AXIS_INK <- "#303A44"
GRID_INK <- "#E5EAEE"
STRIP_BG <- "#F0F3F4"
PRES_LEVELS <- c("Frozen", "Lyophilized")

# Importantly, split FACETS are visual grouping only, not an inferential model.
add_preservation <- function(x) {
  s <- as.character(x)
  factor(ifelse(s %in% c("F1","F2","FG"),"Frozen","Lyophilized"),
         levels=PRES_LEVELS)
}
plot_sample <- plot_sample %>% mutate(
  preservation=add_preservation(group),
  x=match(as.character(group),GROUPS),
  point_x=x+point_dx)
plot_group <- plot_group %>% mutate(
  preservation=add_preservation(group),
  x=match(as.character(group),GROUPS))

publication_theme <- theme_classic(base_family=BASE_FONT,base_size=11) +
  theme(
    plot.background=element_rect(fill="white",colour=NA),
    panel.background=element_rect(fill="white",colour=NA),
    panel.grid.major.y=element_line(colour=GRID_INK,linewidth=0.25),
    panel.grid.major.x=element_blank(),
    plot.title=element_text(face="bold",size=12,colour="#1E2B33",margin=margin(b=8)),
    plot.subtitle=element_text(size=9,colour="#57646E"),
    axis.title=element_text(size=10.4,colour=AXIS_INK),
    axis.text=element_text(colour=AXIS_INK,size=9.4),
    axis.line=element_line(colour=AXIS_INK,linewidth=0.43),
    axis.ticks=element_line(colour=AXIS_INK,linewidth=0.4),
    strip.background=element_rect(fill=STRIP_BG,colour=NA),
    strip.text=element_text(face="bold",size=10.4,colour=AXIS_INK,margin=margin(t=6,b=6)),
    panel.spacing.x=grid::unit(0.7,"lines"),
    legend.position="none",
    plot.tag=element_text(face="bold",size=16,family=BASE_FONT,colour=AXIS_INK),
    plot.tag.position="topleft",
    plot.margin=margin(t=10,r=10,b=8,l=8))

# The x axis values are numeric for deterministic horizontal offsets;
# free_x/space=free_x creates 3-group and 2-group facets of 3:2 width.
x_scale <- scale_x_continuous(
  breaks=seq_along(GROUPS), labels=GROUPS,
  expand=expansion(mult=0,add=0))
# Invisible boundary geometry sets exactly three and two equal group slots.
# It is scale geometry, never an extra biological observation.
facet_limits <- tibble::tibble(
  preservation=factor(c("Frozen","Frozen","Lyophilized","Lyophilized"),levels=PRES_LEVELS),
  boundary_x=c(0.5,3.5,3.5,5.5))

# ----------------------------------------------------------------
# Panel A: 131-reference fixed denominator, 15 real mouse values.
# ----------------------------------------------------------------
pA <- ggplot() +
  geom_blank(data=facet_limits,aes(x=boundary_x,y=0),inherit.aes=FALSE) +
  geom_errorbar(
    data=plot_group,
    aes(x=x,ymin=detect_pct_mean-detect_pct_sd,
        ymax=detect_pct_mean+detect_pct_sd),
    width=0.18,linewidth=0.68,color=AXIS_INK) +
  geom_segment(data=plot_group,aes(x=x-0.21,xend=x+0.21,
               y=detect_pct_mean,yend=detect_pct_mean),linewidth=0.8,colour=AXIS_INK) +
  geom_point(
    data=plot_sample,
    aes(x=point_x,y=detect_pct,fill=group),
    shape=21,size=3.25,stroke=0.42,colour="white") +
  facet_grid(. ~ preservation,scales="free_x",space="free_x",drop=TRUE) +
  scale_fill_manual(values=COLORS,guide="none") + x_scale +
  scale_y_continuous(limits=c(0,70),breaks=seq(0,70,10),
                     expand=expansion(mult=c(0,0))) +
  labs(title="Donor-reference vOTU detection",tag="A",
       x=NULL,y="Detected H-reference vOTUs (%)") +
  publication_theme

# ----------------------------------------------------------------
# Panel B: per-group SET COUNTS, one union/core pair per treatment.
# Never use n=3, SD, or tests for union/core summaries.
# ----------------------------------------------------------------
pB_long <- plot_group %>%
  select(group,preservation,x,union_shared_n,core_n) %>%
  pivot_longer(cols=c(union_shared_n,core_n),
               names_to="metric",values_to="n_votus") %>%
  mutate(metric=factor(metric,levels=c("union_shared_n","core_n"),
                labels=c("Shared with H (>=1/3)","Core (3/3)")),
         x_dodge=x+ifelse(metric=="Shared with H (>=1/3)",-0.18,0.18))

pB <- ggplot(pB_long,aes(x=x_dodge,y=n_votus,fill=group,alpha=metric)) +
  geom_blank(data=facet_limits,aes(x=boundary_x,y=0),inherit.aes=FALSE) +
  geom_col(width=0.31,colour="#50606A",linewidth=0.17) +
  geom_text(aes(label=as.integer(n_votus)),vjust=-0.38,size=3.25,
            colour=AXIS_INK,alpha=1,show.legend=FALSE) +
  facet_grid(. ~ preservation,scales="free_x",space="free_x",drop=TRUE) +
  scale_fill_manual(values=COLORS,guide="none") +
  scale_alpha_manual(
    values=c("Shared with H (>=1/3)"=0.96,"Core (3/3)"=0.38),
    breaks=c("Shared with H (>=1/3)","Core (3/3)"),name=NULL,
    guide=guide_legend(override.aes=list(fill="#647988",colour=NA))) +
  x_scale +
  scale_y_continuous(limits=c(0,94),breaks=seq(0,90,20),
                     expand=expansion(mult=c(0,0))) +
  labs(title="Group coverage and cross-recipient consistency",tag="B",
       x=NULL,y="Number of H-reference vOTUs") +
  publication_theme +
  theme(panel.grid.major.y=element_line(colour=GRID_INK,linewidth=0.23),
        legend.position="bottom",legend.direction="horizontal",
        legend.text=element_text(size=8.6),
        legend.key.height=grid::unit(0.34,"cm"),
        legend.key.width=grid::unit(0.46,"cm"),
        legend.margin=margin(t=0,b=0),
        legend.box.margin=margin(t=-1))

# ----------------------------------------------------------------
# Panel C: 17 EXCLUSIVE group-union patterns from a verified input.
# Shared numeric x positions for bars, group dots, and connectors.
# The 'None' pattern must have NO active dots (n=37).
# ----------------------------------------------------------------
# `plot_patterns`, `long_membership` and `segments` were constructed
# above from the checked existing 17-row TSV, NOT recomputed from reads.
max_count <- max(plot_patterns$count)
if (nrow(plot_patterns)!=17 || max_count!=59 ||
    any(plot_patterns$count<1) ||
    sum(plot_patterns$count[plot_patterns$kind=="none"])!=37) {
  stop("Unexpected UpSet 17-pattern count distribution; stop before drawing")
}

# Draw lighter background for the two lyophilized membership rows.
pC <- ggplot() +
  annotate("rect",xmin=0.5,xmax=17.5,ymin=-45.5,ymax=-29.5,
           fill="#F0F3F3",alpha=0.65) +
  geom_col(data=filter(plot_patterns,kind=="allfive"),
           aes(x=x,y=count),fill="#476D6D",width=0.70) +
  geom_col(data=filter(plot_patterns,kind=="other"),
           aes(x=x,y=count),fill="#8398AA",width=0.70) +
  geom_col(data=filter(plot_patterns,kind=="none"),
           aes(x=x,y=count),fill="#BCC6CC",width=0.70) +
  geom_text(data=plot_patterns,aes(x=x,y=count,label=count),
            colour=AXIS_INK,size=3.2,vjust=-0.45) +
  geom_hline(yintercept=0,colour=AXIS_INK,linewidth=0.5) +
  geom_hline(yintercept=-29.2,colour="#D0D9DE",linewidth=0.35) +
  geom_segment(data=segments,
               aes(x=x,xend=x,y=ymin,yend=ymax),
               linewidth=0.57,color="#54616C") +
  geom_point(data=filter(long_membership,!active),
             aes(x=x,y=y),shape=21,fill="white",
             colour="#C8D2D9",stroke=0.57,size=2.52) +
  geom_point(data=filter(long_membership,active),
             aes(x=x,y=y,fill=group),shape=21,
             colour="white",stroke=0.43,size=3.05) +
  scale_fill_manual(values=COLORS,guide="none") +
  scale_x_continuous(
    breaks=plot_patterns$x[plot_patterns$kind!="other"],
    labels=ifelse(plot_patterns$kind[plot_patterns$kind!="other"]=="allfive",
                  "All five","None"),
    limits=c(0.4,17.6),expand=expansion(mult=0)) +
  scale_y_continuous(
    breaks=c(-41,-33,-25,-17,-9,0,20,40,60),
    labels=c("L2","L1","FG","F2","F1","0","20","40","60"),
    limits=c(-47,max(72,max_count+9)),
    expand=expansion(mult=0)) +
  labs(title="Shared H-reference vOTUs across all five groups",tag="C",
       x=NULL,y="Intersection size / group membership") +
  publication_theme +
  theme(panel.grid=element_blank(),
        axis.ticks.x=element_blank(),
        plot.margin=margin(t=8,r=13,b=7,l=10))

# Layout: A/B side-by-side, C extends across entire bottom.
combined <- ((pA | pB) / pC) +
  plot_layout(heights=c(0.98,1.24))

# Verify corrected October-12 patterns by membership key, not row order.
corrected_pattern_path <- file.path(ROOT,"donor_reference_shared_results_20261012",
  "tables/H_reference_patterns_verified.csv")
verified_patterns <- read_csv(corrected_pattern_path,show_col_types=FALSE)
verified_key <- apply(as.matrix(verified_patterns[,GROUPS]),1,paste0,collapse="")
verified_idx <- match(plot_patterns$key,verified_key)
stopifnot(!anyNA(verified_idx),identical(as.numeric(plot_patterns$count),as.numeric(verified_patterns$Count[verified_idx])))
plot_patterns$PatternID <- verified_patterns$PatternID[verified_idx]
near <- function(a,b) isTRUE(all(abs(as.numeric(a)-as.numeric(b))<1e-10))
abuild <- ggplot_build(pA); bbuild <- ggplot_build(pB); cbuild <- ggplot_build(pC)
stopifnot(nrow(abuild$data[[4]])==15L,near(abuild$data[[4]]$y,plot_sample$detect_pct),
  near(abuild$data[[3]]$y,plot_group$detect_pct_mean),
  near(abuild$data[[2]]$ymin,plot_group$detect_pct_mean-plot_group$detect_pct_sd),
  near(abuild$data[[2]]$ymax,plot_group$detect_pct_mean+plot_group$detect_pct_sd))
stopifnot(near(bbuild$data[[2]]$y,pB_long$n_votus),nrow(bbuild$data[[2]])==10L,
  all(bbuild$data[[3]]$alpha==1))
for(build in list(abuild,bbuild)) {
  ranges <- lapply(build$layout$panel_params,function(z) z$x.range)
  stopifnot(near(ranges[[1]],c(.5,3.5)),near(ranges[[2]],c(3.5,5.5)),
    near(diff(ranges[[1]])/diff(ranges[[2]]),1.5))
}
stopifnot(near(cbuild$data[[2]]$x,plot_patterns$x[plot_patterns$kind=="allfive"]),
  near(cbuild$data[[2]]$y,plot_patterns$count[plot_patterns$kind=="allfive"]),
  near(cbuild$data[[3]]$x,plot_patterns$x[plot_patterns$kind=="other"]),
  near(cbuild$data[[3]]$y,plot_patterns$count[plot_patterns$kind=="other"]),
  near(cbuild$data[[4]]$x,plot_patterns$x[plot_patterns$kind=="none"]),
  near(cbuild$data[[4]]$y,plot_patterns$count[plot_patterns$kind=="none"]),
  near(cbuild$data[[9]]$x,long_membership$x[!long_membership$active]),
  near(cbuild$data[[10]]$x,long_membership$x[long_membership$active]))

# ----------------------------------------------------------------
# Export: all files in a NEW folder, leaving old outputs untouched.
# ----------------------------------------------------------------
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
if (!capabilities("cairo")) {
  stop("Cairo PDF is unavailable. Use Cairo-enabled R, then verify fonts.")
}
save_both <- function(p,name,w,h) {
  path_pdf <- file.path(OUT,paste0(name,".pdf"))
  path_png <- file.path(OUT,paste0(name,".png"))
  ggplot2::ggsave(path_pdf,plot=p,device=grDevices::cairo_pdf,
                  family=BASE_FONT,width=w,height=h,units="in",limitsize=FALSE,bg="white")
  ggplot2::ggsave(path_png,plot=p,device=ragg::agg_png,
                  width=w,height=h,units="in",dpi=600,limitsize=FALSE,bg="white")
  if (!file.exists(path_pdf) || !file.exists(path_png)) {
    stop("Publication figure export failed: ",name)
  }
}
save_both(combined,"Figure3_ABC_Frozen_Lyophilized",15.6,9.5)
save_both(pA,"Figure3_A_Stratified_Detection",7.5,4.3)
save_both(pB,"Figure3_B_Stratified_Union_Core",7.5,4.3)
save_both(pC,"Figure3_C_Combined_UpSet",15.6,5.3)

# Drawing data, source checksums and Jaccard: auditing copies only.
readr::write_csv(plot_sample,file.path(OUT,"Figure3_A_Mouse_level.csv"))
readr::write_csv(plot_group,file.path(OUT,"Figure3_B_Group_level.csv"))
readr::write_csv(pB_long,file.path(OUT,"Figure3_B_Bar_values.csv"))
readr::write_csv(plot_patterns,file.path(OUT,"Figure3_C_UpSet_17patterns.csv"))
readr::write_csv(
  plot_group %>% select(group,union_shared_n,core_n,jaccard),
  file.path(OUT,"Supplementary_Table_Hreference_Jaccard.csv"))

md5_after <- unname(tools::md5sum(source_paths))
if (!identical(source_md5_before,md5_after)) {
  stop("Source file checksums changed: must investigate and stop")
}
readr::write_csv(tibble::tibble(source=names(source_paths),
  path=source_paths,md5_before=source_md5_before,md5_after=md5_after),
  file.path(OUT,"source_file_MD5_audit.csv"))

caption <- c(
  "# Figure 3. Donor-reference vOTU detection and sharing patterns across preservation formulations",
  "",
  "(A) Percentage of 131 H-reference vOTUs detected in each of 15 recipient mice (n=3/group).",
  "Circles represent individual mice; black bars and whiskers represent group mean and sample SD.",
  "(B) Reference members shared with each group's full vOTU union (>=1/3 mouse, dark bar)",
  "and reference members detected in all three mice (group core, pale bar).",
  "Both are group-level set counts and were not subjected to inferential tests.",
  "(C) The 17 mutually exclusive group-union sharing patterns among 131 reference vOTUs.",
  "All five = 59 members with at least one detection in each group;",
  "None = 37 members undetected across recipients.",
  "Group-union sharing does not establish detection in every mouse.",
  "F1, F2, FG are frozen; L1, L2 are lyophilized. H_1/H_2 are two technical",
  "measurements from one human donor; each recipient was sampled on post-FMT day 14.",
  "Neither matching sequence detection nor group core proves phage transmission or long-term engraftment.",
  "Previous five-group BH q=0.07810 for detection came from a TWO-endpoint correction family.",
  "No test has been recalculated for the new figure presentation.",
  "",
  "# 图3. 不同保存制剂处理后供体参考vOTU的检出与跨组共享模式",
  "",
  "A：供体H_1/H_2技术参考测量并集定义131个H-reference vOTU。",
  "显示每只小鼠检出比例、15只真实个体、五组均值±样本SD（n=3/组）；",
  "将三种冷冻制剂与两种冻干制剂分面展示，使用相同纵轴范围。",
  "B：与H-reference共享的group-union成员数（至少1/3只检出）与group core数",
  "（3/3只均检出），均为每组一个集合统计值，不添加SD及检验。",
  "C：五组联合UpSet的17种排他组合，All five=59，None=37；",
  "五组均有检出并不等于全部15只小鼠均检出。",
  "每只小鼠均于FMT后第14天采样；组间统计为探索性，笼位及批次未知。",
  "单时间点相同参考序列检出不证明供体传播、感染活性或长期定植。",
  "检出比例旧q=0.07810来自原两终点BH校正族；本次仅组图，不重跑统计。")
writeLines(caption,file.path(OUT,"Figure3_caption_CN_EN.md"),useBytes=TRUE)

qc <- c(
  "# Figure 3 stratified visual assembly validation",
  paste0("Run at: ",format(Sys.time(),"%Y-%m-%d %H:%M:%S %Z")),
  "Previous 17-combination summary and mouse/group outputs reused without rerunning statistical tests.",
  "The relative abundance panel is intentionally omitted; no abundance column was used.",
  paste0("H-reference members: ",N_REFERENCE),
  paste0("Recipient mice: ",nrow(plot_sample)),
  paste0("Group sample counts: ",paste(names(table(plot_sample$group)),
                       as.integer(table(plot_sample$group)),sep="=",collapse=", ")),
  paste0("Union overlap: ",paste(EXPECTED_UNION,collapse=",")),
  paste0("Core overlap: ",paste(EXPECTED_CORE,collapse=",")),
  paste0("Exclusive patterns: ",nrow(plot_patterns)),
  paste0("UpSet exclusive sum: ",sum(plot_patterns$count)),
  paste0("All five groups: ",sum(p_counts[all_flag])),
  paste0("Never detected: ",sum(p_counts[none_flag])),
  "All 15 recipients detected: historical 44 (different definition; not inferred from group-union UpSet).",
  "Set statistics are not replicated n=3 for inference.",
  "No Family classifications from alternative S2/S3/S4 catalogs are used.",
  "No FEAST source contribution in this Figure 3 version.",
  "Old 5-group detection q=0.07810 is NOT a within-preservation test.",
  "Source-file MD5 checksums unchanged; source files never written to.",
  "All generated PDFs and PNGs must undergo visual inspection by Codex after running.",
  "Do not claim completed visual review unless it has actually been performed.")
writeLines(qc,file.path(OUT,"Figure3_stratified_validation_report.md"),useBytes=TRUE)
writeLines(capture.output(sessionInfo()),file.path(OUT,"R_sessionInfo.txt"),useBytes=TRUE)

message("Finished. New results in: ",OUT)
message("Review alignment of 17 UpSet bars/dots; verify PDF fonts and 600 dpi PNG dimensions.")

# Additional audit files; these do not create statistical tests or new metrics.
write_csv(tibble::tibble(Field=names(MAP),Actual_TSV_column=unlist(MAP)),file.path(OUT,"MAP_resolved_columns.csv"))
write_csv(long_membership,file.path(OUT,"Figure3_C_membership_plot_data.csv"))
write_csv(segments,file.path(OUT,"Figure3_C_connector_plot_data.csv"))
write_csv(facet_limits,file.path(OUT,"Facet_scale_boundaries.csv"))
schema_rows <- lapply(names(raw),function(label) tibble::tibble(
  Input=label,Path=INPUT[[label]],Column=names(raw[[label]]),
  R_type=vapply(raw[[label]],function(z) paste(class(z),collapse="/"),character(1))))
write_csv(bind_rows(schema_rows),file.path(OUT,"Input_columns_and_R_types.csv"))
for(nm in c("A","B","C")) {
  obj <- switch(nm,A=pA,B=pB,C=pC)
  built <- ggplot_build(obj)
  for(i in seq_along(built$data))
    write_csv(built$data[[i]],file.path(OUT,paste0("qa/Built_",nm,"_layer_",i,".csv")))
  if(nm %in% c("A","B")) {
    range_rows <- lapply(seq_along(built$layout$panel_params),function(i) {
      z <- built$layout$panel_params[[i]]
      tibble::tibble(Panel=nm,Facet=PRES_LEVELS[i],x_min=z$x.range[1],x_max=z$x.range[2],
        y_min=z$y.range[1],y_max=z$y.range[2])
    })
    write_csv(bind_rows(range_rows),file.path(OUT,paste0("qa/Facet_ranges_",nm,".csv")))
    write_csv(as.data.frame(built$layout$layout),file.path(OUT,paste0("qa/Facet_layout_",nm,".csv")))
  }
}
message("Layer QC PASS: 15 real mice, 10 set bars, exact 3:2 facets, 17 matched UpSet columns; no statistics rerun.")
