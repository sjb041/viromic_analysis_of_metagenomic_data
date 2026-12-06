#!/usr/bin/env Rscript
# Figure 7: Integrated ecological profiles across FMT preservation strategies
# Inputs MUST be curated from verified source results; this script creates no data.
# Compatible with R 4.4.1. Required R packages: ggplot2, patchwork.
# Usage: Rscript Figure7_integrated_ecology.R <verified_input_directory> <output_directory>

options(stringsAsFactors = FALSE, contrasts = c("contr.treatment", "contr.poly"), digits=17)
invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
stopifnot(as.character(getRversion())=='4.4.1')
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript Figure7_integrated_ecology.R <input_dir> <output_dir>", call. = FALSE)
}
input_dir <- normalizePath(args[1], mustWork = TRUE)
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!requireNamespace("ggplot2", quietly = TRUE) ||
    !requireNamespace("patchwork", quietly = TRUE)) {
  stop("Install the R packages 'ggplot2' and 'patchwork' first.", call. = FALSE)
}
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))

read_strict <- function(file, required) {
  if (!file.exists(file)) stop("Missing input file: ", file, call. = FALSE)
  d <- read.csv(file, check.names = FALSE, stringsAsFactors = FALSE,
                na.strings = c("", "NA"), fileEncoding = "UTF-8-BOM")
  absent <- setdiff(required, names(d))
  if (length(absent)) stop("Missing columns in ", basename(file), ": ",
                           paste(absent, collapse = ", "), call. = FALSE)
  d
}
assert_numeric <- function(d, cols, label) {
  for (n in cols) {
    if (!is.numeric(d[[n]])) stop(label, " column is not numeric: ", n, call. = FALSE)
    if (any(!is.finite(d[[n]]))) stop(label, " missing/invalid values: ", n, call. = FALSE)
  }
  invisible(TRUE)
}
assert_range <- function(v, a, b, nm) {
  if (any(v < a - 1e-8 | v > b + 1e-8)) {
    stop(nm, " is outside [", a, ", ", b, "]", call. = FALSE)
  }
}

mouse_path <- file.path(input_dir, "Figure7_mouse_level_verified.csv")
core_path  <- file.path(input_dir, "Figure7_group_core_verified.csv")
mouse <- read_strict(mouse_path,
  c("Sample", "Group", "Shannon", "Bray_H1", "Bray_H2", "FEAST_H_percent",
    "H88_detected_n", "H21_detected_n"))
core <- read_strict(core_path, c("Group", "Hreference_core_n"))
levels_g <- c("F1", "F2", "FG", "L1", "L2")
if (nrow(mouse) != 15L || anyDuplicated(mouse$Sample) ||
    !setequal(unique(mouse$Group), levels_g) ||
    !identical(as.integer(table(factor(mouse$Group, levels = levels_g))), rep(3L,5L))) {
  stop("Sample audit failed: expected 15 unique recipient mice, 3 per F1/F2/FG/L1/L2.", call. = FALSE)
}
if (nrow(core) != 5L || anyDuplicated(core$Group) ||
    !setequal(core$Group, levels_g)) {
  stop("Core audit failed: expected exactly one row per F1/F2/FG/L1/L2.", call. = FALSE)
}
mouse_cols <- c("Shannon", "Bray_H1", "Bray_H2", "FEAST_H_percent",
                "H88_detected_n", "H21_detected_n")
assert_numeric(mouse, mouse_cols, "Mouse table")
assert_numeric(core, "Hreference_core_n", "Core table")
if (any(mouse$Shannon < 0)) stop("Shannon must be nonnegative.", call.=FALSE)
assert_range(mouse$Bray_H1, 0, 1, "Bray_H1")
assert_range(mouse$Bray_H2, 0, 1, "Bray_H2")
assert_range(mouse$FEAST_H_percent, 0, 100, "FEAST_H_percent")
assert_range(mouse$H88_detected_n, 0, 88, "H88_detected_n")
assert_range(mouse$H21_detected_n, 0, 21, "H21_detected_n")
assert_range(core$Hreference_core_n, 0, 131, "Hreference_core_n")
for (col in c("H88_detected_n", "H21_detected_n")) {
  if (any(abs(mouse[[col]] - round(mouse[[col]])) > 1e-8)) {
    stop(col, " must be an integer count.", call. = FALSE)
  }
}
if (any(abs(core$Hreference_core_n - round(core$Hreference_core_n)) > 1e-8)) {
  stop("Hreference_core_n must be integer counts.", call. = FALSE)
}
# Known Figure 3 final descriptive set counts; deliberate cross-check, never invent data.
expected_fig3_core <- c(F1=67, F2=61, FG=65, L1=57, L2=65)
observed_core <- setNames(core$Hreference_core_n, core$Group)[levels_g]
if (!identical(as.numeric(observed_core), as.numeric(expected_fig3_core[levels_g]))) {
  stop("H-reference group-core counts disagree with final Figure 3; reconcile source versions before plotting.",
       call. = FALSE)
}

mouse$Group <- factor(mouse$Group, levels = levels_g)
mouse$Bray_H_mean <- (mouse$Bray_H1 + mouse$Bray_H2) / 2
mouse$Donor_proximity <- 1 - mouse$Bray_H_mean
mouse$H21_detection_percent <- 100 * mouse$H21_detected_n / 21
mouse <- mouse[order(mouse$Group, mouse$Sample), ]
write.csv(mouse, file.path(out_dir, "Figure7_Mouse_verified_derived.csv"), row.names = FALSE)

# Six different group summaries: 4 means, 1 median, and 1 group-level set count.
metrics <- c("Shannon", "Bray_Distance", "FEAST_H", "Hreference_Core",
             "H88_Detected", "SCFA_H21_Detection")
metrics_label <- c("Shannon", "Donor proximity", "FEAST H", "H-ref core", "H88 detection", "SCFA H21")
radar_label <- c("Shannon", "Donor\nproximity", "FEAST H", "H-ref\ncore", "H88\ndetection", "SCFA H21")
summaries <- do.call(rbind, lapply(levels_g, function(g) {
  d <- mouse[mouse$Group == g, , drop = FALSE]
  data.frame(Group = g,
             Shannon = mean(d$Shannon),
             Bray_Distance = mean(d$Bray_H_mean),
             FEAST_H = mean(d$FEAST_H_percent),
             Hreference_Core = as.numeric(observed_core[[g]]),
             H88_Detected = mean(d$H88_detected_n),
             SCFA_H21_Detection = median(d$H21_detection_percent))
}))
write.csv(summaries, file.path(out_dir, "Figure7_Group_summaries_raw.csv"), row.names = FALSE)

# Z scores are computed across precisely five group summaries, separately by metric.
# Bray distance remains raw distance; ORIENTED plot Z = -Z(distance) for proximity.
Z <- sapply(metrics, function(m) {
  v <- summaries[[m]]
  s <- sd(v)
  if (!is.finite(s) || s <= 0) stop("Cannot Z-score constant metric: ", m, call. = FALSE)
  (v - mean(v)) / s
})
rownames(Z) <- summaries$Group
Z_plot <- Z
Z_plot[, "Bray_Distance"] <- -Z_plot[, "Bray_Distance"]
wide_signed <- data.frame(Group = levels_g, Z, check.names=FALSE)
wide_oriented <- data.frame(Group = levels_g, Z_plot, check.names=FALSE)
write.csv(wide_signed, file.path(out_dir, "Figure7_Zscore_signed.csv"), row.names=FALSE)
write.csv(wide_oriented, file.path(out_dir, "Figure7_Zscore_display_oriented.csv"), row.names=FALSE)
long <- expand.grid(Group = levels_g, Metric = metrics, stringsAsFactors=FALSE)
long$Raw <- mapply(function(g,m) summaries[summaries$Group==g,m], long$Group,long$Metric)
long$Z_signed <- mapply(function(g,m) Z[g,m], long$Group,long$Metric)
long$Z_display <- mapply(function(g,m) Z_plot[g,m], long$Group,long$Metric)
long$Summary_Type <- ifelse(long$Metric == "SCFA_H21_Detection", "median",
                            ifelse(long$Metric == "Hreference_Core", "group set count", "mean"))
long$Metric_label <- factor(metrics_label[match(long$Metric,metrics)],levels=metrics_label)
write.csv(long, file.path(out_dir,"Figure7_6metrics_long.csv"), row.names=FALSE)

palette_verified <- read_strict(file.path(input_dir,'Figure7_palette_verified.csv'),c('group','HEX'))
stopifnot(setequal(palette_verified$group,levels_g))
cols <- setNames(palette_verified$HEX,palette_verified$group)[levels_g]
font <- if (.Platform$OS.type == "windows") "Arial" else "sans"
base_theme <- function(base_size = 16) {
  theme_minimal(base_size=base_size,base_family=font) +
    theme(panel.grid.minor=element_blank(),
          plot.title=element_text(face="bold",size=21,colour="#26333C"),
          axis.title=element_text(colour="#26333C"),
          axis.text=element_text(colour="#45545F"),
          strip.text=element_text(face="bold",size=15),
          strip.background=element_rect(fill="#F0F3F4",colour=NA),
          legend.title=element_text(size=14),
          plot.margin=margin(10,9,10,9))
}

# A. Five small-multiple radars; all metrics have an identical Z radial frame.
# Shift avoids negative radii. Cartesian radar vertices close across the seam
# without altering data; all five groups share the identical radial scale.
shift <- 2.25
outer <- shift + 2.0
A <- long
A$Metric_ID <- match(A$Metric,metrics)
A$Group <- factor(A$Group, levels=levels_g)
A$Radius <- shift + A$Z_display
if (any(A$Radius < 0)) stop("Unexpected negative radar radius.",call.=FALSE)
angles <- pi/2 - 2*pi*(0:5)/6
A$x <- A$Radius*cos(angles[A$Metric_ID]); A$y <- A$Radius*sin(angles[A$Metric_ID])
spokes <- data.frame(x=0,y=0,xend=outer*cos(angles),yend=outer*sin(angles))
rings <- do.call(rbind,lapply(-2:2,function(z){
  th<-seq(0,2*pi,length.out=241);data.frame(Z=z,x=(shift+z)*cos(th),y=(shift+z)*sin(th))
}))
axis_names <- data.frame(Metric_ID=1:6,label=radar_label,
  x=(outer+.65)*cos(angles),y=(outer+.65)*sin(angles))
axis_names$hjust <- c(.5,.5,.5,.5,.5,.5)
radial_labels <- data.frame(x=(shift+c(-1,0,1,2))*.38,y=(shift+c(-1,0,1,2))*.93,
  label=c('-1','0','+1','+2'))
A$Facet <- factor(paste0(as.character(A$Group),'\n',ifelse(A$Group%in%c('F1','F2','FG'),'Frozen','Lyophilized')),
  levels=paste0(levels_g,'\n',c(rep('Frozen',3),rep('Lyophilized',2))))
pA <- ggplot() +
  geom_path(data=rings,aes(x,y,group=Z),colour="#D9E1E4",linewidth=0.35) +
  geom_path(data=rings[rings$Z==0,],aes(x,y),colour="#8B969C",linewidth=.7) +
  geom_segment(data=spokes,aes(x=x,xend=xend,y=y,yend=yend),
               linewidth=0.3,colour="#CED5DA") +
  geom_polygon(data=A,aes(x=x,y=y,group=Group,fill=Group,colour=Group),
               alpha=0.15,linewidth=1.0) +
  geom_point(data=A,aes(x=x,y=y,colour=Group),size=2.2) +
  geom_text(data=axis_names,aes(x=x,y=y,label=label,hjust=hjust),
            size=5.6,lineheight=.95,colour="#26333C",family=font) +
  geom_text(data=radial_labels,aes(x=x,y=y,label=label),size=4.2,colour='#60717B',family=font) +
  facet_wrap(~Facet,nrow=1,drop=FALSE) +
  scale_fill_manual(values=cols,guide="none") +
  scale_colour_manual(values=cols,guide="none") +
  coord_equal(xlim=c(-outer-2.90,outer+2.90),ylim=c(-outer-1.40,outer+1.40),expand=FALSE,clip='off') +
  labs(title="A   Integrated ecological radar profiles",
       subtitle="Six distinct group-level metrics; shared Z range -2 to +2. Dark ring: Z = 0; common radial shift = 2.25. Radar area is not a quality score.") +
  theme_void(base_size=10,base_family=font) +
  theme(strip.text=element_text(face="bold",size=18),
        plot.title=element_text(face="bold",size=22,colour="#26333C"),
        plot.subtitle=element_text(size=15,colour="#45545F"),
        panel.spacing=grid::unit(.45,"lines"),
        plot.margin=margin(15,30,15,30))

# B. Descriptive contrast across the *same* group-summary Z scale.
comparisons <- list("F1 − F2"=c("F1","F2"), "L1 − L2"=c("L1","L2"),
                    "F1 − L1"=c("F1","L1"), "F2 − L2"=c("F2","L2"))
B <- do.call(rbind,lapply(names(comparisons),function(nm) {
  a <- comparisons[[nm]][1]
  b <- comparisons[[nm]][2]
  data.frame(Comparison=nm,Metric=metrics,
             Metric_label=metrics_label,
             Delta_Z=as.numeric(Z_plot[a,metrics]-Z_plot[b,metrics]))
}))
B$Comparison <- factor(B$Comparison,levels=names(comparisons))
B$Metric_label <- factor(B$Metric_label,levels=rev(metrics_label))
write.csv(B,file.path(out_dir,"Figure7_Prespecified_contrasts_deltaZ.csv"),row.names=FALSE)
absmax <- max(abs(B$Delta_Z))
xmax <- max(1,ceiling(absmax*2)/2+0.25)
pB <- ggplot(B,aes(x=Delta_Z,y=Metric_label)) +
  geom_vline(xintercept=0,linetype="dashed",linewidth=.45,colour="#A8B3BB") +
  geom_segment(aes(x=0,xend=Delta_Z,yend=Metric_label),colour="#ABB8BE",linewidth=.5) +
  geom_point(aes(colour=Delta_Z),size=2.6) +
  facet_wrap(~Comparison,ncol=2) +
  scale_colour_gradient2(low="#377EA8",mid="#A8B4BD",high="#D49A58",midpoint=0,
                         limits=c(-xmax,xmax),name="Δ display-Z",
                         guide=guide_colourbar(display='rectangles',barwidth=grid::unit(2.5,'in'),barheight=grid::unit(.12,'in'))) +
  scale_x_continuous(limits=c(-xmax,xmax),labels=function(z)ifelse(is.na(z),NA_character_,sprintf('%.1f',z))) +
  labs(title="B   Prespecified pairwise contrasts",
       subtitle="First group minus second; descriptive ΔZ only.\nNo inferential interval for group-core set counts.",
       x="Difference in oriented group Z-score (ΔZ)",y=NULL) +
  base_theme(16) +
  theme(panel.grid.major.y=element_blank(),legend.position="bottom",
        plot.subtitle=element_text(size=14,colour="#45545F"))

# Exact two-sided Wilcoxon rank-sum randomization test for n=3 vs n=3.
# Full enumeration of 20 label allocations; midranks handle any tied values.
exact_wilcoxon_n3 <- function(x,y) {
  if (length(x)!=3L || length(y)!=3L) stop("Exact test requires exactly 3 vs 3",call.=FALSE)
  ranked <- rank(c(x,y),ties.method="average")
  wobs <- sum(ranked[1:3])
  combs <- combn(6L,3L)
  dist <- apply(combs,2,function(ind) sum(ranked[ind]))
  center <- mean(dist)
  mean(abs(dist-center) >= abs(wobs-center) - 1e-10)
}
shannon_tests <- do.call(rbind,lapply(names(comparisons),function(nm) {
  a <- as.character(comparisons[[nm]][1])
  b <- as.character(comparisons[[nm]][2])
  x <- mouse$Shannon[mouse$Group==a]
  y <- mouse$Shannon[mouse$Group==b]
  data.frame(Comparison=nm,n_first=length(x),n_second=length(y),
             Mean_first=mean(x),Mean_second=mean(y),Difference_mean=mean(x)-mean(y),
             SD_first=sd(x),SD_second=sd(y),Rank_sum_first=sum(rank(c(x,y))[1:3]),
             Wilcoxon_U_first=sum(rank(c(x,y))[1:3])-6,Permutation_allocations=20,
             Ties=anyDuplicated(c(x,y))>0,Cliff_delta=mean(sign(outer(x,y,'-'))),
             P_exact_2sided=exact_wilcoxon_n3(x,y))
}))
shannon_tests$BH_q_4_tests <- p.adjust(shannon_tests$P_exact_2sided,method="BH")
write.csv(shannon_tests,file.path(out_dir,"Figure7_Shannon_exact_Wilcoxon_4contrasts.csv"),row.names=FALSE)

# C. 2 x 2 exploration on INDIVIDUAL MICE ONLY (5 outcomes; no group-core).
subset <- mouse[as.character(mouse$Group) %in% c("F1","F2","L1","L2"),,drop=FALSE]
if (nrow(subset)!=12L) stop("Factorial model requires exactly 12 recipient mice",call.=FALSE)
subset$Preservation <- factor(ifelse(subset$Group %in% c("F1","F2"),
                                       "Frozen","Lyophilized"),
                              levels=c("Frozen","Lyophilized"))
subset$Formulation <- factor(ifelse(subset$Group %in% c("F1","L1"),
                                      "Formulation1","Formulation2"),
                             levels=c("Formulation1","Formulation2"))
endpoints <- c("Shannon","Donor_proximity","FEAST_H_percent",
               "H88_detected_n","H21_detection_percent")
endpoint_labels <- c("Shannon","Donor proximity","FEAST H","H88 detection","SCFA H21")
expected_terms <- c("PreservationLyophilized","FormulationFormulation2",
                    "PreservationLyophilized:FormulationFormulation2")
term_labels <- c("Lyophilized vs frozen\n(at formulation 1)",
                 "Formulation 2 vs 1\n(within frozen)",
                 "Interaction\n(difference in\ndifferences)")
models <- do.call(rbind,lapply(seq_along(endpoints),function(i) {
  col <- endpoints[i]
  z <- subset[[col]]
  if (!is.finite(sd(z)) || sd(z)<=0) {
    stop("Cannot fit standardized factorial model for zero-variance outcome: ",col,call.=FALSE)
  }
  dat <- subset
  dat$response_z <- (z-mean(z))/sd(z)
  fit <- lm(response_z ~ Preservation*Formulation,data=dat)
  co <- summary(fit)$coefficients
  ci <- confint(fit,level=.95)
  if (!all(expected_terms %in% rownames(co))) stop("Unexpected model coefficients",call.=FALSE)
  data.frame(Metric=col,Metric_label=endpoint_labels[i],Term=expected_terms,
             Term_label=term_labels,
             Estimate=as.numeric(co[expected_terms,"Estimate"]),
             SE=as.numeric(co[expected_terms,"Std. Error"]),
             CI_low=as.numeric(ci[expected_terms,1]),
             CI_high=as.numeric(ci[expected_terms,2]),
             P_exploratory=as.numeric(co[expected_terms,"Pr(>|t|)"]),
             Residual_df=fit$df.residual,
             Scaling_SD=sd(z),Response_mean=mean(z),N_mice=12,N_per_cell=3,
             Residual_SD_standardized=sigma(fit),Model_R2=summary(fit)$r.squared,
             Reference_cell='Frozen x Formulation1',stringsAsFactors=FALSE)
}))
models$BH_q_exploratory_15 <- p.adjust(models$P_exploratory,method="BH")
write.csv(models,file.path(out_dir,"Figure7_2x2_standardized_factorial_models.csv"),row.names=FALSE)
write.csv(subset,file.path(out_dir,'Figure7_factorial_12_mouse_input.csv'),row.names=FALSE)
models$Metric_label <- factor(models$Metric_label,levels=rev(endpoint_labels))
models$Term_label <- factor(models$Term_label,levels=term_labels)
lim <- max(1, ceiling(max(abs(c(models$CI_low,models$CI_high)))*2)/2)
pC <- ggplot(models,aes(x=Estimate,y=Metric_label)) +
  geom_vline(xintercept=0,linetype="dashed",colour="#8F9FA7",linewidth=.5) +
  geom_segment(aes(x=CI_low,xend=CI_high,yend=Metric_label),colour="#627A89",linewidth=.75) +
  geom_point(colour=cols[['F1']],size=2.7) +
  facet_wrap(~Term_label,nrow=1) +
  scale_x_continuous(limits=c(-lim,lim),labels=function(z)ifelse(is.na(z),NA_character_,sprintf('%.1f',z))) +
  labs(title="C   Exploratory 2 × 2 factorial effects",
       subtitle="Five genuine mouse-level outcomes; n = 12, n = 3/cell.\nModel 95% CI; cage/batch independence unverified.",
       x="Standardized linear-model coefficient ± 95% CI",y=NULL) +
  base_theme(16) +
  theme(strip.text=element_text(size=13.5,face="bold"),
        panel.spacing.x=grid::unit(.28,'in'),
        panel.grid.major.y=element_blank(),
        plot.subtitle=element_text(size=14,colour="#45545F"))

# Output separate panels and the joint figure. Real vector PDF, 600 dpi PNG.
save_pair <- function(plot,stem,width,height) {
  png_file <- file.path(out_dir,paste0(stem,".png"))
  pdf_file <- file.path(out_dir,paste0(stem,".pdf"))
  if (requireNamespace("ragg",quietly=TRUE)) {
    ggsave(png_file,plot,width=width,height=height,units="in",dpi=600,
           device=ragg::agg_png,bg="white",limitsize=FALSE)
  } else {
    ggsave(png_file,plot,width=width,height=height,units="in",dpi=600,
           bg="white",limitsize=FALSE)
  }
  if (capabilities("cairo")) {
    ggsave(pdf_file,plot,width=width,height=height,units="in",
           device=grDevices::cairo_pdf, family=font,bg="white",limitsize=FALSE)
  } else {
    ggsave(pdf_file,plot,width=width,height=height,units="in",
           device="pdf",family=font,bg="white",limitsize=FALSE)
  }
}
save_pair(pA,"Figure7_A_radar",18,5.7)
save_pair(pB,"Figure7_B_prespecified_contrasts",9.5,7.2)
save_pair(pC,"Figure7_C_factorial_forest",9.5,7.2)
combined <- pA / (pB | pC) + plot_layout(heights=c(0.47,0.53))
save_pair(combined,"Figure7_ABC_final",19.0,13.5)

# Independently audited existing nine-variable PCA: redraw saved scores only.
pca_status_path<-file.path(input_dir,'Figure7_PCA_status.csv')
pca_status<-if(file.exists(pca_status_path))read.csv(pca_status_path)$Status[1] else 'PCA待核验'
if(startsWith(pca_status,'VERIFIED')) {
  psc<-read_strict(file.path(input_dir,'Figure7_PCA_scores_existing.csv'),c('sample','group','storage','PC1','PC2'))
  pvar<-read_strict(file.path(input_dir,'Figure7_PCA_variance_existing.csv'),c('Component','Variance_fraction'))
  stopifnot(nrow(psc)==12L,!anyDuplicated(psc$sample),!any(psc$group%in%c('H','FG')))
  psc$group<-factor(psc$group,levels=c('F1','F2','L1','L2'))
  pPCA<-ggplot(psc,aes(PC1,PC2,color=group,shape=storage))+
    geom_hline(yintercept=0,color='#E1E6E9',linewidth=.4)+geom_vline(xintercept=0,color='#E1E6E9',linewidth=.4)+
    geom_point(size=3.7)+scale_color_manual(values=cols,name='Group')+
    scale_x_continuous(labels=function(z)ifelse(is.na(z),NA_character_,sprintf('%.1f',z)))+
    scale_y_continuous(labels=function(z)ifelse(is.na(z),NA_character_,sprintf('%.1f',z)))+
    labs(title='Existing nine-metric ecological PCA',subtitle='Original scores; 12 recipient mice, n = 3/cell; no refit',
      x=sprintf('PC1 (%.2f%%)',100*pvar$Variance_fraction[1]),y=sprintf('PC2 (%.2f%%)',100*pvar$Variance_fraction[2]),
      caption='Exploratory pattern visualization; correlated metrics and overlapping modules are retained.\nCommon 74-member core metrics are mouse-level; radar area and PCA position are not quality scores.')+
    theme_classic(base_size=14,base_family=font)+theme(plot.title=element_text(face='bold'),plot.caption=element_text(hjust=0,size=11))
  if(requireNamespace('ggrepel',quietly=TRUE))pPCA<-pPCA+ggrepel::geom_text_repel(aes(label=sample),family=font,size=4,
    seed=20261014,max.overlaps=Inf,show.legend=FALSE)
  else pPCA<-pPCA+geom_text(aes(label=sample),family=font,size=4,vjust=-.6,show.legend=FALSE)
  save_pair(pPCA,'FigureS_9metric_PCA_verified',11,8)
  for(n in c('input','scores','loadings','variance'))file.copy(file.path(input_dir,paste0('Figure7_PCA_',n,'_existing.csv')),
    file.path(out_dir,paste0('Figure7_PCA_',n,'_existing.csv')),overwrite=TRUE)
}

dir.create(file.path(out_dir,'qa'),showWarnings=FALSE)
for(n in c('A','B','C')) {
  built<-ggplot_build(get(paste0('p',n)))
  for(j in seq_along(built$data))write.csv(built$data[[j]],file.path(out_dir,'qa',sprintf('Built_%s_layer_%02d.csv',n,j)),row.names=FALSE)
}
stopifnot(all(abs(colMeans(Z))<1e-12),all(abs(apply(Z,2,sd)-1)<1e-12),
  nrow(B)==24,nrow(models)==15,all(models$Residual_df==8),
  !any(models$Metric%in%c('Hreference_Core','Hreference_core_n')),all(shannon_tests$Permutation_allocations==20))
write.csv(A,file.path(out_dir,'Figure7_radar_exact_vertices.csv'),row.names=FALSE)
write.csv(data.frame(Metric=metrics,Group_mean=colMeans(summaries[metrics]),Group_sample_SD=sapply(summaries[metrics],sd),
  Direction_reversed_for_display=metrics=='Bray_Distance'),file.path(out_dir,'Figure7_group_Zscore_parameters.csv'),row.names=FALSE)
write.csv(data.frame(File_stem=c('Figure7_ABC_final','Figure7_A_radar','Figure7_B_prespecified_contrasts','Figure7_C_factorial_forest'),
  Width_in=c(19,18,9.5,9.5),Height_in=c(13.5,5.7,7.2,7.2),PNG_dpi=600,Font=font),file.path(out_dir,'Figure7_export_dimensions.csv'),row.names=FALSE)
if(startsWith(pca_status,'VERIFIED'))write.table(data.frame(File_stem='FigureS_9metric_PCA_verified',Width_in=11,Height_in=8,PNG_dpi=600,Font=font),
  file.path(out_dir,'Figure7_export_dimensions.csv'),sep=',',row.names=FALSE,col.names=FALSE,append=TRUE,quote=TRUE)
pkgs<-c('ggplot2','patchwork','ragg','readr','dplyr','ggrepel')
write.csv(data.frame(Package=c('R',pkgs),Version=c(as.character(getRversion()),sapply(pkgs,function(p)
  if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else'NA'))),file.path(out_dir,'Figure7_package_versions.csv'),row.names=FALSE)

# Source checksums and session details; source files stay unchanged.
manifest <- data.frame(Input=c(mouse_path,core_path),
                       MD5=unname(tools::md5sum(c(mouse_path,core_path))),
                       stringsAsFactors=FALSE)
write.csv(manifest,file.path(out_dir,"Figure7_input_MD5.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out_dir,"Figure7_sessionInfo.txt"))
report <- c(
  "# Figure 7 automated QC (source-derived; no fabricated values)",
  paste0("Input directory: ",input_dir),
  "Samples: 15 mice, F1/F2/FG/L1/L2 each n=3.",
  "Group metrics: Shannon(mean), Bray distance(mean over donor replicates then mice),",
  "  FEAST H contribution(mean), H-reference 3/3 core(group set count),",
  "  H88 count(mean), SCFA H21 detection percentage(median).",
  "Z-scores: per feature across FIVE group summaries, using sample SD.",
  "Display orientation: only Bray distance is reversed to show greater donor proximity.",
  "Donor distance raw values are preserved and are never replaced by a pooled-H distance.",
  "B: descriptive Delta-Z only; no inferential meaning for group-core contrasts.",
  "Exact Wilcoxon: complete enumeration of 20 allocations, using average ranks for ties;",
  "  4 familywise prespecified comparisons adjusted by BH.",
  "C: n=12; H-reference group core excluded (not a mouse-level variable).",
  "  Treatment coding makes main effects conditional; 95% CIs are exploratory.",
  "  Preservation effect = Lyophilized vs Frozen within formulation 1.",
  "  Formulation effect = Formulation 2 vs 1 within Frozen.",
  "  Interaction = additional lyophilization effect in formulation 2.",
  "Cage/batch independence was NOT evaluated by this code and requires external audit.",
  "All visualizations use observed/verified input data, not illustrative numerical values."
)
writeLines(report,file.path(out_dir,"Figure7_QC_report.md"))
cat("Figure 7 completed. Output directory:",out_dir,"\n")
