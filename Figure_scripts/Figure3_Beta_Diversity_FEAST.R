# Publication Figure AB from real root relative abundance and existing pooled-H FEAST.
# R 4.4.1. No input, prior figure, or FEAST estimate is modified or refitted.
invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(ggrepel)
  library(vegan); library(patchwork); library(ragg); library(jsonlite)
})
stopifnot(getRversion()==numeric_version("4.4.1"))
ROOT <- "G:/2026_ME/codex_result2"
PRIOR <- file.path(ROOT,"beta_diversity_FEAST_final")
OUT <- file.path(ROOT,"Figure_AB_PCoA_FEAST_Lollipop")
QA <- file.path(OUT,"qa")
dir.create(QA,recursive=TRUE,showWarnings=FALSE)
VOTU_FILE <- file.path(ROOT,"votu_master.tsv")
FEAST_FILE <- file.path(ROOT,"FEAST/FMT_source_contributions_matrix.txt")
COUNT_FILE <- file.path(ROOT,"FEAST/votu_otus.txt")
TEMPLATE <- "C:/Users/xue22/Desktop/Figure_AB_BrayCurtis_PCoA_FEAST_Lollipop.R"
prior_files <- file.path(PRIOR,c("run_beta_diversity_FEAST.R","validation_report.md",
  "results_beta_FEAST.md","04_PCoA_Lingoes_17samples.csv",
  "06_PERMANOVA_five_groups.csv","07_PERMDISP_five_groups.csv",
  "PCoA_Lingoes_correction_details.csv","11_FEAST_H_contribution_per_sample.csv",
  "12_FEAST_H_contribution_group_summary.csv","01_sample_metadata.csv"))
fail <- function(message) {
  writeLines(c("# Validation failed", "", message,
    "", "No source data or previous figure was modified; review before plotting."),
    file.path(OUT,"exception_report.md"),useBytes=TRUE)
  stop(message,call.=FALSE)
}
need <- function(ok,message) if(!isTRUE(ok))fail(message)
need(all(file.exists(c(VOTU_FILE,FEAST_FILE,COUNT_FILE,prior_files))),
  "A required root/FEAST/prior-validation file is missing. No path substitution allowed.")
need(unname(tools::md5sum(VOTU_FILE))=="4ab94ed28197cdc4d8b4ddcd8dbca0b0",
  "Root input differs from the previously selected and validated version.")
# Inspect the validated method and alias definitions rather than executing an old script.
prior_script <- readLines(file.path(PRIOR,"run_beta_diversity_FEAST.R"),encoding="UTF-8",warn=FALSE)
need(any(grepl('aliases <- paste0(recipient_ids',prior_script,fixed=TRUE)) &&
  any(grepl('type="median",add="lingoes"',prior_script,fixed=TRUE)),
  "The validated alias/method definition has changed and needs review.")
invisible(readLines(file.path(PRIOR,"validation_report.md"),encoding="UTF-8",warn=FALSE))
invisible(readLines(file.path(PRIOR,"results_beta_FEAST.md"),encoding="UTF-8",warn=FALSE))
protected <- unique(c(VOTU_FILE,if(file.exists(TEMPLATE))TEMPLATE,
  unlist(lapply(c("FEAST","beta_diversity_FEAST_final","alpha_diversity_final",
    "alpha_diversity_sensitivity"),function(d)list.files(file.path(ROOT,d),
      full.names=TRUE,recursive=TRUE)),use.names=FALSE)))
protected <- protected[!dir.exists(protected) & !grepl("^~\\$",basename(protected))]
hash_before <- tools::md5sum(protected)
write_csv <- function(x,name)readr::write_excel_csv(x,file.path(OUT,name),na="NA")
write_qa <- function(x,name)readr::write_excel_csv(x,file.path(QA,name),na="NA")
groups <- c("F1","F2","FG","L1","L2")
rec_ids <- unlist(lapply(groups,function(g)paste0(g,"_",1:3)),use.names=FALSE)
all_ids <- c(rec_ids,"H_1","H_2")
colors <- c(F1="#159E8C",F2="#E07B39",FG="#7866B4",
  L1="#D9588C",L2="#71A640",H="#474747")
seed <- 2026L

# Retain the actual previously audited experimental metadata, including unknown IDs.
metadata <- read_csv(file.path(PRIOR,"01_sample_metadata.csv"),show_col_types=FALSE)
need(nrow(metadata)==17L && !anyDuplicated(metadata$sample_id) &&
  setequal(metadata$sample_id,all_ids),"Prior sample metadata does not match the 17 expected samples.")
metadata <- metadata[match(all_ids,metadata$sample_id),]
need(identical(as.character(metadata$group),sub("_[123]$","",all_ids)),
  "Prior group labels do not match the exact sample IDs.")
metadata$group <- factor(metadata$group,levels=c(groups,"H"))
metadata$type <- factor(ifelse(metadata$group=="H","H technical reference","Recipient mouse"),
  levels=c("Recipient mouse","H technical reference"))
recipient_metadata <- metadata[match(rec_ids,metadata$sample_id),]
recipient_metadata$group <- factor(recipient_metadata$group,levels=groups)
need(all(table(recipient_metadata$group)==3L),"Each of five groups must contain three recipient mice.")
design_columns <- c("cage_id","experimental_batch_id","sequencing_batch_id","pair_id")
need(all(design_columns %in% names(metadata)),"Prior design-metadata fields are missing.")
need(all(is.na(as.matrix(recipient_metadata[,design_columns]))),
  "Actual design IDs have become available; review unrestricted-permutation assumptions.")
write_csv(metadata,"sample_ID_group_mapping.csv")

votu <- read_tsv(VOTU_FILE,col_types=cols(.default=col_character()),
  name_repair="minimal",show_col_types=FALSE,progress=FALSE)
need(nrow(votu)==308L && "vOTU" %in% names(votu) && !anyNA(votu$vOTU) &&
  all(nzchar(votu$vOTU)) && !anyDuplicated(votu$vOTU),"Catalog must contain 308 unique, nonmissing vOTU IDs.")
need(!anyDuplicated(names(votu)),"Duplicate root column names.")
rel_cols <- names(votu)[startsWith(names(votu),"rel_abun_")]
need(length(rel_cols)==17L && setequal(sub("^rel_abun_","",rel_cols),all_ids),
  "Relative-abundance fields do not exactly identify 17 samples.")
to_numeric <- function(tab,fields) {
  need(all(fields %in% names(tab)),"A required input abundance/count field is missing.")
  mat <- suppressWarnings(matrix(as.numeric(as.matrix(tab[,fields])),nrow=nrow(tab)))
  colnames(mat) <- fields
  need(all(is.finite(mat)) && all(mat>=0),"Missing, nonnumeric, negative, or infinite abundance/count.")
  mat
}
mat <- to_numeric(votu,paste0("rel_abun_",all_ids))
colnames(mat) <- all_ids;rownames(mat)<-votu$vOTU
original_sum <- colSums(mat)
need(all(original_sum>0),"An all-zero sample is not usable.")
mat <- sweep(mat,2,colSums(mat),"/")
need(max(abs(colSums(mat)-1))<=1e-8,"Normalization error exceeds 1e-8.")
write_csv(data.frame(sample_id=all_ids,original_sum=original_sum,
  normalized_sum=colSums(mat),positive_vOTUs=colSums(mat>0)),"input_QC_per_sample.csv")

# Compute all 17 samples anew; full precision is retained in tables.
d17 <- vegdist(t(mat),method="bray")
ord <- wcmdscale(d17,k=2,eig=TRUE,add="lingoes")
eig_tol <- max(1,max(abs(ord$eig)))*1e-10
positive_sum <- sum(ord$eig[ord$eig>eig_tol])
axis_pct <- 100*ord$eig[1:2]/positive_sum
pcoa <- data.frame(sample_id=rownames(ord$points),
  PCoA1=unname(ord$points[,1]),PCoA2=unname(ord$points[,2])) |>
  left_join(metadata,by="sample_id")
need(nrow(pcoa)==17L && !anyNA(pcoa$group) && identical(pcoa$sample_id,all_ids),
  "PCoA sample join/order failed.")
write_csv(pcoa,"PCoA_coordinates_17samples.csv")
write_csv(data.frame(axis=seq_along(ord$eig),corrected_eigenvalue=ord$eig,
  variance_percent=ifelse(ord$eig>eig_tol,100*ord$eig/positive_sum,0)),
  "PCoA_eigenvalues.csv")

# Only recipients enter statistical inference, using the exact validated methods.
d15 <- vegdist(t(mat[,rec_ids,drop=FALSE]),method="bray")
stopifnot(identical(attr(d15,"Labels"),recipient_metadata$sample_id))
set.seed(seed)
perm <- adonis2(d15~group,data=recipient_metadata,permutations=9999,by=NULL)
bd <- betadisper(d15,group=recipient_metadata$group,type="median",add="lingoes",bias.adjust=FALSE)
set.seed(seed)
bd_test <- permutest(bd,permutations=9999)
values <- c(PCoA1_percent=axis_pct[1],PCoA2_percent=axis_pct[2],Lingoes_constant=ord$ac,
  PERMANOVA_pseudo_F=perm$F[1],PERMANOVA_R2=perm$R2[1],PERMANOVA_P=perm$`Pr(>F)`[1],
  PERMDISP_F=bd_test$tab$F[1],PERMDISP_P=bd_test$tab$`Pr(>F)`[1])
prior_pc <- read_csv(file.path(PRIOR,"04_PCoA_Lingoes_17samples.csv"),show_col_types=FALSE)
prior_pc <- prior_pc[match(all_ids,prior_pc$sample_id),]
need(!anyNA(prior_pc[,c("sample_id","PCoA1","PCoA2")]),"Prior PCoA coordinates are incomplete.")
need(max(abs(as.matrix(pcoa[,c("PCoA1","PCoA2")])-
  as.matrix(prior_pc[,c("PCoA1","PCoA2")])))<1e-12,
  "New PCoA coordinates differ from prior validated results; stop and inspect input/versions.")
prior_pm <- read_csv(file.path(PRIOR,"06_PERMANOVA_five_groups.csv"),show_col_types=FALSE)
prior_pd <- read_csv(file.path(PRIOR,"07_PERMDISP_five_groups.csv"),show_col_types=FALSE)
prior_corr <- read_csv(file.path(PRIOR,"PCoA_Lingoes_correction_details.csv"),show_col_types=FALSE)
prior_values <- c(PCoA1_percent=prior_corr$PCoA1_percent[1],PCoA2_percent=prior_corr$PCoA2_percent[1],
  Lingoes_constant=prior_corr$Lingoes_constant[1],PERMANOVA_pseudo_F=prior_pm$pseudo_F[1],
  PERMANOVA_R2=prior_pm$R2[1],PERMANOVA_P=prior_pm$P_value[1],
  PERMDISP_F=prior_pd$F_value[1],PERMDISP_P=prior_pd$P_value[1])
need(max(abs(values-prior_values))<1e-12,
  "New axis percentages or permutation statistics differ from prior; no hardcoded substitution allowed.")
statistics_table <- data.frame(Metric=names(values),Value=unname(values),
  Prior_value=unname(prior_values),Absolute_difference=unname(abs(values-prior_values)),
  Scope=c(rep("17-sample ordination",3),rep("15 recipients only",5)),
  Seed=c(rep(NA_integer_,3),rep(seed,5)),
  Status="Computed anew; agrees with prior; group inference exploratory")
write_csv(statistics_table,"PCoA_statistics.csv")
write_qa(data.frame(sample_id=all_ids,PCoA1_new=pcoa$PCoA1,PCoA2_new=pcoa$PCoA2,
  PCoA1_prior=prior_pc$PCoA1,PCoA2_prior=prior_pc$PCoA2),"PCoA_coordinate_reconciliation.csv")
saveRDS(list(ordination=ord,permanova=perm,betadisper=bd,permdisp=bd_test,
  relative_abundance=mat,D17=d17,D15=d15),file.path(QA,"recalculated_objects.rds"))

# Read the existing quoted result and use the previously validated EXACT alias map.
raw_feast <- read.table(FEAST_FILE,header=TRUE,sep="\t",row.names=1,
  check.names=FALSE,quote='"',stringsAsFactors=FALSE)
need(nrow(raw_feast)==15L && identical(names(raw_feast),c("H_H","Unknown")),
  "The selected FEAST file must have 15 sinks and H_H/Unknown columns.")
FEAST_ALIASES <- setNames(rec_ids,paste0(rec_ids,"_",sub("_[123]$","",rec_ids)))
need(!anyDuplicated(rownames(raw_feast)) &&
  setequal(rownames(raw_feast),names(FEAST_ALIASES)),"FEAST sink names do not match the validated alias map.")
raw_feast <- raw_feast[match(names(FEAST_ALIASES),rownames(raw_feast)),,drop=FALSE]
need(all(is.finite(as.matrix(raw_feast))) && all(as.matrix(raw_feast)>=0) &&
  all(as.matrix(raw_feast)<=1) && max(abs(rowSums(raw_feast)-1))<1e-12,
  "Invalid FEAST fractions or contribution sums.")
feast_counts <- read_tsv(COUNT_FILE,col_types=cols(.default=col_character()),show_col_types=FALSE)
need(nrow(feast_counts)==308L && !anyDuplicated(feast_counts$vOTU) &&
  setequal(feast_counts$vOTU,votu$vOTU),"The pooled-H count input must use the same 308 vOTUs.")
feast_counts <- feast_counts[match(votu$vOTU,feast_counts$vOTU),]
fc <- to_numeric(feast_counts,c("H",rec_ids))
root_counts <- to_numeric(votu,paste0("raw_counts_",all_ids));colnames(root_counts)<-all_ids
need(all(fc==floor(fc)) && all(root_counts==floor(root_counts)),"Noninteger raw counts.")
need(all(fc[,"H"]==rowSums(root_counts[,c("H_1","H_2"),drop=FALSE])) &&
  all(fc[,rec_ids]==root_counts[,rec_ids]),"Merged H or recipient counts differ from the validated root data.")
feast_sample <- data.frame(sample_id=unname(FEAST_ALIASES),
  FEAST_source_ID=names(FEAST_ALIASES),H_H=raw_feast$H_H,Unknown=raw_feast$Unknown,
  H_percent=100*raw_feast$H_H,contribution_sum=rowSums(raw_feast)) |>
  left_join(recipient_metadata |> select(sample_id,group,preservation),by="sample_id")
need(nrow(feast_sample)==15L && !anyNA(feast_sample),"Exact FEAST sample join failed.")
feast_sample$storage <- factor(feast_sample$preservation,levels=c("Frozen","Lyophilized"))
feast_sample$group <- factor(as.character(feast_sample$group),levels=rev(groups))
feast_sample$replicate <- as.integer(sub("^.*_","",feast_sample$sample_id))
write_csv(feast_sample,"FEAST_H_contribution_15recipients.csv")
write_csv(data.frame(FEAST_source_ID=names(FEAST_ALIASES),sample_id=unname(FEAST_ALIASES)),
  "FEAST_exact_alias_mapping.csv")
summaryB <- feast_sample |> group_by(storage,group) |> summarise(n=n(),
  mean_fraction=mean(H_H),sample_SD_fraction=sd(H_H),mean_percent=mean(H_percent),
  sample_SD_percent=sd(H_percent),.groups="drop") |>
  mutate(lower=mean_percent-sample_SD_percent,upper=mean_percent+sample_SD_percent)
summaryB <- summaryB[match(groups,as.character(summaryB$group)),]
need(all(summaryB$n==3L),"FEAST summaries must contain three actual mice per group.")
prior_feast <- read_csv(file.path(PRIOR,"11_FEAST_H_contribution_per_sample.csv"),show_col_types=FALSE)
prior_feast <- prior_feast[match(rec_ids,prior_feast$sample_id),]
need(identical(feast_sample$sample_id,rec_ids) &&
  max(abs(feast_sample$H_H-prior_feast$FEAST_H_contribution))<1e-12,
  "FEAST individual values disagree with the verified result.")
prior_summary <- read_csv(file.path(PRIOR,"12_FEAST_H_contribution_group_summary.csv"),show_col_types=FALSE) |>
  filter(Metric=="FEAST_H_contribution")
prior_summary <- prior_summary[match(groups,prior_summary$group),]
need(max(abs(summaryB$mean_fraction-prior_summary$mean))<1e-12 &&
  max(abs(summaryB$sample_SD_fraction-prior_summary$SD))<1e-12,
  "FEAST means or sample SD disagree with prior validated values.")
write_csv(summaryB,"FEAST_group_mean_SD.csv")

# Plotting: true coordinates/contributions; fixed vertical offsets only in Panel B.
base_theme <- theme_classic(base_size=9.5,base_family="Arial") +
  theme(axis.text=element_text(color="black",size=9),
    axis.title=element_text(color="black",size=10),
    axis.line=element_line(color="black",linewidth=.4),
    axis.ticks=element_line(color="black",linewidth=.4),
    plot.title=element_text(face="bold",size=11,hjust=0,color="black"),
    plot.tag=element_text(face="bold",size=14,hjust=0,vjust=1),
    plot.tag.position="topleft",plot.tag.location="margin",
    plot.margin=margin(8,9,8,8),panel.grid=element_blank(),
    plot.background=element_rect(fill="white",color=NA),
    panel.background=element_rect(fill="white",color=NA),
    legend.background=element_blank(),legend.key=element_blank(),
    legend.title=element_blank(),legend.text=element_text(size=8.5))
stat_text <- sprintf("Recipient mice only (n = 15)\nPERMANOVA: R\u00b2 = %.3f, P = %.4f\nPERMDISP: P = %.4f",
  values[["PERMANOVA_R2"]],values[["PERMANOVA_P"]],values[["PERMDISP_P"]])
pA <- ggplot(pcoa,aes(PCoA1,PCoA2)) +
  geom_hline(yintercept=0,color="#D8D8D8",linetype="dashed",linewidth=.3) +
  geom_vline(xintercept=0,color="#D8D8D8",linetype="dashed",linewidth=.3) +
  geom_point(aes(color=group,shape=type),size=2.7) +
  geom_text_repel(data=pcoa[pcoa$group=="H",],aes(label=sample_id),
    size=2.8,family="Arial",color=colors[["H"]],seed=seed,
    box.padding=.25,point.padding=.18,min.segment.length=0,
    max.overlaps=Inf,show.legend=FALSE) +
  scale_color_manual(values=colors,breaks=c(groups,"H"),labels=c(groups,"H reference")) +
  scale_shape_manual(values=c("Recipient mouse"=16,"H technical reference"=18)) +
  guides(color=guide_legend(nrow=2,byrow=TRUE,
    override.aes=list(shape=c(rep(16,5),18),size=2.7)),shape="none") +
  scale_x_continuous(expand=expansion(mult=.11)) +
  scale_y_continuous(expand=expansion(mult=c(.10,.18))) +
  annotate("text",x=Inf,y=Inf,label=stat_text,hjust=1.02,vjust=1.05,
    size=2.45,lineheight=1.12,color="#222222",family="Arial") +
  coord_equal() + base_theme +
  theme(legend.position="bottom",legend.margin=margin(2,0,0,0)) +
  labs(title="Bray\u2013Curtis PCoA",tag="A",x=sprintf("PCoA1 (%.2f%%)",axis_pct[1]),
    y=sprintf("PCoA2 (%.2f%%)",axis_pct[2]))

# Never truncate SD endpoints. All observed endpoints happen to lie within 0-100%.
need(all(summaryB$lower>=0 & summaryB$upper<=100),
  "True mean ± SD extends beyond the requested 0-100% range; review axis policy rather than clipping.")
pB <- ggplot() +
  geom_segment(data=summaryB,aes(x=0,xend=mean_percent,y=group,yend=group,color=group),
    linewidth=.65,show.legend=FALSE) +
  geom_errorbar(data=summaryB,aes(xmin=lower,xmax=upper,y=group),orientation="y",
    width=.15,linewidth=.45,color="black",show.legend=FALSE)
vertical_offsets <- c(-.18,.12,.23)
for(i in 1:3) {
  pB <- pB + geom_point(data=feast_sample[feast_sample$replicate==i,],
    aes(x=H_percent,y=group,color=group),position=position_nudge(y=vertical_offsets[i]),
    shape=16,size=1.95,alpha=.95,show.legend=FALSE)
}
pB <- pB + geom_point(data=summaryB,aes(x=mean_percent,y=group),shape=18,
    size=3.3,color="black",show.legend=FALSE) +
  scale_color_manual(values=colors) +
  scale_x_continuous(limits=c(0,100),breaks=seq(0,100,20),expand=expansion(mult=0)) +
  scale_y_discrete(drop=TRUE,expand=expansion(add=.45)) +
  facet_grid(storage~.,scales="free_y",space="free_y") + base_theme +
  theme(legend.position="none",strip.background=element_blank(),
    strip.text.y=element_text(size=9,face="bold",angle=90),
    panel.spacing.y=grid::unit(.7,"lines")) +
  labs(title="FEAST donor H contribution",tag="B",y=NULL,
    x="FEAST-estimated donor H\ncontribution (%)")

buildA <- ggplot_build(pA);buildB <- ggplot_build(pB)
need(nrow(buildA$data[[3]])==17L &&
  max(abs(buildA$data[[3]]$x-pcoa$PCoA1))<1e-12 &&
  max(abs(buildA$data[[3]]$y-pcoa$PCoA2))<1e-12,"Panel A point values/count mismatch.")
actual_B <- bind_rows(lapply(3:5,function(i)buildB$data[[i]]))
need(nrow(actual_B)==15L && max(abs(sort(actual_B$x)-sort(feast_sample$H_percent)))<1e-12,
  "Panel B does not display all 15 unchanged actual contributions.")
need(nrow(buildB$data[[6]])==5L &&
  max(abs(sort(buildB$data[[6]]$x)-sort(summaryB$mean_percent)))<1e-12,
  "Panel B means are not the actual five group means.")
write_qa(data.frame(sample_id=feast_sample$sample_id,group=feast_sample$group,
  x_percent=feast_sample$H_percent,vertical_offset=vertical_offsets[feast_sample$replicate]),
  "Panel_B_individual_plot_data.csv")
write_qa(data.frame(sample_id=pcoa$sample_id,group=pcoa$group,type=pcoa$type,
  x=pcoa$PCoA1,y=pcoa$PCoA2),"Panel_A_individual_plot_data.csv")
write_qa(data.frame(layer=rep(3:5,each=5),actual_B),"Panel_B_built_individual_points.csv")
write_qa(data.frame(buildB$data[[6]]),"Panel_B_built_mean_points.csv")
write_qa(data.frame(buildB$data[[2]]),"Panel_B_built_SD_errorbars.csv")
fig <- wrap_plots(list(pA,pB),ncol=2,widths=c(1.15,.85))
specs <- list(list(name="Figure_AB_PCoA_FEAST_Lollipop",plot=fig,w=8.4,h=4.8),
  list(name="Figure_A_PCoA_17samples",plot=pA,w=6.5,h=5.2),
  list(name="Figure_B_FEAST_Lollipop_15recipients",plot=pB,w=5,h=4.8))
for(s in specs) {
  ggsave(file.path(OUT,paste0(s$name,".pdf")),s$plot,width=s$w,height=s$h,
    units="in",device=cairo_pdf,family="Arial",bg="white")
  ggsave(file.path(OUT,paste0(s$name,".png")),s$plot,width=s$w,height=s$h,
    units="in",device=ragg::agg_png,dpi=600,bg="white",limitsize=FALSE)
}
write_csv(bind_rows(lapply(specs,function(s)data.frame(Figure=s$name,width_in=s$w,
  height_in=s$h,PNG_dpi=600,Font="Arial"))),"figure_export_specifications.csv")

legend_cn <- paste0("**图AB：整体病毒群落组成与FEAST估计供体来源贡献。** ",
  "（A）基于全部308个非冗余vOTU的rel_abun_*相对丰度，逐样本重新归一化后计算Bray–Curtis距离，并采用Lingoes校正PCoA。",
  sprintf("PCoA1和PCoA2分别解释%.3f%%和%.3f%%，分母为校正后正特征值之和。",axis_pct[1],axis_pct[2]),
  "15只受体以圆点表示；深灰色菱形为同一人源供体的H_1和H_2技术参考，仅作描述性参照。",
  "图中统计仅针对15只受体：PERMANOVA使用原始Bray–Curtis距离，PERMDISP使用Lingoes校正及组空间中位数（bias.adjust=FALSE），各9,999次置换，随机种子分别设为2026。",
  "（B）直接读取既有合并H参考FEAST的H_H比例，未重新拟合模型；H输入计数为H_1与H_2逐vOTU相加。",
  "彩色线段从0延伸至组均值，黑色实心菱形为算术平均值，水平误差线为均值±样本SD（n=3/组，SD分母n−1），小型彩色圆点为全部15只真实受体。",
  "个体点仅在纵向错开，贡献数值未改变；上部为冷冻F1/F2/FG，下部为冻干L1/L2，各分面横轴均为0–100%。",
  "不添加置信椭圆或显著性星号，不将PCoA的PERMANOVA P值用于FEAST组间比较。",
  "笼位、批次和配对信息仍未知，所有组间推断为探索性。",
  "两面板分别反映整体病毒群落组成与模型来源关联，不能直接证明供体传播、感染活性或稳定定植；Unknown并非已测定的受体背景群落。")
legend_en <- paste0("**Figure AB. Overall viral community composition and FEAST-estimated donor contribution.** ",
  "(A) Bray-Curtis distances were calculated from the rel_abun_* relative abundances of all 308 non-redundant vOTUs after within-sample normalization. PCoA used Lingoes correction. ",
  sprintf("PCoA1 and PCoA2 explain %.3f%% and %.3f%%, respectively, of the sum of positive corrected eigenvalues. ",axis_pct[1],axis_pct[2]),
  "Circles represent 15 recipients; dark gray diamonds represent H_1 and H_2, technical references from the same human donor, used descriptively only. ",
  "Statistics use only the 15 recipients: PERMANOVA uses original Bray-Curtis distances, whereas PERMDISP uses Lingoes correction and group spatial medians (bias.adjust = FALSE), with 9,999 permutations and seed 2026 for each test. ",
  "(B) H_H proportions were read from the existing FEAST pooled-H model without refitting. The H input profile is the vOTU-wise sum of H_1 and H_2 raw counts. ",
  "Colored stems extend from zero to the group arithmetic mean, black solid diamonds indicate means, horizontal error bars show mean \u00b1 sample SD (n = 3/group; n\u22121 denominator), and small colored circles show all actual mice. ",
  "Only vertical point offsets are applied; contribution values are unchanged. Frozen groups F1/F2/FG appear above lyophilized groups L1/L2, with a shared 0\u2013100% x-axis. ",
  "No confidence ellipses or significance stars are shown, and the PCoA PERMANOVA P value is not used for FEAST group comparisons. ",
  "Cage, batch, and pairing information remain unknown; inference is exploratory. ",
  "The panels describe community composition and model-based source association and do not demonstrate donor transmission, viral infectivity, or stable engraftment. Unknown is not a measured recipient baseline community.")
writeLines(c("# 双面板图注", "",legend_cn,"",legend_en),
  file.path(OUT,"figure_legends_CN_EN.md"),useBytes=TRUE)
writeLines(legend_cn,file.path(OUT,"figure_legend_Chinese.txt"),useBytes=TRUE)
writeLines(legend_en,file.path(OUT,"figure_legend_English.txt"),useBytes=TRUE)

hash_after <- tools::md5sum(protected)
integrity <- data.frame(Path=protected,MD5_before=unname(hash_before),MD5_after=unname(hash_after),
  Unchanged=unname(hash_before)==unname(hash_after))
need(all(integrity$Unchanged),"A protected source/prior file changed during this task; review before delivery.")
write_qa(integrity,"original_file_integrity.csv")
validation <- c("# 样本ID与结果验证报告", "",
  "R 4.4.1真实执行；使用已明确选定的根目录votu_master.tsv及既有合并H FEAST结果。所有新文件仅写入Figure_AB_PCoA_FEAST_Lollipop。", "",
  "308个唯一vOTU，17个相对丰度样本；只使用rel_abun_*计算Bray–Curtis，没有伪计数、预筛选或模拟观测。归一化列和为1。", "",
  "17个样本全部进入PCoA；15只受体进入统计与FEAST棒棒糖图，五组各3只。H_1/H_2为同一供体技术参考，未进入处理组显著性检验。笼位、批次和配对保留未知状态。", "",
  sprintf("与已有坐标逐项比较的最大误差为%.3g；八项统计/解释率/校正常数与已有完整精度表的最大误差为%.3g，阈值为1e−12。",max(abs(as.matrix(pcoa[,c("PCoA1","PCoA2")])-as.matrix(prior_pc[,c("PCoA1","PCoA2")]))),max(abs(values-prior_values))), "",
  sprintf("PCoA1=%.9f%%，PCoA2=%.9f%%；Lingoes常数=%.12f。PERMANOVA pseudo-F=%.9f、R²=%.9f、P=%.4f；PERMDISP F=%.9f、P=%.4f。",axis_pct[1],axis_pct[2],ord$ac,values[["PERMANOVA_pseudo_F"]],values[["PERMANOVA_R2"]],values[["PERMANOVA_P"]],values[["PERMDISP_F"]],values[["PERMDISP_P"]]), "",
  "FEAST的引号表头按quote='\"'读取，H_H/Unknown两列及15行核验通过。别名完全复用已验证规则：F1_1_F1→F1_1，依此使用显式完整映射；不按行号或组名猜测连接。每行H_H+Unknown≈1。", "",
  "FEAST原始输入的H计数逐项等于根目录H_1+H_2；15受体计数也逐项相同。组均值与样本SD均从三只真实小鼠计算，并与先前汇总完整精度一致。FEAST模型未重新拟合，不使用phase1分别建模版本。", "",
  "模板修正：移除未证实的独立小鼠假设；修正FEAST引号读取和别名；由宽泛容差改为完整精度1e−12核验并在不一致时停止；不预先四舍五入轴解释率；不裁剪真实SD；使用ggplot2 4兼容的水平geom_errorbar；使用Arial及Cairo矢量输出。", "",
  "Panel B纵向偏移为−0.18、+0.12、+0.23，仅控制每组3点可见性；横向贡献比例不变。全部15点和五个真实均值已通过ggplot_build核验。", "",
  sprintf("%d个原文件在执行前后MD5相同，包括Desktop模板、FEAST、既有β结果及α结果。",nrow(integrity)), "",
  "PDF使用Cairo矢量输出，PNG使用ragg的600dpi输出；最终PDF/PNG视觉检查及独立数值核验记录另存qa。")
writeLines(validation,file.path(OUT,"sample_ID_and_results_validation_report.md"),useBytes=TRUE)
writeLines(c("# Figure AB", "", "运行：", "",
  "`& 'D:/Program Files/R/R-4.4.1/bin/Rscript.exe' 'G:/2026_ME/codex_result2/Figure_AB_PCoA_FEAST_Lollipop/Figure_AB_BrayCurtis_PCoA_FEAST_Lollipop.R'`", "",
  "依赖：vegan、readr、dplyr、ggplot2、ggrepel、patchwork、ragg、jsonlite。输入路径及对先前统计表的严格核验已在R脚本中固定；无FEAST重新拟合调用。", "",
  "双面板宽度8.4英寸、高度4.8英寸，布局宽度比例1.15:0.85。单独A为6.5×5.2英寸，单独B为5.0×4.8英寸。所有PNG为600dpi，PDF为嵌入Arial字体的矢量文件。", "",
  "每组FEAST真实样本值、均值和样本SD及PCoA坐标/统计量保存为CSV；中英文图注见figure_legends_CN_EN.md；样本映射与核验见sample_ID_and_results_validation_report.md。", "",
  "所有组间推断为探索性，受体笼位/批次/配对仍未知；H技术参考不作为独立供体。"),
  file.path(OUT,"README.md"),useBytes=TRUE)
capture.output(sessionInfo(),file=file.path(OUT,"R_sessionInfo.txt"))
write_json(list(R_version=as.character(getRversion()),vOTUs=308,samples_PCoA=17,
  recipients_FEAST=15,group_n=as.list(table(recipient_metadata$group)),
  PCoA_statistics=statistics_table,Mean_SD=summaryB,FEAST_refit=FALSE,
  source_aliases=as.list(FEAST_ALIASES),color_palette=as.list(colors),
  Panel_widths=c(1.15,.85),x_values_unaltered=TRUE,H_excluded_from_inference=TRUE,
  Actual_PERMANOVA_permutations=nrow(attr(perm,"F.perm")),
  Actual_PERMDISP_permutations=length(bd_test$perm),
  source_files_unchanged=all(integrity$Unchanged)),
  file.path(QA,"numerical_validation.json"),pretty=TRUE,auto_unbox=TRUE,na="null",digits=16)
files <- list.files(OUT,recursive=TRUE,full.names=TRUE)
files <- files[!dir.exists(files) & basename(files)!="output_manifest.csv"]
write_csv(data.frame(File=substring(files,nchar(OUT)+2),Path=files,Bytes=file.info(files)$size,
  MD5=unname(tools::md5sum(files))),"output_manifest.csv")
cat("Figure AB created from real data; 17 PCoA samples, 15 FEAST recipients; originals unchanged.\n")
print(values);print(summaryB)
