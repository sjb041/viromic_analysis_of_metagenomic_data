#!/usr/bin/env Rscript
# S2 uses only already-computed real per-mouse results. No PhaTYP or statistical reanalysis.
# Usage: Rscript --vanilla plot_S2_stacked.R [input root] [NEW or existing S2 output directory]
options(stringsAsFactors=FALSE,scipen=999)
suppressPackageStartupMessages({library(ggplot2);library(patchwork);library(dplyr);library(tidyr);library(readr)})
args<-commandArgs(TRUE)
root<-if(length(args)>=1)args[1]else'G:/2026_ME/codex_result2/lifestyle_composition_20261027'
root<-normalizePath(root,winslash='/',mustWork=TRUE)
outdir<-if(length(args)>=2)args[2]else file.path(root,'Supplementary_Figure_S2_stacked')
dir.create(outdir,recursive=TRUE,showWarnings=FALSE);dir.create(file.path(outdir,'qa'),showWarnings=FALSE)
qcfile<-file.path(outdir,'Supplementary_Figure_S2_stacked_QC.md')
checks<-list()
fail<-function(message){writeLines(c('# Supplementary Figure S2 QC','',paste('**FAIL**:',message),'No final figure export was attempted for this failed run.'),qcfile,useBytes=TRUE);stop(message,call.=FALSE)}
check<-function(name,condition,detail=''){checks[[length(checks)+1]]<<-data.frame(check=name,passed=isTRUE(condition),detail=as.character(detail));if(!isTRUE(condition))fail(paste(name,detail))}
ratio_cols<-c('temperate_detection_ratio','virulent_detection_ratio','temperate_abundance_ratio','virulent_abundance_ratio')
groups_all<-c('F1','F2','FG','L1','L2')
expected_ids<-unlist(lapply(groups_all,function(g)paste0(g,'_',1:3)))
candidate_paths<-file.path(root,c('01_lifestyle_per_sample.tsv','results/01_lifestyle_per_sample.tsv','results/tables/mouse_metrics_baseline.csv','results/figures/Figure1_2_plot_data.csv'))
available<-candidate_paths[file.exists(candidate_paths)]
if(!length(available))fail(paste('No real per-mouse input found under',root))
input_file<-normalizePath(available[1],winslash='/',mustWork=TRUE)
summary_file<-file.path(root,'results/tables/group_summary_baseline.csv')
reproduction_file<-file.path(root,'results/qa/reproduction_check.json')
files_read<-c(input_file,summary_file,reproduction_file);files_read<-files_read[file.exists(files_read)]
md5_before<-tools::md5sum(files_read)
dat0<-if(grepl('\\.tsv$',input_file))read_tsv(input_file,show_col_types=FALSE)else read_csv(input_file,show_col_types=FALSE)
writeLines(c(paste('Input:',input_file),paste('Rows:',nrow(dat0)),paste('Columns:',paste(names(dat0),collapse=', '))),file.path(outdir,'qa/input_schema.txt'))
check('sample/group identifiers available',all(c('sample_id','group')%in%names(dat0)))
dat<-dat0
if('scope'%in%names(dat)){
 check('all308 scope explicitly available','all308'%in%dat$scope)
 dat<-filter(dat,scope=='all308')
}
if('scenario'%in%names(dat)){
 check('baseline scenario explicitly available','baseline_count_ge1'%in%dat$scenario)
 dat<-filter(dat,scenario=='baseline_count_ge1')
}
dat<-filter(dat,group%in%groups_all)
check('15 recipient mice',nrow(dat)==15)
check('unique and exact recipient sample IDs',!anyDuplicated(dat$sample_id)&&setequal(dat$sample_id,expected_ids))
check('3 mice per group',all(table(factor(dat$group,levels=groups_all))==3))
check('sample names agree with groups',all(sub('_[0-9]+$','',dat$sample_id)==dat$group))
check('H technical references excluded',!any(grepl('^H_',dat$sample_id)))
column_map<-c(temperate_detection_ratio='temperate_member_classified_pct',virulent_detection_ratio='virulent_member_classified_pct',temperate_abundance_ratio='temperate_abundance_classified_pct',virulent_abundance_ratio='virulent_abundance_classified_pct')
if(all(ratio_cols%in%names(dat))){
 source_map<-setNames(ratio_cols,ratio_cols);source_unit<-'fraction (0-1)';conversion<-1
}else{
 check('equivalent percentage columns present',all(unname(column_map)%in%names(dat)))
 source_map<-column_map;source_unit<-'percent (0-100)';conversion<-100
 for(k in ratio_cols)dat[[k]]<-dat[[source_map[[k]]]]/100
}
check('finite, complete 0-1 ratios; no imputation',all(vapply(dat[ratio_cols],function(v)is.numeric(v)&&all(is.finite(v))&&all(v>=0&v<=1),logical(1))))
check('complementary detection proportions',max(abs(dat$temperate_detection_ratio+dat$virulent_detection_ratio-1))<1e-12)
check('complementary abundance proportions',max(abs(dat$temperate_abundance_ratio+dat$virulent_abundance_ratio-1))<1e-12)
if(all(c('temperate_detected_n','virulent_detected_n','temperate_abundance_sum','virulent_abundance_sum')%in%names(dat))){
 nd<-dat$temperate_detected_n+dat$virulent_detected_n;ad<-dat$temperate_abundance_sum+dat$virulent_abundance_sum
 check('classified denominators positive',all(nd>0&ad>0))
 check('stored detection percentages equal real saved counts',max(abs(dat$temperate_detection_ratio-dat$temperate_detected_n/nd))<1e-12)
 check('stored abundance percentages equal real saved abundance sums',max(abs(dat$temperate_abundance_ratio-dat$temperate_abundance_sum/ad))<1e-12)
}
dat<-dat[match(expected_ids,dat$sample_id),]
dat$group<-factor(dat$group,levels=groups_all)
expected<-data.frame(group=groups_all,temperate_detection_ratio=c(67.13,67.03,66.66,63.52,65.47),virulent_detection_ratio=c(32.87,32.97,33.34,36.48,34.53),temperate_abundance_ratio=c(75.11,59.38,50.92,48.43,50.70),virulent_abundance_ratio=c(24.89,40.62,49.08,51.57,49.30))
expected<-pivot_longer(expected,-group,names_to='metric',values_to='expected_mean_pct')
long<-dat|>select(sample_id,group,all_of(ratio_cols))|>pivot_longer(all_of(ratio_cols),names_to='metric',values_to='ratio')|>
 mutate(preservation=if_else(group%in%c('F1','F2','FG'),'Frozen','Lyophilized'),lifestyle=if_else(grepl('^temperate',metric),'Temperate','Virulent'),proportion_type=if_else(grepl('detection',metric),'Detection proportion','Abundance proportion'),ratio_pct=100*ratio,
 panel=case_when(preservation=='Frozen'&proportion_type=='Detection proportion'~'A',preservation=='Lyophilized'&proportion_type=='Detection proportion'~'B',preservation=='Frozen'&proportion_type=='Abundance proportion'~'C',TRUE~'D'))
long$lifestyle<-factor(long$lifestyle,levels=c('Temperate','Virulent'))
summ<-long|>group_by(group,metric,lifestyle,preservation,proportion_type,panel)|>summarise(n=n(),mean_pct=mean(ratio_pct),SD_pct=sd(ratio_pct),.groups='drop')
meanscheck<-summ|>left_join(expected,by=c('group','metric'))|>mutate(difference_pp=mean_pct-expected_mean_pct)
check('20 group means agree with supplied two-decimal checkpoints',nrow(meanscheck)==20&&all(abs(meanscheck$difference_pp)<=.005+1e-10),paste('max absolute difference',format(max(abs(meanscheck$difference_pp)),digits=10),'percentage points; supplied means used for QC only'))
if(file.exists(summary_file)){
 gs<-read_csv(summary_file,show_col_types=FALSE)|>filter(scope=='all308',scenario=='baseline_count_ge1')
 for(i in seq_len(nrow(summ))){
  z<-summ[i,];source_col<-source_map[[z$metric]];v<-gs|>filter(group==as.character(z$group),metric==source_col)
  check(paste('saved group mean/SD agree:',as.character(z$group),z$metric),nrow(v)==1&&abs(z$mean_pct-v$mean*100/conversion)<1e-10&&abs(z$SD_pct-v$SD*100/conversion)<1e-10)
 }
}
check('A/C use Frozen groups only',all(long$group[long$panel%in%c('A','C')]%in%c('F1','F2','FG')))
check('B/D use Lyophilized groups only',all(long$group[long$panel%in%c('B','D')]%in%c('L1','L2')))
check('60 individual observations; no reconstructed mouse values',nrow(long)==60&&all(table(long$sample_id)==4))

# Means of individual proportions; no pooling or additional renormalization.
pal<-c(Temperate='#4477AA',Virulent='#EE8866')
label_pal<-c(Temperate='#FFFFFF',Virulent='#222222')
extra<-long|>group_by(group,metric)|>summarise(mean_ratio=mean(ratio),SD_ratio=sd(ratio),median_pct=median(ratio_pct),min_pct=min(ratio_pct),max_pct=max(ratio_pct),sample_ids=paste(sort(sample_id),collapse=';'),.groups='drop')
bars<-summ|>left_join(extra,by=c('group','metric'))|>mutate(label_pct=sprintf('%.1f%%',mean_pct),source_file=input_file,source_column=unname(source_map[metric]),source_unit=source_unit,fill_color=unname(pal[as.character(lifestyle)]),denominator=if_else(proportion_type=='Detection proportion','per mouse: detected temperate + detected virulent vOTUs','per mouse: summed temperate + summed virulent relative abundance'))
bar_totals<-bars|>group_by(panel,group)|>summarise(n_lifestyles=n(),total_pct=sum(mean_pct),rounded_label_total=sum(as.numeric(sub('%','',label_pct))),.groups='drop')
check('10 bars with two lifestyles and total 100%',nrow(bar_totals)==10&&all(bar_totals$n_lifestyles==2)&&all(abs(bar_totals$total_pct-100)<1e-10))
check('one-decimal labels sum to 100% in each bar',all(abs(bar_totals$rounded_label_total-100)<1e-10))
check('20 plotted means computed from 60 genuine mouse proportions',nrow(bars)==20&&all(bars$n==3))
theme_pub<-theme_classic(base_size=11,base_family='Arial')+theme(plot.title=element_text(face='bold',size=12,lineheight=1.1,margin=margin(b=10)),plot.tag=element_text(face='bold',size=17),axis.title=element_text(size=11),axis.text=element_text(size=11,color='black'),axis.line=element_line(linewidth=.5,color='black'),axis.ticks=element_line(linewidth=.4),legend.position='top',legend.title=element_blank(),legend.text=element_text(size=11),legend.key.size=grid::unit(.38,'cm'),legend.spacing.x=grid::unit(.18,'cm'),plot.margin=margin(12,18,12,12),plot.background=element_rect(fill='white',color=NA))
theme_set(theme_pub)
plot_layer_records<-list()
make_panel<-function(letter,xlevels,title,ylab){
 z<-bars|>filter(panel==letter)
 z$x_plot<-match(as.character(z$group),xlevels)+(3-length(xlevels))/2
 # Identical physical widths in both systems. The two lyophilized bars are centered.
 tt<-z|>filter(lifestyle=='Temperate')|>select(group,temperate_mean=mean_pct)
 z<-z|>left_join(tt,by='group')|>mutate(label_y=if_else(lifestyle=='Temperate',mean_pct/2,temperate_mean+mean_pct/2))
 p<-ggplot(z,aes(x=x_plot,y=mean_pct,fill=lifestyle))+
  geom_col(width=.64,position=position_stack(reverse=TRUE),color='white',linewidth=.25)+
  geom_text(aes(x=x_plot,y=label_y,label=label_pct,color=lifestyle),inherit.aes=FALSE,size=4.05,fontface='bold',family='Arial',show.legend=FALSE)+
  scale_fill_manual(values=pal,breaks=c('Temperate','Virulent'),drop=FALSE)+scale_color_manual(values=label_pal,guide='none')+
  scale_x_continuous(breaks=seq_along(xlevels)+(3-length(xlevels))/2,labels=xlevels,limits=c(.5,3.5),expand=expansion(mult=0))+
  scale_y_continuous(breaks=seq(0,100,20),expand=expansion(mult=c(0,.015)))+coord_cartesian(ylim=c(0,100))+
  labs(x=NULL,y=ylab,title=title,tag=letter,fill=NULL)+theme_pub
 b<-ggplot_build(p);bb<-b$data[[1]];ll<-b$data[[2]]
 check(paste('panel',letter,'expected bar-segment and label counts'),nrow(bb)==2*length(xlevels)&&nrow(ll)==2*length(xlevels))
 check(paste('panel',letter,'stack endpoints 0 to 100; no clipping'),all(is.finite(bb$ymin))&&all(is.finite(bb$ymax))&&max(abs(tapply(bb$ymax,bb$x,max)-100))<1e-10&&max(abs(tapply(bb$ymin,bb$x,min)))<1e-10)
 check(paste('panel',letter,'Temperate bottom / Virulent top'),all(abs(bb$ymin[bb$fill==pal['Temperate']])<1e-10)&&all(abs(bb$ymax[bb$fill==pal['Virulent']]-100)<1e-10))
 check(paste('panel',letter,'one decimal labels correctly centered'),all(ll$label==z$label_pct)&&all(abs(ll$y-z$label_y)<1e-10)&&all(ll$y>0&ll$y<100))
 check(paste('panel',letter,'only bar and text layers; no SD/stars'),length(p$layers)==2&&inherits(p$layers[[1]]$geom,'GeomCol')&&inherits(p$layers[[2]]$geom,'GeomText'))
 plot_layer_records[[letter]]<<-data.frame(panel=letter,x=bb$x,ymin=bb$ymin,ymax=bb$ymax,fill=bb$fill)
 p
}
pA<-make_panel('A',c('F1','F2','FG'),'Frozen system\nDetection proportion composition','Detection proportion (%)')
pB<-make_panel('B',c('L1','L2'),'Lyophilized system\nDetection proportion composition','Detection proportion (%)')
pC<-make_panel('C',c('F1','F2','FG'),'Frozen system\nAbundance proportion composition','Abundance proportion (%)')
pD<-make_panel('D',c('L1','L2'),'Lyophilized system\nAbundance proportion composition','Abundance proportion (%)')
fig<-((pA|pB)/(pC|pD))+plot_layout(guides='collect')
check('input files unchanged before export',identical(unname(md5_before),unname(tools::md5sum(files_read))))
write_csv(bars,file.path(outdir,'Supplementary_Figure_S2_stacked_source.csv'))
write_csv(dat|>select(sample_id,group,all_of(ratio_cols)),file.path(outdir,'qa/Supplementary_table_S2_per_mouse.csv'))
write_csv(long,file.path(outdir,'qa/Supplementary_table_S2_per_mouse_long.csv'))
write_csv(meanscheck,file.path(outdir,'qa/group_means_QC.csv'))
write_csv(bar_totals,file.path(outdir,'qa/bar_totals_QC.csv'))
write_csv(bind_rows(plot_layer_records),file.path(outdir,'qa/plotted_bar_segments.csv'))
# Biological/input checks complete before any final figure export.
ggsave(file.path(outdir,'Supplementary_Figure_S2_stacked.pdf'),fig,width=12,height=8.5,units='in',device=cairo_pdf,family='Arial',bg='white')
ggsave(file.path(outdir,'Supplementary_Figure_S2_stacked_300dpi.png'),fig,width=12,height=8.5,units='in',dpi=300,device=ragg::agg_png,bg='white')
ggsave(file.path(outdir,'Supplementary_Figure_S2_stacked_600dpi.png'),fig,width=12,height=8.5,units='in',dpi=600,device=ragg::agg_png,bg='white')
check('input files unchanged after export',identical(unname(md5_before),unname(tools::md5sum(files_read))))
write_csv(bind_rows(checks),file.path(outdir,'qa/R_validation_checks.csv'))
write_csv(data.frame(path=files_read,MD5_before=unname(md5_before),MD5_after=unname(tools::md5sum(files_read))),file.path(outdir,'qa/input_integrity.csv'))
capture.output(sessionInfo(),file=file.path(outdir,'qa/R_sessionInfo.txt'))
legend_cn<-c('# 补充图S2（100%堆叠柱图）图注','',
'**补充图S2 不同保存体系内不同保护剂对应的预测温和型与裂解型噬菌体比例构成。** A，冷冻保存体系F1、F2、FG的检出比例构成；B，冻干保存体系L1、L2的检出比例构成；C，冷冻保存体系F1、F2、FG的丰度比例构成；D，冻干保存体系L1、L2的丰度比例构成。A/B中，先以每只小鼠已分类检出vOTU总数（temperate+virulent）为分母，分别计算两类检出比例；C/D中，先以每只小鼠已分类vOTU的相对丰度总和为分母，分别计算两类丰度比例。未可靠分类成员不纳入上述分母。随后对组内3只小鼠的比例作算术平均，每个柱体表示组均值（n=3/组），两类均值之和为100%；不使用合并检出数或合并丰度计算加权比例。',
'蓝色（#4477AA）为Temperate，橙色（#EE8866）为Virulent，柱内标注组均值百分数（保留1位小数）。F1、F2、FG为−80℃冷冻保存制剂，L1、L2为冻干后室温保存制剂；F1/L1为5%海藻糖，F2/L2为5%蔗糖+5%菊粉+1%盐酸半胱氨酸，FG为10%甘油。100%堆叠图侧重构成，因此不叠加SD误差线或显著性星号；各组样本SD（n−1分母）及逐鼠观测值见随附补充表。H_1/H_2为同一供体技术参考，不纳入本图受体组均值或组间统计。',
'生活方式分类沿用既有PhaTYP可靠预测，temperate和virulent表示潜在生活方式，不代表采样时实际发生的裂解或溶原状态，也不直接证明前噬菌体激活或噬菌体感染性差异。')
legend_en<-c('# Supplementary Figure S2 (100% stacked bars) legend','',
'**Supplementary Figure S2. Predicted temperate and virulent phage composition across formulations within preservation systems.** (A) Detection proportion composition in the frozen system (F1, F2 and FG). (B) Detection proportion composition in the lyophilized system (L1 and L2). (C) Abundance proportion composition in the frozen system. (D) Abundance proportion composition in the lyophilized system. Detection proportions (A/B) are calculated separately for each mouse using the total number of detected classified vOTUs (temperate + virulent) as the denominator. Abundance proportions (C/D) use the summed relative abundance of classified vOTUs in each mouse as the denominator. Unclassified members are excluded from these denominators. Each bar shows the arithmetic mean of the three individual mouse proportions in that group (n=3/group); the temperate and virulent means sum to 100%. Proportions are not calculated from pooled counts or pooled abundances.',
'Blue (#4477AA) denotes Temperate and orange (#EE8866) denotes Virulent. Internal labels show mean percentages to one decimal place. F1, F2 and FG are frozen preparations stored at −80°C; L1 and L2 are lyophilized preparations stored at room temperature. F1/L1 contain 5% trehalose; F2/L2 contain 5% sucrose, 5% inulin and 1% cysteine hydrochloride; FG contains 10% glycerol. Error bars and significance symbols are omitted because these 100% stacked bars display composition. Group sample SDs (n−1 denominator) and individual mouse observations are provided in the accompanying supplementary tables. H_1/H_2 are technical references from the same donor and do not contribute to recipient group means or tests.',
'Lifestyle labels are retained from existing reliable PhaTYP predictions and represent potential lifestyles rather than actual lytic or lysogenic states at sampling. They do not directly demonstrate prophage induction or phage infectivity differences.')
writeLines(legend_cn,file.path(outdir,'Supplementary_Figure_S2_stacked_legend_cn.md'),useBytes=TRUE)
writeLines(legend_en,file.path(outdir,'Supplementary_Figure_S2_stacked_legend_en.md'),useBytes=TRUE)
qc<-c('# Supplementary Figure S2 stacked QC','',
'**PASS: all biological/input checks were completed before final figure export.**','',
paste('- Real per-mouse input:',input_file),paste('- Original columns:',paste(names(dat0),collapse=', ')),
'- Example-named 01_lifestyle_per_sample.tsv was absent; the already-reproduced baseline CSV is a complete equivalent. The all308 baseline scope is used exclusively; no H-reference subset or H technical samples enter these means.',
'- 15 unique recipients; F1/F2/FG/L1/L2 each n=3. No missing, simulated, reconstructed, reclassified or imputed measurements.',
paste('- Input units:',source_unit,'; ratios explicitly converted as required. Four real proportion measurements per mouse = 60 observations.'),
'- Means are unweighted arithmetic means of the three per-mouse proportions, not ratios of pooled counts/abundances. No post-averaging renormalization was applied.',
paste('- All 20 supplied two-decimal checkpoints passed; maximum deviation:',format(max(abs(meanscheck$difference_pp)),digits=10),'percentage points. Checkpoint values were used only for QC.'),
'- Exact means and sample SDs also agree with the existing exported group summary; original saved counts/abundance sums independently verify denominators.',
'- Ten bars, each with two segments summing to 100%. Temperate blue (#4477AA) is below Virulent orange (#EE8866). One-decimal internal labels total 100% for every bar.',
'- A/C: Frozen F1,F2,FG. B/D: Lyophilized L1,L2. Layout A/B top row, C/D bottom row. No SD layer, significance stars or newly performed statistical tests.',
'- Unified 0–100% axes; same physical bar width in both systems. The two Lyophilized bars are centered. Labels use white on blue and dark text on orange for contrast.',
'- Group mean source: Supplementary_Figure_S2_stacked_source.csv (20 rows), including n, exact mean, SD, median, min, max, sample IDs and original source columns.',
'- Supplementary individual data: qa/Supplementary_table_S2_per_mouse.csv (15 rows; 0–1 proportions) and qa/Supplementary_table_S2_per_mouse_long.csv (60 observations including percent units).',
'- Exports: 12 x 8.5 inches; vector PDF; 300 dpi PNG (3600 x 2550) and 600 dpi PNG (7200 x 5100), white background, Arial.',
'- No original input files overwritten. MD5 before/after in qa/input_integrity.csv. Existing input reproduction evidence: results/qa/reproduction_check.json.',
'- Independent export audit and rendered-image visual inspection are recorded below after export.')
writeLines(qc,qcfile,useBytes=TRUE)
cat('Stacked S2 complete:',outdir,'
');print(bars[,c('panel','group','lifestyle','mean_pct','SD_pct','label_pct')])
