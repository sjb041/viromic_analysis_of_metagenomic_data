#!/usr/bin/env Rscript
# Windows R 4.4.1. All calculations use genuine inputs; no viral KO filtering.
# Rscript Figure5_analysis_and_plot.R [project_root] [output_dir]
options(stringsAsFactors=FALSE, digits=17)
invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
stopifnot(as.character(getRversion())=='4.4.1')
suppressPackageStartupMessages({library(readr);library(dplyr);library(tidyr);library(ggplot2);library(grid)})
stopifnot(requireNamespace('ragg',quietly=TRUE),requireNamespace('jsonlite',quietly=TRUE))
args<-commandArgs(trailingOnly=TRUE)
ROOT<-if(length(args))args[1]else'G:/2026_ME/codex_result2'
BASE_OUT<-if(length(args)>1)args[2]else file.path(ROOT,'Figure5_SCFA_module_final')
# Re-running creates a separate run folder, preserving previous final figures.
revise<-length(args)>2&&identical(args[3],'--revise-current-figure5')
OUT<-if(file.exists(file.path(BASE_OUT,'Figure5_ABCD_final.pdf'))&&!revise)
  file.path(BASE_OUT,paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))else BASE_OUT
dir.create(OUT,recursive=TRUE,showWarnings=FALSE);dir.create(file.path(OUT,'qa'),showWarnings=FALSE)
SCRIPT<-tryCatch(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]),error=function(e)NA_character_)
if(!is.na(SCRIPT)&&file.exists(SCRIPT)&&normalizePath(SCRIPT,winslash='/')!=normalizePath(file.path(OUT,'Figure5_analysis_and_plot.R'),winslash='/',mustWork=FALSE))
  file.copy(SCRIPT,file.path(OUT,'Figure5_analysis_and_plot.R'),overwrite=FALSE)
GROUPS<-c('F1','F2','FG','L1','L2');TRAITS<-c('acetate','propionate','butyrate')
MICE<-unlist(lapply(GROUPS,function(g)paste0(g,'_',1:3)),use.names=FALSE)
SAMPLES<-c(MICE,'H_1','H_2');FONT<-'Arial';TEXT<-'#26333C';AXIS<-'#45545F';LIGHT<-'#E7EBEF'
SCFA_COLORS<-c(acetate='#477F9B',propionate='#C18A50',butyrate='#548D74')
REF_COLORS<-c(Yes='#376B8D',No='#CFD9E2')
CHECKS<-list();BOUNDS<-list();TEXT_QC<-list()
csv<-function(d,name)write_csv(d,file.path(OUT,name),na='NA')
check<-function(name,ok,detail='') {
  CHECKS[[length(CHECKS)+1L]]<<-data.frame(Check=name,Status=if(isTRUE(ok))'PASS'else'FAIL',Detail=detail)
  csv(bind_rows(CHECKS),'qa/R_validation_checks.csv')
  if(!isTRUE(ok))stop(name,': ',detail)
}
read_data<-function(path) {
  delim<-if(tolower(tools::file_ext(path))=='tsv')'\t'else','
  read_delim(path,delim=delim,col_types=cols(.default=col_character()),name_repair='minimal',
    na=c('NA',''),progress=FALSE,show_col_types=FALSE,trim_ws=FALSE)
}
num<-function(z)if(is.numeric(z))z else as.numeric(z)
inventory<-list.files(ROOT,recursive=TRUE,full.names=TRUE)
inventory<-inventory[!grepl('/Figure5_SCFA_module_final/',gsub('\\\\','/',inventory),fixed=TRUE)]
locate<-function(relative) {
  wanted<-file.path(ROOT,relative)
  if(file.exists(wanted))return(normalizePath(wanted,winslash='/'))
  found<-inventory[basename(inventory)==basename(relative)]
  check(paste('Unambiguous source',relative),length(found)==1,paste(found,collapse=' | '))
  normalizePath(found,winslash='/')
}
P<-c(master=locate('votu_master.tsv'),annotation=locate('KEGG/metabolic_votu_annotations.tsv'),
  metadata=locate('beta_diversity_FEAST_final/01_sample_metadata.csv'),
  reference=locate('donor_votu_retention_results/H_donor_reference_votus.tsv'),
  historical_members=locate('metabolic_phage_module/results_tables/candidate_votu_membership.csv'),
  historical_scores=locate('metabolic_phage_module/results_tables/metabolic_module_score.csv'),
  historical_plotted=locate('SCFA_module_figures/plotted_data/SCFA_sample_metrics.csv'),
  historical_script=locate('metabolic_phage_module/analyze_metabolic_phage_modules.R'),
  host_metrics=locate('KEGG/metabolic_host_sample_metrics.tsv'),
  palette=locate('Figure4_H88_4panel_final/Figure4_palette_from_Figure3.csv'),
  figure3_script=locate('Figure3_Hreference_final/Figure3_stratified_20261013/Figure3_ABC_Stratified_Premium_Journal_verified.R'),
  layout_script=locate('Figure4_H88_4panel_final/Figure4_ABC_equal_layout/Figure4_ABCD_equal_layout.R'),
  old_version_audit=locate('Figure4_H88_4panel_final/Input_version_comparison.csv'))
manifest<-data.frame(Role=names(P),Path=unname(P),Bytes=file.info(P)$size,
  Modified_time=as.character(file.info(P)$mtime),MD5=unname(tools::md5sum(P)))
csv(manifest,'Figure5_source_manifest.csv')
candidate_paths<-inventory[grepl('votu_master|votu_rel_abun|metabolic_votu|candidate_votu_membership|SCFA_candidate_membership|votu_host|sample_metadata|host.*trait',basename(inventory),ignore.case=TRUE)&
  grepl('[.](tsv|csv|R|py)$',inventory,ignore.case=TRUE)]
csv(data.frame(Path=candidate_paths,Bytes=file.info(candidate_paths)$size,
  Modified_time=as.character(file.info(candidate_paths)$mtime)),'Figure5_input_search_inventory.csv')
# Protect originals and all prior Figure 3/4 and SCFA outputs by hashes and timestamps.
protected_dirs<-file.path(ROOT,c('Figure3_Hreference_final','Figure4_H88_4panel_final','SCFA_module_figures',
  'metabolic_phage_module','KEGG','donor_votu_retention_results','beta_diversity_FEAST_final'))
protected<-unique(c(unname(P),unlist(lapply(protected_dirs,function(x)list.files(x,recursive=TRUE,full.names=TRUE)))))
before<-data.frame(Path=protected,Bytes=file.info(protected)$size,Modified=file.info(protected)$mtime,
  MD5=unname(tools::md5sum(protected)))
csv(before,'qa/Original_file_MD5_before.csv')
m<-read_data(P['master']);a<-read_data(P['annotation'])
check('308 unique nonmissing master IDs',nrow(m)==308&&!anyDuplicated(m$vOTU)&&!anyNA(m$vOTU))
check('17 exact relative-abundance sample columns',setequal(grep('^rel_abun_',names(m),value=TRUE),paste0('rel_abun_',SAMPLES)))
check('No duplicate input column names',!anyDuplicated(names(m)))
cols<-paste0('rel_abun_',SAMPLES)
ab<-sapply(m[cols],num);rownames(ab)<-m$vOTU;colnames(ab)<-SAMPLES
check('No missing, infinite, nonnumeric or negative relative abundance',all(is.finite(ab))&&all(ab>=0))
totals<-colSums(ab)
check('Input fractions already sum to one',all(abs(totals-1)<=1e-8),'No repeated normalization; only percentage calculation divides by the original 308-member sum.')
csv(data.frame(Sample_ID=SAMPLES,Original_sum=totals,Input_unit='fraction (0-1)',
  Missing_n=colSums(is.na(ab)),Zero_n=colSums(ab==0),Catalog_vOTUs=nrow(ab),Renormalized=FALSE),'Figure5_abundance_QC.csv')
check('Annotation has same 308 unique IDs',nrow(a)==308&&!anyDuplicated(a$vOTU)&&setequal(a$vOTU,m$vOTU))
a<-a[match(m$vOTU,a$vOTU),]
check('Annotation relative values match selected master',max(abs(sapply(a[cols],num)-ab))<=1e-12)
check('Host species, genus and family match selected master',all(vapply(c('host_Species','host_Genus','host_Family'),function(k)identical(a[[k]],m[[k]]),logical(1))))
csv(read_data(P['old_version_audit']),'Figure5_input_version_comparison.csv')
check('Explicitly selected root master matches prior audit',
  unname(tools::md5sum(P['master']))=='4ab94ed28197cdc4d8b4ddcd8dbca0b0',
  'Root catalogue was explicitly selected by the user; S1/S2 excluded, S3/S4 annotation not merged.')
meta<-read_data(P['metadata'])
check('Metadata has 17 unique IDs with exact correspondence',nrow(meta)==17&&!anyDuplicated(meta$sample_id)&&setequal(meta$sample_id,SAMPLES))
meta<-meta[match(SAMPLES,meta$sample_id),]
check('Exact sample-group mapping',identical(meta$group,c(rep(GROUPS,each=3),'H','H')))
check('Five groups each have three mice',all(table(meta$group[1:15])==3))
check('Receiver timepoint is day 14',all(meta$timepoint[1:15]=='Day 14 post-FMT'))
csv(meta,'Figure5_sample_metadata.csv')
D<-rownames(ab)[rowSums(ab[,c('H_1','H_2'),drop=FALSE]>0)>0]
ref<-read_data(P['reference'])
check('H-reference union is 131, matching existing list',length(D)==131&&setequal(D,ref$vOTU)&&!anyDuplicated(ref$vOTU))
check('Existing H-reference flags concordant with raw abundance',all(num(a$H_reference)==as.integer(a$vOTU%in%D)))
# Expand ONLY explicitly recorded host-metabolism traits. No KEGG/AMG genes are used.
links<-a %>% select(vOTU,host_Species,host_Genus,host_Family,host_match_status,matched_host_species,
  associated_features,associated_categories) %>% filter(!is.na(associated_features)) %>%
  separate_rows(associated_features,sep='\\|') %>% filter(associated_features%in%TRAITS) %>%
  rename(SCFA_trait=associated_features) %>% distinct(vOTU,SCFA_trait,.keep_all=TRUE)
B<-sort(unique(links$vOTU));H21<-intersect(B,D)
check('SCFA union contains 32 unique vOTUs',length(B)==32&&all(B%in%m$vOTU))
check('H-reference SCFA intersection contains 21, nonreference 11',length(H21)==21&&length(setdiff(B,D))==11)
check('Each link has explicit matched host and matching prediction',all(!is.na(links$matched_host_species))&&all(!is.na(links$host_Species)))
# A bracketed legacy species label is retained together with its existing matched label.
check('Matched-host normalization is explicit in the historical annotation',
  all(links$matched_host_species==links$host_Species | paste0('[',sub(' .*','',links$matched_host_species),'] ',sub('^[^ ]+ ','',links$matched_host_species))==links$host_Species))
check('All 32 candidates have a recorded SCFA association',setequal(links$vOTU,B))
check('No multi-host Cartesian product is invented',!any(grepl('[|;]',links$matched_host_species)))
links<-links %>% mutate(H_reference=vOTU%in%D,Annotation_source=P['annotation'],
  Host_prediction_confidence=NA_real_,Association_evidence='Existing matched-host species and associated_features; host trait, not a viral gene')
members<-a[match(B,a$vOTU),c('vOTU','host_Species','host_Genus','host_Family','host_match_status','matched_host_species','associated_features','associated_categories')]
members$H_reference<-members$vOTU%in%D
invalid_genus<-is.na(members$host_Genus)|members$host_Genus%in%c('unknown','NAmissing','unclassified','')
members$Displayed_host<-ifelse(invalid_genus,paste0(members$host_Family,' (genus unresolved)'),members$host_Genus)
members$Host_label_rule<-ifelse(invalid_genus,'Existing family used because genus is unresolved','Existing genus')
members$SCFA_combination<-vapply(members$vOTU,function(id)paste(TRAITS[TRAITS%in%links$SCFA_trait[links$vOTU==id]],collapse=' + '),character(1))
members<-members[order(!members$H_reference,members$SCFA_combination,members$vOTU,method='radix'),]
members$Row_order<-seq_len(nrow(members))
matrix_data<-members %>% select(vOTU,H_reference,Displayed_host,SCFA_combination,Row_order)
for(t in TRAITS)matrix_data[[t]]<-as.integer(matrix_data$vOTU%in%links$vOTU[links$SCFA_trait==t])
check('D contains 32 unique rows with three genuine binary fields',nrow(matrix_data)==32&&!anyDuplicated(matrix_data$vOTU)&&all(rowSums(as.matrix(matrix_data[TRAITS]))>0))
historical_members<-read_data(P['historical_members']) %>% filter(analysis_unit=='SCFA')
check('Reconstructed candidate set matches original SCFA membership',setequal(B,historical_members$vOTU)&&nrow(historical_members)==32)
csv(members,'Figure5_SCFA_32members.csv');csv(members%>%filter(H_reference),'Figure5_Hreference_SCFA_21members.csv')
csv(links,'Figure5_vOTU_host_SCFA_links.csv');csv(matrix_data,'Figure5_SCFA_annotation_matrix.csv')
trait_summary<-links %>% group_by(SCFA_trait) %>% summarise(Candidate_vOTUs=n_distinct(vOTU),
  H_reference_vOTUs=n_distinct(vOTU[H_reference]),.groups='drop')
trait_summary<-trait_summary[match(TRAITS,trait_summary$SCFA_trait),]
csv(trait_summary,'Figure5_SCFA_trait_summary.csv')
csv(members%>%count(host_Species,host_Genus,host_Family,name='Candidate_vOTUs'),'Figure5_host_species_summary.csv')
mouse<-data.frame(Sample_ID=MICE,Group=meta$group[1:15],Preservation_method=meta$preservation[1:15],
  Timepoint=meta$timepoint[1:15],SCFA_module_abundance_pct=100*colSums(ab[B,MICE,drop=FALSE])/totals[MICE],
  H21_detected_n=colSums(ab[H21,MICE,drop=FALSE]>0),H21_detection_pct=100*colSums(ab[H21,MICE,drop=FALSE]>0)/length(H21),
  SCFA_detected_n=colSums(ab[B,MICE,drop=FALSE]>0),group_position=rep(1:5,each=3),
  horizontal_offset=rep(c(-.17,0,.17),5),row.names=NULL)
check('Fifteen mouse metrics and correct ranges',nrow(mouse)==15&&all(is.finite(mouse$SCFA_module_abundance_pct))&&all(mouse$SCFA_module_abundance_pct>=0&mouse$SCFA_module_abundance_pct<=100)&&
  all(mouse$H21_detected_n>=0&mouse$H21_detected_n<=21)&&all(mouse$H21_detected_n==round(mouse$H21_detected_n)))
group_long<-mouse %>% select(Group,Preservation_method,SCFA_module_abundance_pct,H21_detection_pct,H21_detected_n) %>%
  pivot_longer(c(SCFA_module_abundance_pct,H21_detection_pct,H21_detected_n),names_to='Metric',values_to='Value') %>%
  group_by(Group,Preservation_method,Metric) %>% summarise(n=n(),Mean=mean(Value),Sample_SD=sd(Value),Median=median(Value),
    Q1=unname(quantile(Value,.25,type=7)),Q3=unname(quantile(Value,.75,type=7)),IQR=IQR(Value,type=7),Min=min(Value),Max=max(Value),.groups='drop')
group_long<-group_long[order(match(group_long$Group,GROUPS),match(group_long$Metric,c('SCFA_module_abundance_pct','H21_detection_pct','H21_detected_n'))),]
group_wide<-group_long %>% pivot_wider(names_from=Metric,values_from=c(Mean,Sample_SD,Median,Q1,Q3,IQR,Min,Max))
group_wide<-group_wide[match(GROUPS,group_wide$Group),]
csv(mouse,'Figure5_Mouse_level.csv');csv(group_wide,'Figure5_Group_summary.csv');csv(group_long,'Figure5_Group_summary_long.csv')
csv(mouse%>%select(Sample_ID,Group,Preservation_method,SCFA_module_abundance_pct),'Figure5_SCFA_module_abundance.csv')
csv(mouse%>%select(Sample_ID,Group,Preservation_method,H21_detected_n,H21_detection_pct),'Figure5_SCFA_detection.csv')
donor_metrics<-data.frame(Sample_ID=c('H_1','H_2'),SCFA_module_abundance_pct=100*colSums(ab[B,c('H_1','H_2'),drop=FALSE])/totals[c('H_1','H_2')],
  H21_detected_n=colSums(ab[H21,c('H_1','H_2'),drop=FALSE]>0),row.names=NULL)
csv(donor_metrics,'Figure5_H_technical_reference_descriptive.csv')
# Reconcile by exact ID, NEVER by row position.
for(source_name in c('historical_scores','historical_plotted')) {
  old<-read_data(P[source_name])%>%filter(analysis_unit=='SCFA')
  check(paste(source_name,'has exactly 17 SCFA samples'),nrow(old)==17&&!anyDuplicated(old$Sample)&&setequal(old$Sample,SAMPLES))
  old<-old[match(MICE,old$Sample),]
  cmp<-data.frame(Sample_ID=MICE,Source=source_name,
    Abundance_pct_difference=mouse$SCFA_module_abundance_pct-num(old$candidate_votu_abundance_percent),
    H21_detected_difference=mouse$H21_detected_n-num(old$detected_H_reference_votus),
    H21_detection_pct_difference=mouse$H21_detection_pct-100*num(old$donor_recovery_score))
  csv(cmp,paste0('qa/Reconciliation_',source_name,'.csv'))
  check(paste('Metric reconciliation',source_name),max(abs(cmp$Abundance_pct_difference))<1e-10&&
    all(cmp$H21_detected_difference==0)&&max(abs(cmp$H21_detection_pct_difference))<1e-10)
}
palette<-read_data(P['palette']);palette<-palette[match(GROUPS,palette$group),]
COLORS<-setNames(palette$HEX,palette$group)
fig3text<-paste(readLines(P['figure3_script'],encoding='UTF-8',warn=FALSE),collapse='\n')
check('Treatment palette reused from Figure 3/4',all(vapply(unname(COLORS),function(z)grepl(z,fig3text,fixed=TRUE),logical(1))))
csv(palette,'Figure5_palette_from_Figure3_Figure4.csv')
STYLE<-theme_classic(base_size=14,base_family=FONT)+theme(axis.text=element_text(size=14,color=TEXT),
  axis.title=element_text(size=13,color=TEXT),axis.line=element_line(color=AXIS,linewidth=.4),
  axis.ticks=element_line(color=AXIS,linewidth=.4),strip.text=element_text(size=13.5,face='bold',color=TEXT),
  strip.background=element_rect(fill='#F5F6F7',color=NA),legend.position='none',
  plot.margin=margin(4,7,4,7),panel.spacing=unit(2.5,'mm'))
mouse$Preservation_method<-factor(mouse$Preservation_method,levels=c('Frozen','Lyophilized'))
group_long$Preservation_method<-factor(group_long$Preservation_method,levels=c('Frozen','Lyophilized'))
boundaries<-data.frame(Preservation_method=factor(rep(c('Frozen','Lyophilized'),each=2),levels=c('Frozen','Lyophilized')),
  group_position=c(.5,3.5,3.5,5.5),Value=0)
mean_data<-function(metric) {
  z<-group_long%>%filter(Metric==metric);z$group_position<-match(z$Group,GROUPS);z
}
sB<-mean_data('SCFA_module_abundance_pct');sC<-mean_data('H21_detection_pct')
check('SD lower endpoints fit zero-based y axes',all(sB$Mean-sB$Sample_SD>=0)&&all(sC$Mean-sC$Sample_SD>=0))
B_MAX<-ceiling(max(c(mouse$SCFA_module_abundance_pct,sB$Mean+sB$Sample_SD))*1.12/10)*10
check('All C data and SD endpoints fit 0-100',all(sC$Mean+sC$Sample_SD<=100))
scatter<-function(metric,sm,upper,label) {
  ggplot()+geom_blank(data=boundaries,aes(x=group_position,y=Value))+
    geom_errorbar(data=sm,aes(x=group_position,ymin=Mean-Sample_SD,ymax=Mean+Sample_SD),width=.16,color='#4A4A4A',linewidth=.6)+
    geom_segment(data=sm,aes(x=group_position-.25,xend=group_position+.25,y=Mean,yend=Mean),linewidth=.8,color='black')+
    geom_point(data=mouse,aes(x=group_position+horizontal_offset,y=.data[[metric]],color=Group),size=3.0)+
    facet_grid(~Preservation_method,scales='free_x',space='free_x')+
    scale_x_continuous(breaks=1:5,labels=GROUPS,expand=expansion(mult=0,add=0))+
    scale_y_continuous(limits=c(0,upper),breaks=seq(0,upper,if(upper==100)20 else 10),expand=expansion(mult=0))+
    scale_color_manual(values=COLORS,guide='none')+coord_cartesian(clip='off')+
    labs(x='Preservation group',y=label)+STYLE
}
pB<-scatter('SCFA_module_abundance_pct',sB,B_MAX,'SCFA module relative\nabundance (%)')
pC<-scatter('H21_detection_pct',sC,100,'Detected donor-reference\nSCFA members (%)')
# Equal external panels, shared header/body/footer and identical B/C gtable heights.
ABC_WIDTH<-15.64;ABC_HEIGHT<-4.35;GAP<-.24;TOP<-.18;COL_WIDTH<-(ABC_WIDTH-2*GAP)/3
HEADER<-.60;BODY<-3.10;FOOTER<-.65
D_WIDTH<-15.64;D_HEIGHT<-6.05;D_BOTTOM<-.18
TITLES<-c('Composition of the\nSCFA-associated phage module','Relative abundance of the\nSCFA-associated module','Detection of donor-reference\nSCFA-associated members')
grDevices::cairo_pdf(file.path(OUT,'qa/Font_metrics_device.pdf'),width=16,height=11,family=FONT)
gB<-ggplotGrob(pB);gC<-ggplotGrob(pC)
check('B/C gtable rows agree',length(gB$heights)==length(gC$heights))
gB$heights<-gC$heights<-unit.pmax(gB$heights,gC$heights)
invisible(dev.off())
draw_header<-function(letter,title,width) {
  grid.text(letter,x=unit(2,'mm'),y=unit(1,'npc')-unit(1,'mm'),just=c('left','top'),gp=gpar(fontfamily=FONT,fontface='bold',fontsize=22,col=TEXT))
  grid.text(title,x=unit(11,'mm'),y=unit(1,'npc')-unit(1.5,'mm'),just=c('left','top'),gp=gpar(fontfamily=FONT,fontface='bold',fontsize=17,col=TEXT,lineheight=1.08))
  w<-convertWidth(grobWidth(textGrob(title,gp=gpar(fontfamily=FONT,fontface='bold',fontsize=17))),'in',valueOnly=TRUE)
  TEXT_QC[[length(TEXT_QC)+1L]]<<-data.frame(Device=names(dev.cur()),Item=paste(letter,'title'),Width_in=w,Available_in=width-11/25.4,Fits=w<width-11/25.4)
}
draw_A_body<-function() {
  bar_width<-.84;left<-.08;counts<-c(length(H21),length(setdiff(B,D)));fractions<-counts/length(B)
  grid.text(sprintf('Total = %d vOTUs',length(B)),x=.5,y=.74,gp=gpar(fontfamily=FONT,fontface='bold',fontsize=21,col=TEXT))
  starts<-c(0,cumsum(fractions)[1])
  for(j in 1:2) {
    x<-left+bar_width*(starts[j]+fractions[j]/2)
    grid.rect(x=x,y=.47,width=bar_width*fractions[j],height=.27,gp=gpar(fill=REF_COLORS[j],col='white',lwd=1))
    grid.text(sprintf('%d\n%.1f%%',counts[j],100*fractions[j]),x=x,y=.47,
      gp=gpar(fontfamily=FONT,fontface='bold',fontsize=18,lineheight=1.15,col=if(j==1)'white'else TEXT))
  }
  grid.text('Unique candidate vOTUs',x=.5,y=.21,gp=gpar(fontfamily=FONT,fontsize=14,col=TEXT))
}
centered_key<-function(label,color,y,width,size=13.5) {
  w<-convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily=FONT,fontsize=size))),'in',valueOnly=TRUE)
  total<-w+.28;left<-(width-total)/2
  grid.rect(x=unit(left+.07,'in'),y=y,width=unit(.13,'in'),height=unit(.13,'in'),gp=gpar(fill=color,col=NA))
  grid.text(label,x=unit(left+.28,'in'),y=y,just='left',gp=gpar(fontfamily=FONT,fontsize=size,col=TEXT))
}
draw_footer<-function(panel,width) {
  if(panel=='A') {
    centered_key('H-reference members',REF_COLORS['Yes'],.81,width)
    centered_key('Non-H-reference members',REF_COLORS['No'],.46,width)
    grid.text('Member counts, not relative abundance',x=.5,y=.07,gp=gpar(fontfamily=FONT,fontsize=12,col='#59636B'))
  }else {
    grid.text('n = 3 mice per group',x=.5,y=.66,gp=gpar(fontfamily=FONT,fontsize=14,col=TEXT))
    grid.text(if(panel=='B')'Individual points and mean \u00b1 sample SD'else'Fixed reference set: 21 vOTUs',x=.5,y=.25,
      gp=gpar(fontfamily=FONT,fontsize=12,col='#59636B'))
  }
}
draw_ABC<-function() {
  pushViewport(viewport(x=.5,y=(11-TOP-ABC_HEIGHT/2)/11,width=unit(ABC_WIDTH,'in'),height=unit(ABC_HEIGHT,'in'),
    layout=grid.layout(3,5,widths=unit(c(COL_WIDTH,GAP,COL_WIDTH,GAP,COL_WIDTH),'in'),heights=unit(c(HEADER,BODY,FOOTER),'in'))))
  for(j in 1:3) {
    column<-2*j-1
    pushViewport(viewport(layout.pos.row=1,layout.pos.col=column));draw_header(LETTERS[j],TITLES[j],COL_WIDTH);popViewport()
    pushViewport(viewport(layout.pos.row=2,layout.pos.col=column))
    BOUNDS[[length(BOUNDS)+1L]]<<-data.frame(Device=names(dev.cur()),Panel=LETTERS[j],Width_in=convertWidth(unit(1,'npc'),'in',valueOnly=TRUE),
      Height_in=convertHeight(unit(1,'npc'),'in',valueOnly=TRUE),Left_in=.18+(j-1)*(COL_WIDTH+GAP),
      Header_top_in=11-TOP,Body_top_in=11-TOP-HEADER,Body_bottom_in=11-TOP-HEADER-BODY)
    if(j==1)draw_A_body()else grid.draw(if(j==2)gB else gC)
    popViewport();pushViewport(viewport(layout.pos.row=3,layout.pos.col=column));draw_footer(LETTERS[j],COL_WIDTH);popViewport()
  }
  popViewport()
}
# Native grid dot matrix gives explicit columns and fully visible 32 rows.
# Main host column uses real genus; missing genus uses the real family.
# Full annotation figure uses the complete recorded matched species label.
draw_D<-function(width,height,full=FALSE,standalone=FALSE) {
  if(!standalone)pushViewport(viewport(x=.5,y=(D_BOTTOM+D_HEIGHT/2)/11,width=unit(width,'in'),height=unit(height,'in')))
  pushViewport(viewport(layout=grid.layout(4,1,heights=unit(c(.45,.50,height-1.30,.35),'in'))))
  pushViewport(viewport(layout.pos.row=1));draw_header(if(full)'S'else'D',
    if(full)'Complete recorded host and SCFA associations of the 32 candidate vOTUs'else'Predicted host and SCFA metabolic associations of candidate vOTUs',width);popViewport()
  # Absolute columns are identical on header and row matrix.
  positions<-c(id=.15,ref=3.25,acetate=5.35,propionate=7.75,butyrate=10.15,host=11.65)
  pushViewport(viewport(layout.pos.row=2))
  grid.text('Candidate vOTU',x=unit(positions['id'],'in'),y=.5,just='left',gp=gpar(fontfamily=FONT,fontface='bold',fontsize=14,col=TEXT))
  grid.text('H-reference\nmember',x=unit(positions['ref'],'in'),y=.5,gp=gpar(fontfamily=FONT,fontface='bold',fontsize=13,col=TEXT,lineheight=1.05))
  for(t in TRAITS)grid.text(paste0(tools::toTitleCase(t),'-associated\nhosts'),x=unit(positions[t],'in'),y=.5,
    gp=gpar(fontfamily=FONT,fontface='bold',fontsize=13,col=SCFA_COLORS[t],lineheight=1.05))
  grid.text(if(full)'Recorded matched host species'else'Predicted host genus / family',x=unit(positions['host'],'in'),y=.5,just='left',
    gp=gpar(fontfamily=FONT,fontface='bold',fontsize=13,col=TEXT))
  popViewport();pushViewport(viewport(layout.pos.row=3))
  N<-nrow(matrix_data);y<-(N-seq_len(N)+.5)/N
  for(i in seq_len(N)) {
    if(i%%2==0)grid.rect(x=.5,y=y[i],width=1,height=1/N,gp=gpar(fill='#F7F9FA',col=NA))
    for(xline in c(2.62,3.94,4.15,11.30))grid.lines(x=unit(rep(xline,2),'in'),y=c((N-i)/N,(N-i+1)/N),gp=gpar(col=LIGHT,lwd=.5))
    grid.text(matrix_data$vOTU[i],x=unit(positions['id'],'in'),y=y[i],just='left',gp=gpar(fontfamily=FONT,fontsize=13,col=TEXT))
    ref_text<-if(matrix_data$H_reference[i])'Yes'else'No'
    grid.text(ref_text,x=unit(positions['ref'],'in'),y=y[i],gp=gpar(fontfamily=FONT,fontsize=13,
      fontface=if(ref_text=='Yes')'bold'else'plain',col=if(ref_text=='Yes')REF_COLORS['Yes']else'#6D7780'))
    for(t in TRAITS)if(matrix_data[[t]][i]==1L)grid.points(x=unit(positions[t],'in'),y=y[i],pch=16,size=unit(2.8,'mm'),gp=gpar(col=SCFA_COLORS[t]))
    label<-if(full)members$matched_host_species[i]else members$Displayed_host[i]
    label_size<-if(full)12.5 else 13
    grid.text(label,x=unit(positions['host'],'in'),y=y[i],just='left',gp=gpar(fontfamily=FONT,fontsize=label_size,col=TEXT))
    lw<-convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily=FONT,fontsize=label_size))),'in',valueOnly=TRUE)
    TEXT_QC[[length(TEXT_QC)+1L]]<<-data.frame(Device=names(dev.cur()),Item=paste(if(full)'Full host'else'Host',matrix_data$vOTU[i]),
      Width_in=lw,Available_in=width-positions['host']-.08,Fits=lw<width-positions['host']-.08)
  }
  boundary<-sum(matrix_data$H_reference)/N
  grid.lines(x=c(0,1),y=rep(1-boundary,2),gp=gpar(col='#BBC7CF',lwd=1))
  popViewport();pushViewport(viewport(layout.pos.row=4))
  grid.text('Filled dots: recorded host-trait association; blank cells: no association recorded. Dot size is uniform.',x=.5,y=.5,
    gp=gpar(fontfamily=FONT,fontsize=12.5,col='#59636B'))
  popViewport(2);if(!standalone)popViewport()
}
draw_main<-function(){grid.newpage();draw_ABC();draw_D(D_WIDTH,D_HEIGHT)}
draw_single<-function(panel) {
  grid.newpage();pushViewport(viewport(x=.5,y=.5,width=.97,height=.97,
    layout=grid.layout(3,1,heights=unit(c(HEADER,BODY,FOOTER),'in'))))
  pushViewport(viewport(layout.pos.row=1));draw_header(panel,TITLES[match(panel,c('A','B','C'))],5.20*.97);popViewport()
  pushViewport(viewport(layout.pos.row=2));if(panel=='A')draw_A_body()else grid.draw(if(panel=='B')gB else gC);popViewport()
  pushViewport(viewport(layout.pos.row=3));draw_footer(panel,5.20*.97);popViewport(2)
}
EXPORTS<-list()
export<-function(name,fun,width,height) {
  grDevices::cairo_pdf(file.path(OUT,paste0(name,'.pdf')),width=width,height=height,family=FONT,onefile=TRUE)
  fun();invisible(dev.off())
  ragg::agg_png(file.path(OUT,paste0(name,'.png')),width=width,height=height,units='in',res=600,background='white')
  fun();invisible(dev.off())
  EXPORTS[[length(EXPORTS)+1L]]<<-data.frame(File_stem=name,Width_in=width,Height_in=height,PNG_dpi=600,Font=FONT)
}
export('Figure5_ABCD_final',draw_main,16,11)
for(panel in c('A','B','C'))local({p<-panel;export(paste0('Figure5_',p),function()draw_single(p),5.2,4.6)})
export('Figure5_D',function(){grid.newpage();draw_D(15.64,6.05,standalone=TRUE)},16,6.05)
export('FigureS_SCFA_host_annotation_full',function(){grid.newpage();draw_D(15.64,10.5,full=TRUE,standalone=TRUE)},16,10.5)
csv(bind_rows(EXPORTS),'Figure5_export_dimensions.csv');csv(bind_rows(BOUNDS),'qa/Panel_outer_bounds.csv')
csv(bind_rows(TEXT_QC),'qa/Text_width_checks.csv')
check('All recorded text fits its assigned columns',all(bind_rows(TEXT_QC)$Fits))
layout_check<-bind_rows(BOUNDS)
check('A/B/C equal external dimensions and strict alignment',length(unique(round(layout_check$Width_in,12)))==1&&
  length(unique(layout_check$Header_top_in))==1&&length(unique(layout_check$Body_bottom_in))==1)
for(panel in c('B','C')) {
  built<-ggplot_build(get(paste0('p',panel)))
  for(j in seq_along(built$data))csv(built$data[[j]],sprintf('qa/Built_%s_layer_%02d.csv',panel,j))
  csv(bind_rows(lapply(seq_along(built$layout$panel_params),function(j){
    q<-built$layout$panel_params[[j]];data.frame(Panel=j,x_min=q$x.range[1],x_max=q$x.range[2],y_min=q$y.range[1],y_max=q$y.range[2])
  })),paste0('qa/Facet_ranges_',panel,'.csv'))
  check(paste(panel,'has 15 true mouse points'),nrow(built$data[[4]])==15&&all(is.finite(built$data[[4]]$y)))
  ranges<-vapply(built$layout$panel_params,function(q)diff(q$x.range),numeric(1))
  check(paste(panel,'Frozen/Lyophilized widths are 3:2'),abs(ranges[1]/ranges[2]-1.5)<1e-12)
}
after<-data.frame(Path=protected,Bytes=file.info(protected)$size,Modified=file.info(protected)$mtime,MD5=unname(tools::md5sum(protected)))
csv(after,'qa/Original_file_MD5_after.csv')
check('Original data and historical results preserved',identical(before$MD5,after$MD5)&&identical(before$Bytes,after$Bytes)&&identical(before$Modified,after$Modified),paste(length(protected),'protected files'))
csv(data.frame(Package=c('R','readr','dplyr','tidyr','ggplot2','grid','ragg','jsonlite'),Version=c(as.character(getRversion()),
  vapply(c('readr','dplyr','tidyr','ggplot2','grid','ragg','jsonlite'),function(p)as.character(packageVersion(p)),character(1)))),'Figure5_package_versions.csv')
writeLines(capture.output(sessionInfo()),file.path(OUT,'sessionInfo.txt'),useBytes=TRUE)
table_lines<-vapply(GROUPS,function(g){
  b<-sB[sB$Group==g,];c<-sC[sC$Group==g,]
  sprintf('| %s | %.3f ± %.3f | %.3f | %.2f ± %.2f | %.2f |',g,b$Mean,b$Sample_SD,b$Median,c$Mean,c$Sample_SD,c$Median)
},character(1))
disclaimer<-'These metrics represent host-associated phage abundance patterns and do not indicate bacterial abundance, metabolite concentration, or viral metabolic activity.'
caption_en<-paste0('**Figure 5. SCFA host-associated phage ecological module across preservation formulations.** ',
  '(A) The union of vOTUs with existing predicted-host acetate, propionate or butyrate associations comprises ',length(B),
  ' unique candidates: ',length(H21),' H-reference members (',sprintf('%.1f',100*length(H21)/length(B)),'%) and ',length(setdiff(B,D)),
  ' non-H-reference members (',sprintf('%.1f',100*length(setdiff(B,D))/length(B)),'%). Bar lengths represent member counts. ',
  '(B) Candidate module abundance, calculated against the total abundance of all 308 vOTUs in each mouse. ',
  '(C) Detection of the 21 H-reference SCFA candidates, using a fixed denominator of 21. In B and C, colored points are individual day-14 recipient mice; horizontal black lines and error bars represent arithmetic means and sample SDs (n = 3 per group). ',
  'Frozen groups (F1, F2 and FG) and lyophilized groups (L1 and L2) are displayed separately. Horizontal offsets affect only point placement. ',
  '(D) The complete 32-row predicted-host–SCFA annotation matrix. Uniform filled dots show explicitly recorded host-trait associations; blanks indicate no association recorded in this panel, rather than experimentally established absence. ',
  'Rows are ordered by H-reference membership, SCFA combination and vOTU ID. Host labels use existing genus annotations, with family-level fallback when genus is unresolved; complete recorded species labels are provided in the supplementary figure and tables. ',
  'Trait colors and treatment colors encode different variables. H-reference denotes detection in either H_1 or H_2, technical reference measurements from the same donor. ',
  'Non-H-reference status does not establish recipient origin. No significance tests or statistical significance marks were added. ',disclaimer,
  ' Detection does not demonstrate donor transmission, infection activity or long-term engraftment.')
caption_cn<-paste0('**图5. 不同保存制剂下SCFA宿主关联噬菌体生态模块。** ',
  '（A）依据已有预测宿主乙酸、丙酸及丁酸关联注释取并集并去重，获得32个候选vOTU，其中21个属于H-reference（65.6%），11个不属于H-reference（34.4%）。条形长度表示成员数量，而非丰度。',
  '（B）32个候选成员丰度之和占单样本全部308个vOTU丰度总和的百分比。',
  '（C）以21为固定分母计算供体参考SCFA候选成员检出比例。B、C彩色点为FMT后第14天的真实受体小鼠，黑色横线与误差线表示组均值及样本标准差，每组n=3；冷冻与冻干分面展示。',
  '（D）完整32成员的预测宿主–SCFA关联矩阵。统一大小实心点表示原注释中已记录关联，空白表示未记录该关联，不等于实验验证无此功能。按H-reference身份、SCFA组合及vOTU编号排序；右侧优先显示原宿主属，属未解析时显示原宿主科。补充图及明细表保留完整物种标签。',
  'H_1/H_2为同一供体的技术参考；非H-reference身份不能证明受体来源。本图不新增显著性检验或标记。',
  '这些指标反映宿主关联噬菌体的检出及丰度模式，不代表细菌丰度、代谢物浓度或病毒代谢活性；检出亦不直接证明供体传播、感染活性或长期定植。')
writeLines(c('# Figure 5 图注','','## 中文','',caption_cn,'','## English','',caption_en,'',
  '## Supplementary annotation figure','',
  paste0('**Figure S. Complete recorded host and SCFA annotations.** All 32 candidates are shown with their full matched-host species labels. Matrix entries, row order and reference membership match Figure 5D. ',disclaimer)),
  file.path(OUT,'Figure5_caption_CN_EN.md'),useBytes=TRUE)
paragraph<-paste0('基于已有预测宿主及其代谢特征注释，乙酸、丙酸和丁酸关联噬菌体的并集包含32个唯一候选vOTU，其中21个属于H-reference，11个不属于该参考集合（图5A）。',
  '按全部308个vOTU的丰度作为分母，F1、F2、FG、L1和L2组SCFA模块相对丰度均值±样本标准差依次为',
  paste(vapply(GROUPS,function(g){z<-sB[sB$Group==g,];sprintf('%.3f%%±%.3f%%',z$Mean,z$Sample_SD)},character(1)),collapse='、'),
  '（图5B）。相应的21个供体参考候选成员检出比例依次为',
  paste(vapply(GROUPS,function(g){z<-sC[sC$Group==g,];sprintf('%.2f%%±%.2f%%',z$Mean,z$Sample_SD)},character(1)),collapse='、'),
  '（图5C）。F1在这两个指标上均呈较高描述性数值，但丰度与参考成员检出比例衡量不同生态维度，不能据此推断制剂优劣或供体组成完全恢复。',
  '候选成员与乙酸、丙酸和丁酸相关宿主的记录数分别为',paste(trait_summary$Candidate_vOTUs,collapse='、'),
  '，其中',sum(rowSums(as.matrix(matrix_data[TRAITS]))>1),'个vOTU具有多重SCFA关联，在模块计算中均仅计一次（图5D）。',
  '本次结果为描述性、探索性分析，未新增组间显著性检验；各组仅3只小鼠，笼位、批次及配对信息仍未知。',
  '上述模式属于宿主关联噬菌体生态信息，不代表实际SCFA产量、宿主细菌丰度或病毒代谢活性。')
writeLines(c('# SCFA宿主关联噬菌体生态模块：真实结果','',paragraph,'',
  '| Group | SCFA abundance mean ± sample SD (%) | Median (%) | H21 detection mean ± sample SD (%) | Median (%) |',
  '|---|---:|---:|---:|---:|',table_lines,'',
  '丰度分母：每只小鼠全部308个vOTU的原始相对丰度总和。检出分母：固定21个H-reference SCFA候选。',
  '均值及样本SD与历史中位数报告的汇总口径不同，不能互相替代。'),file.path(OUT,'Figure5_results_summary_CN.md'),useBytes=TRUE)
qc<-c('# Figure 5 数据与图形核验','',
  sprintf('实际使用Windows R %s；%d条内部检查通过（包括最后的必需输出核验）。',getRversion(),length(CHECKS)+1L),
  '输入路径、大小、修改时间与MD5见Figure5_source_manifest.csv。',
  '根目录votu_master.tsv是用户此前明确选择的权威丰度版本。KEGG/metabolic_votu_annotations.tsv全部308行及17列丰度、宿主物种/属/科与根目录逐项一致。',
  '历史S1/S2存在差异，未使用；S3/S4丰度一致但分类标签不同，未合并。版本审计副本见Figure5_input_version_comparison.csv。',
  '仅读取rel_abun_*相对丰度；原始17个样本列和为1（误差≤1e-8），没有重复归一化，没有伪计数或缺失值填补。',
  'SCFA集合由明确的associated_features展开为乙酸/丙酸/丁酸记录，再取唯一vOTU并集：32个；与H_1或H_2阳性集合131取交集：21个；其余11个。',
  '每一条宿主–SCFA链接保留原始host_Species及matched_host_species，全部32个候选可追溯至现有逐vOTU注释。H_2_virus80保留原[Eubacterium] rectale及既有规范匹配Eubacterium rectale；其属为NAmissing，主图显示原Lachnospiraceae（属未解析），未补造属标签。',
  '本地未找到独立的上游宿主代谢特征数据库或逐条文献证据表；D复用已有matched_host_species/associated_features注释，不新增或独立验证宿主代谢特征。此为注释溯源的限制，不是数据缺失填补。',
  '没有可统一比较的宿主预测置信度字段，置信度记NA，D点大小统一。宿主匹配状态不是预测概率。',
  '15只小鼠，五组各3只；H技术参考仅核验集合、另表描述，不进入B/C。笼位、批次及配对信息未知，不添加推断检验或显著性标记。',
  'B分母为全部308；C分母固定21。与历史metabolic_module_score及SCFA_sample_metrics逐样本核验，丰度误差<1e-10个百分点、检出数完全一致。',
  'D：32个唯一行、3种关联列，保留所有记录；同一vOTU有多重关联仍只进入模块丰度一次。',
  sprintf('A/B/C外框等宽 %.6f 英寸，间距 %.2f 英寸；标题、主体边界与底部空间共用布局。B/C冷冻/冻干内部宽度3:2。B纵轴0–%g，C纵轴0–100，全部数据及SD端点可见。',COL_WIDTH,GAP,B_MAX),
  '主图16×11英寸。600dpi PNG与矢量Cairo PDF均由同一绘图函数生成，Arial字体。单图及补充图尺寸见Figure5_export_dimensions.csv。',
  sprintf('保护的%d个输入/历史文件MD5、大小、修改时间完全一致；不覆盖任何原始数据、Figure3、Figure4或历史SCFA结果。',length(protected)),
  '', '## 五组真实指标','',
  '| Group | SCFA abundance mean ± sample SD (%) | Median (%) | H21 detection mean ± sample SD (%) | Median (%) |',
  '|---|---:|---:|---:|---:|',table_lines,'',
  '## 复现','',
  '运行："D:/Program Files/R/R-4.4.1/bin/Rscript.exe" "G:/2026_ME/codex_result2/Figure5_SCFA_module_final/Figure5_analysis_and_plot.R"',
  '可选参数为项目根目录、输出目录。已有主图时创建独立run子目录；版本、来源及集合不匹配则明确报错。',
  'sessionInfo.txt及Figure5_package_versions.csv记录实际软件版本。',
  '', '## 渲染核验状态','',
  'R生成完毕；正式交付前另以PDF渲染及PNG读取进行视觉检查、字体/矢量/像素验证。独立核验结果在qa及本报告后续记录。')
writeLines(qc,file.path(OUT,'Figure5_validation_report.md'),useBytes=TRUE)
writeLines(c('# Figure 5','',
  '实际输入、汇总口径、注释溯源限制及复现方式见Figure5_validation_report.md。',
  'Figure5_ABCD_final为正文图；Figure5_A/B/C/D为独立面板；FigureS_SCFA_host_annotation_full保留完整宿主物种标签。',
  '统计表全部来自真实308成员目录及既有宿主代谢特征注释。默认纯描述性分析，不重复历史统计。',
  'Figure5_vOTU_host_SCFA_links保留多特征关联；Figure5_SCFA_annotation_matrix每个vOTU仅一行。',
  '本地未找到原始宿主特征数据库/证据文献表；本图重现既有生态注释，不宣称独立验证代谢特征。'),file.path(OUT,'README.md'),useBytes=TRUE)
required<-c(paste0(c('Figure5_ABCD_final','Figure5_A','Figure5_B','Figure5_C','Figure5_D','FigureS_SCFA_host_annotation_full'),'.pdf'),
  paste0(c('Figure5_ABCD_final','Figure5_A','Figure5_B','Figure5_C','Figure5_D','FigureS_SCFA_host_annotation_full'),'.png'),
  'Figure5_Mouse_level.csv','Figure5_Group_summary.csv','Figure5_SCFA_32members.csv','Figure5_Hreference_SCFA_21members.csv',
  'Figure5_vOTU_host_SCFA_links.csv','Figure5_SCFA_annotation_matrix.csv','Figure5_SCFA_module_abundance.csv',
  'Figure5_SCFA_detection.csv','Figure5_analysis_and_plot.R','Figure5_caption_CN_EN.md','Figure5_validation_report.md')
check('All mandatory outputs exist and are nonempty',all(file.exists(file.path(OUT,required)))&&all(file.info(file.path(OUT,required))$size>0))
files<-list.files(OUT,recursive=TRUE,full.names=TRUE)
files<-files[basename(files)!='Figure5_output_manifest_MD5.csv'&!grepl('R_run_log',files)]
csv(data.frame(Path=files,Bytes=file.info(files)$size,MD5=unname(tools::md5sum(files))),'Figure5_output_manifest_MD5.csv')
message('COMPLETE: ',normalizePath(OUT,winslash='/'))
print(group_wide%>%select(Group,n,starts_with('Mean'),starts_with('Sample_SD')))
print(trait_summary)
