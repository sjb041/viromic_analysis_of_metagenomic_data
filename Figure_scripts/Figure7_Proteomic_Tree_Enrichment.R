#!/usr/bin/env Rscript
# Figure 6: redraw existing results only, Windows R 4.4.1.
# Rscript Figure6_analysis_and_plot.R [project_root] [output_dir]
# Existing outputs are preserved in a new run subdirectory on subsequent runs.
options(stringsAsFactors=FALSE,digits=17)
invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
stopifnot(as.character(getRversion())=='4.4.1')
suppressPackageStartupMessages({library(ape);library(readr);library(dplyr);library(ggplot2);library(grid)})
stopifnot(requireNamespace('ragg',quietly=TRUE),requireNamespace('jsonlite',quietly=TRUE))
args<-commandArgs(trailingOnly=TRUE)
ROOT<-if(length(args))args[1]else'G:/2026_ME/codex_result2'
BASE_OUT<-if(length(args)>1)args[2]else file.path(ROOT,'Figure6_Proteomic_Tree_final')
revise<-length(args)>2&&identical(args[3],'--revise-current-figure6')
OUT<-if(file.exists(file.path(BASE_OUT,'Figure6_ABC_final.pdf'))&&!revise)
  file.path(BASE_OUT,paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))else BASE_OUT
dir.create(OUT,recursive=TRUE,showWarnings=FALSE);dir.create(file.path(OUT,'qa'),showWarnings=FALSE)
script_path<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
if(length(script_path)&&file.exists(script_path)&&normalizePath(script_path,winslash='/')!=normalizePath(file.path(OUT,'Figure6_analysis_and_plot.R'),winslash='/',mustWork=FALSE))
  file.copy(script_path,file.path(OUT,'Figure6_analysis_and_plot.R'),overwrite=FALSE)
FONT<-'Arial';TEXT<-'#26333C';AXIS<-'#46545E';GRID<-'#E8ECEF'
H_COLOR<-'#267D78';OTHER_COLOR<-'#C4CDD3';TREE_COLOR<-'#8A969E'
NULL_COLOR<-'#B7C5CF';NULL_MEAN_COLOR<-'#C18D50';K_VALUES<-c(5L,10L,15L,20L)
CHECKS<-list();TEXT_CHECKS<-list();BOUNDS<-list();EXPORTS<-list()
csv<-function(x,name)write_csv(x,file.path(OUT,name),na='NA')
check<-function(name,ok,detail='') {
  CHECKS[[length(CHECKS)+1L]]<<-data.frame(Check=name,Status=if(isTRUE(ok))'PASS'else'FAIL',Detail=detail)
  csv(bind_rows(CHECKS),'qa/R_validation_checks.csv')
  if(!isTRUE(ok))stop(name,': ',detail)
}
read_table<-function(path)read_delim(path,delim=if(tolower(tools::file_ext(path))=='tsv')'\t'else',',
  col_types=cols(.default=col_character()),name_repair='minimal',na=c('NA',''),progress=FALSE,show_col_types=FALSE)
num<-function(z)if(is.numeric(z))z else as.numeric(z)
source<-function(relative) {
  p<-file.path(ROOT,relative);check(paste('Source exists',relative),file.exists(p))
  normalizePath(p,winslash='/')
}
P<-c(tree=source('phylogeny/all.bionj.desc.newick'),analysis=source('results/ecological_enrichment/ecological_enrichment_analysis.R'),
  enrichment=source('results/ecological_enrichment/H_reference_cluster_enrichment.csv'),
  nearest_summary=source('results/ecological_enrichment/H_reference_nearest_neighbor_test.csv'),
  nearest_null=source('results/ecological_enrichment/nearest_neighbor_null_distribution.csv'),
  nearest_individual=source('results/ecological_enrichment/H_reference_nearest_neighbor_distances.csv'),
  cluster_membership=source('results/ecological_enrichment/tree_cluster_membership.csv'),
  metadata=source('phylogeny/metadata_ordered.tsv'),leaf_order=source('phylogeny/leaf_order.tsv'),
  master=source('votu_master.tsv'),reference=source('donor_votu_retention_results/H_donor_reference_votus.tsv'),
  tree_audit=source('phylogeny/tree_audit.tsv'),existing_input_audit=source('results/ecological_enrichment/input_and_tree_validation.csv'))
csv(data.frame(Role=names(P),Path=unname(P),Bytes=file.info(P)$size,Modified_time=as.character(file.info(P)$mtime),
  MD5=unname(tools::md5sum(P))),'Figure6_source_manifest.csv')
original_paths<-unique(c(unname(P),unlist(lapply(file.path(ROOT,c('results/ecological_enrichment',
  'Figure3_Hreference_final','Figure4_H88_4panel_final','Figure5_SCFA_module_final')),
  function(d)list.files(d,recursive=TRUE,full.names=TRUE)))))
before<-data.frame(Path=original_paths,Bytes=file.info(original_paths)$size,Modified_time=as.character(file.info(original_paths)$mtime),
  MD5=unname(tools::md5sum(original_paths)))
csv(before,'qa/Original_file_MD5_before.csv')
tree<-read.tree(P['tree']);original_tree<-unserialize(serialize(tree,NULL))
meta<-read_table(P['metadata']);leaf<-read_table(P['leaf_order']);master<-read_table(P['master']);href<-read_table(P['reference'])
check('Tree contains exactly 302 unique terminal IDs',Ntip(tree)==302&&!anyDuplicated(tree$tip.label)&&!anyNA(tree$tip.label))
check('Finite nonnegative original branch lengths',length(tree$edge.length)==nrow(tree$edge)&&all(is.finite(tree$edge.length))&&all(tree$edge.length>=0))
check('All 302 metadata IDs match tree tips',nrow(meta)==302&&!anyDuplicated(meta$vOTU)&&setequal(meta$vOTU,tree$tip.label))
check('All tree members are Caudoviricetes',all(meta$viral_Class=='Caudoviricetes'))
check('Original leaf order matches metadata',identical(meta$vOTU,leaf$vOTU))
check('Root master is 308 unique members',nrow(master)==308&&!anyDuplicated(master$vOTU))
check('Root master matches the explicitly selected input hash',unname(tools::md5sum(P['master']))=='4ab94ed28197cdc4d8b4ddcd8dbca0b0')
relative_cols<-grep('^rel_abun_',names(meta),value=TRUE)
check('Metadata relative abundance exactly matches root master',length(relative_cols)==17&&
  max(abs(sapply(meta[relative_cols],num)-sapply(master[match(meta$vOTU,master$vOTU),relative_cols],num)))<1e-12)
D<-master$vOTU[num(master$rel_abun_H_1)>0|num(master$rel_abun_H_2)>0]
check('131 reference members fully match all sources and tree',length(D)==131&&setequal(D,href$vOTU)&&all(D%in%tree$tip.label)&&
  setequal(D,meta$vOTU[num(meta$H_reference)==1]))
check('171 non-reference members',sum(!tree$tip.label%in%D)==171)
old_audit<-read_table(P['existing_input_audit'])
check('Original Newick MD5 matches prior analysis audit',unname(tools::md5sum(P['tree']))==old_audit$value[old_audit$check=='original_tree_md5'])
code<-paste(readLines(P['analysis'],encoding='UTF-8',warn=FALSE),collapse='\n')
for(pattern in c('B <- 10000L; set.seed(20261008)','replicate(B,sample.int(n,length(H)))',
  '(1+sum(null>=observed))/(B+1)','p.adjust(enrichment$empirical_p,\'BH\')',
  'diag(D)<-Inf','(1+sum(null_nn<=obs_nn))/(B+1)'))
  check(paste('Original method verified',pattern),grepl(pattern,code,fixed=TRUE))
# Read existing statistics without changing P, q, definitions, or tail directions.
raw_enrichment<-read_table(P['enrichment']);cm<-read_table(P['cluster_membership'])
check('50 original cluster test rows',nrow(raw_enrichment)==50&&!anyDuplicated(raw_enrichment$cluster))
required<-c('k','cluster','n_total_vOTU','n_H_reference','H_fraction','expected_fraction','empirical_p','FDR','FDR_within_k')
check('Actual enrichment columns confirmed',all(required%in%names(raw_enrichment)))
e<-raw_enrichment
for(k in setdiff(required,'cluster'))e[[k]]<-num(e[[k]])
check('Existing member matrix contains all 302 tips',nrow(cm)==302&&!anyDuplicated(cm$vOTU)&&setequal(cm$vOTU,tree$tip.label))
check('k=5/10/15/20 test counts preserved',identical(as.integer(table(factor(e$k,levels=K_VALUES))),K_VALUES))
sets<-lapply(seq_len(nrow(e)),function(i){
  level<-paste0('cluster_k',e$k[i]);index<-as.integer(sub('.*_C','',e$cluster[i]))
  check(paste('Recorded cluster field exists',e$cluster[i]),level%in%names(cm))
  sort(cm$vOTU[num(cm[[level]])==index],method='radix')
})
set_keys<-vapply(sets,paste,collapse='|',FUN.VALUE=character(1))
unique_keys<-unique(set_keys)
check('50 tests recover 30 different member sets',length(unique_keys)==30)
set_ids<-sprintf('MS%02d',match(set_keys,unique_keys))
set_hashes<-vapply(unique_keys,function(s){
  temp<-file.path(OUT,'qa/member_hash_input.tmp');writeBin(charToRaw(enc2utf8(s)),temp)
  h<-unname(tools::md5sum(temp));unlink(temp);h
},character(1))
for(i in seq_len(nrow(e))) {
  check(paste('Actual cluster size',e$cluster[i]),length(sets[[i]])==e$n_total_vOTU[i])
  check(paste('Actual reference count',e$cluster[i]),sum(sets[[i]]%in%D)==e$n_H_reference[i])
}
e$Original_row<-seq_len(nrow(e));e$Cluster_index<-as.integer(sub('.*_C','',e$cluster))
e$Expected_count<-length(D)*e$n_total_vOTU/Ntip(tree)
e$Enrichment_ratio<-e$n_H_reference/e$Expected_count
e$Unique_member_set_ID<-set_ids;e$Member_set_MD5<-set_hashes[match(set_keys,unique_keys)]
e$Significance<-ifelse(e$FDR<.05,'BH q < 0.05','BH q >= 0.05')
check('Enrichment effects agree with original fractions',max(abs(e$Enrichment_ratio-e$H_fraction/e$expected_fraction))<1e-12)
check('Existing P and q are finite in 0-1',all(is.finite(e$empirical_p))&&all(is.finite(e$FDR))&&all(e$empirical_p>=0&e$empirical_p<=1&e$FDR>=0&e$FDR<=1))
check('No BH-significant clusters, minimum q matches reported rounding',sum(e$FDR<.05)==0&&abs(min(e$FDR)-.7583)<5e-5)
audit<-data.frame(Unique_member_set_ID=sprintf('MS%02d',seq_along(unique_keys)),Member_set_MD5=set_hashes,
  Cluster_size=vapply(unique_keys,function(z)length(strsplit(z,'|',fixed=TRUE)[[1]]),integer(1)),
  Number_of_tests=vapply(unique_keys,function(z)sum(set_keys==z),integer(1)),
  Source_cluster_IDs=vapply(unique_keys,function(z)paste(e$cluster[set_keys==z],collapse=' | '),character(1)),
  Source_original_rows=vapply(unique_keys,function(z)paste(e$Original_row[set_keys==z],collapse=' | '),character(1)),
  Member_vOTU_IDs=unique_keys)
check('Set audit accounts for all 50 rows',sum(audit$Number_of_tests)==50)
stats<-e%>%transmute(k,Cluster_ID=cluster,Cluster_index,Cluster_size=n_total_vOTU,
  Observed_H_reference_count=n_H_reference,Expected_count,Enrichment_ratio,Empirical_P=empirical_p,BH_q=FDR,
  BH_q_within_k=FDR_within_k,Significance,Unique_member_set_ID,Member_set_MD5,Original_row)
csv(stats,'Figure6_cluster_enrichment_50tests.csv');csv(audit,'Figure6_cluster_unique_set_audit.csv')
nn<-read_table(P['nearest_summary']);null<-read_table(P['nearest_null']);individual<-read_table(P['nearest_individual'])
check('Existing nearest summary columns confirmed',nrow(nn)==1&&all(c('observed','random_mean','random_sd','empirical_p_clustering','permutations','n_H_reference')%in%names(nn)))
for(k in setdiff(names(nn),'statistic'))nn[[k]]<-num(nn[[k]])
null$permutation<-num(null$permutation);null$mean_nearest_neighbor_distance<-num(null$mean_nearest_neighbor_distance)
check('Genuine 10000 saved random statistics',nrow(null)==10000&&identical(null$permutation,as.numeric(1:10000))&&
  all(is.finite(null$mean_nearest_neighbor_distance))&&all(null$mean_nearest_neighbor_distance>=0))
check('Nearest summary uses the same 131 members and 10000 draws',nn$n_H_reference==length(D)&&nn$permutations==nrow(null))
check('Observed / null mean / P match reported rounding',abs(nn$observed-.791844)<5e-7&&abs(nn$random_mean-.794158)<5e-7&&abs(nn$empirical_p_clustering-.447255)<5e-7)
check('Saved null mean and SD match summary',abs(mean(null$mean_nearest_neighbor_distance)-nn$random_mean)<1e-12&&abs(sd(null$mean_nearest_neighbor_distance)-nn$random_sd)<1e-12)
lower_tail_n<-sum(null$mean_nearest_neighbor_distance<=nn$observed)
check('Saved distribution reproduces the existing lower-tail plus-one P',abs((1+lower_tail_n)/(10000+1)-nn$empirical_p_clustering)<1e-12)
check('All 131 saved individual distances match reference membership and mean',nrow(individual)==131&&setequal(individual$vOTU,D)&&
  abs(mean(num(individual$nearest_neighbor_distance))-nn$observed)<1e-12)
nn$Null_distribution_source<-'Original saved 10000 randomization statistics'
nn$Randomization_rerun<-FALSE;nn$Seed_in_original_script<-20261008L;nn$Lower_tail_random_count<-lower_tail_n
nn$Empirical_P_definition<-'(1 + number of saved random distances <= observed) / 10001'
csv(nn,'Figure6_nearest_neighbor_summary.csv');csv(null,'Figure6_nearest_neighbor_null_distribution.csv')
# Obtain the original rectangular node coordinates ONLY for a circular visualization.
# No ladderization, pruning, re-rooting, branch replacement, or clustering is performed.
grDevices::pdf(NULL)
plot.phylo(tree,type='phylogram',use.edge.length=TRUE,show.tip.label=FALSE,plot=FALSE)
co<-get('last_plot.phylo',envir=ape::.PlotPhyloEnv);invisible(dev.off())
check('Original display leaf order preserved',identical(tree$tip.label[order(co$yy[seq_len(Ntip(tree))])],leaf$vOTU))
check('Displayed radial increments equal original edge lengths',max(abs(co$xx[tree$edge[,2]]-co$xx[tree$edge[,1]]-tree$edge.length))<1e-12)
MAX_DEPTH<-max(co$xx);OPEN_ANGLE<-12
theta<-(90+(co$yy-1)*(360-OPEN_ANGLE)/Ntip(tree))*pi/180
radius<-co$xx/MAX_DEPTH
seg<-bind_rows(lapply(seq_len(nrow(tree$edge)),function(i){
  parent<-tree$edge[i,1];child<-tree$edge[i,2]
  angle<-seq(theta[parent],theta[child],length.out=max(2,ceiling(abs(theta[parent]-theta[child])*180/pi/1.2)))
  data.frame(Edge_index=i,x=c(radius[parent]*cos(angle),radius[child]*cos(theta[child])),
    y=c(radius[parent]*sin(angle),radius[child]*sin(theta[child])))
}))
tips<-data.frame(vOTU=tree$tip.label,Tip_node=seq_len(Ntip(tree)),H_reference=tree$tip.label%in%D,
  Tree_order=match(tree$tip.label,leaf$vOTU),Original_root_to_tip_distance=co$xx[seq_len(Ntip(tree))],
  Angle_radians=theta[seq_len(Ntip(tree))],x=radius[seq_len(Ntip(tree))]*cos(theta[seq_len(Ntip(tree))]),
  y=radius[seq_len(Ntip(tree))]*sin(theta[seq_len(Ntip(tree))]))
tips$Membership<-ifelse(tips$H_reference,'H-reference','Other vOTUs')
# Identity markers use a constant-radius annotation ring, not replacement tree edges.
tips$Annotation_radius<-1.048;tips$Ring_x<-tips$Annotation_radius*cos(tips$Angle_radians);tips$Ring_y<-tips$Annotation_radius*sin(tips$Angle_radians)
tips$Label_x<-1.077*cos(tips$Angle_radians);tips$Label_y<-1.077*sin(tips$Angle_radians)
deg<-(tips$Angle_radians*180/pi)%%360;left_side<-cos(tips$Angle_radians)<0
tips$Label_angle<-ifelse(left_side,deg+180,deg);tips$Label_hjust<-ifelse(left_side,1,0)
check('302 annotation markers with 131/171 exact membership',nrow(tips)==302&&sum(tips$H_reference)==131&&sum(!tips$H_reference)==171)
csv(tips,'Figure6_tree_tip_annotation.csv');csv(tips%>%filter(H_reference),'Figure6_Hreference_131members.csv')
csv(seg,'qa/Tree_edge_plot_paths.csv')
csv(data.frame(Edge_index=seq_len(nrow(tree$edge)),Parent_node=tree$edge[,1],Child_node=tree$edge[,2],
  Original_length=tree$edge.length,Displayed_radial_increment=co$xx[tree$edge[,2]]-co$xx[tree$edge[,1]]),
  'qa/Tree_edge_length_validation.csv')
STYLE<-theme_classic(base_size=14,base_family=FONT)+theme(axis.text=element_text(size=13,color=TEXT),
  axis.title=element_text(size=13,color=TEXT),axis.line=element_line(linewidth=.4,color=AXIS),
  axis.ticks=element_line(linewidth=.4,color=AXIS),plot.margin=margin(6,10,5,6),
  legend.title=element_text(size=11.5),legend.text=element_text(size=11),legend.key=element_blank())
tree_plot<-function(labeled=FALSE) {
  p<-ggplot()+geom_path(data=seg,aes(x,y,group=Edge_index),color=TREE_COLOR,linewidth=.22,lineend='round')+
    geom_point(data=tips,aes(x=Ring_x,y=Ring_y,color=Membership),size=if(labeled)1.1 else 1.2)+
    scale_color_manual(values=c('H-reference'=H_COLOR,'Other vOTUs'=OTHER_COLOR),guide='none')+
    coord_equal(xlim=rep(if(labeled)1.40 else 1.12,2)*c(-1,1),ylim=rep(if(labeled)1.40 else 1.12,2)*c(-1,1),expand=FALSE,clip='off')+
    theme_void(base_family=FONT)+theme(plot.margin=margin(3,3,3,3))
  if(labeled)p<-p+geom_text(data=tips,aes(x=Label_x,y=Label_y,label=vOTU,angle=Label_angle,hjust=Label_hjust),
    family=FONT,size=2.7,color=ifelse(tips$H_reference,H_COLOR,'#53616B'),show.legend=FALSE)
  p
}
pA<-tree_plot(FALSE);pFull<-tree_plot(TRUE)
plot_e<-stats;plot_e$k_factor<-factor(plot_e$k,levels=rev(K_VALUES))
MAX_RATIO<-max(plot_e$Enrichment_ratio)
pB<-ggplot(plot_e,aes(Cluster_index,k_factor))+
  geom_point(aes(size=Cluster_size,fill=Enrichment_ratio),shape=21,color='#596A74',stroke=.35)+
  scale_size_area(max_size=6.5,breaks=c(1,25,50,100),name='Cluster size (vOTUs)')+
  scale_fill_gradientn(colors=c('#D8E2E8','#F1F4F5',H_COLOR),values=c(0,1/MAX_RATIO,1),limits=c(0,MAX_RATIO),
    breaks=c(0,1,2),name='Observed / expected',guide=guide_colourbar(display='rectangles',barwidth=unit(1.65,'in'),barheight=unit(.13,'in'),title.position='top'))+
  scale_x_continuous(limits=c(.4,20.6),breaks=c(1,5,10,15,20),expand=expansion(mult=0))+
  scale_y_discrete(labels=function(z)paste0('k = ',z),expand=expansion(add=.65))+
  labs(x='Cluster index within each k',y='Branch-cut level')+STYLE+
  theme(panel.grid.major.y=element_line(color=GRID,linewidth=.4),legend.position='bottom',legend.box='horizontal',
    legend.spacing.x=unit(2,'mm'),legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0))+
  guides(size=guide_legend(title.position='top',override.aes=list(fill='#BAC6CD')))
HIST_BREAKS<-pretty(range(null$mean_nearest_neighbor_distance),n=40)
pC<-ggplot(null,aes(mean_nearest_neighbor_distance))+
  geom_histogram(breaks=HIST_BREAKS,fill=NULL_COLOR,color='white',linewidth=.25)+
  geom_vline(xintercept=nn$observed,color=H_COLOR,linewidth=.9)+
  geom_vline(xintercept=nn$random_mean,color=NULL_MEAN_COLOR,linewidth=.8,linetype='dashed')+
  labs(x='Mean nearest-neighbor distance on the BIONJ tree',y='Frequency')+STYLE+
  scale_x_continuous(breaks=function(z)pretty(z,n=5),
    labels=function(z)ifelse(is.na(z),NA_character_,sprintf('%.2f',z)))+
  scale_y_continuous(expand=expansion(mult=c(0,.06)))+
  theme(legend.position='none',axis.title.x=element_text(size=12.5))
grDevices::cairo_pdf(file.path(OUT,'qa/Font_metrics_device.pdf'),width=16,height=11,family=FONT)
gA<-ggplotGrob(pA);gFull<-ggplotGrob(pFull);gB<-ggplotGrob(pB);gC<-ggplotGrob(pC)
invisible(dev.off())
A_W<-8.40;R_W<-6.94;GAP<-.30;W<-A_W+R_W+GAP;H<-10.64;MARGIN<-.18
ROW_GAP<-.34;R_H<-(H-ROW_GAP)/2;HEADER<-.64
draw_header<-function(letter,title,width,size=17) {
  grid.text(letter,x=unit(2,'mm'),y=unit(1,'npc')-unit(1,'mm'),just=c('left','top'),
    gp=gpar(fontfamily=FONT,fontsize=22,fontface='bold',col=TEXT))
  grid.text(title,x=unit(11,'mm'),y=unit(1,'npc')-unit(1.5,'mm'),just=c('left','top'),
    gp=gpar(fontfamily=FONT,fontsize=size,fontface='bold',col=TEXT,lineheight=1.05))
  tw<-convertWidth(grobWidth(textGrob(title,gp=gpar(fontfamily=FONT,fontsize=size,fontface='bold'))),'in',valueOnly=TRUE)
  TEXT_CHECKS[[length(TEXT_CHECKS)+1L]]<<-data.frame(Device=names(dev.cur()),Item=paste(letter,'title'),
    Text_width_in=tw,Available_width_in=width-11/25.4,Fits=tw<width-11/25.4)
}
key<-function(label,color,x,y,width,line=FALSE,dashed=FALSE,point=FALSE,size=13) {
  if(line)grid.lines(x=unit(c(x,x+.22),'in'),y=rep(y,2),gp=gpar(col=color,lwd=1.6,lty=if(dashed)'dashed'else'solid'))
  else if(point)grid.points(x=unit(x+.11,'in'),y=y,pch=16,size=unit(2.3,'mm'),gp=gpar(col=color))
  else grid.rect(x=unit(x+.11,'in'),y=y,width=unit(.18,'in'),height=unit(.12,'in'),gp=gpar(fill=color,col=NA))
  grid.text(label,x=unit(x+.30,'in'),y=y,just='left',gp=gpar(fontfamily=FONT,fontsize=size,col=TEXT))
  tw<-convertWidth(grobWidth(textGrob(label,gp=gpar(fontfamily=FONT,fontsize=size))),'in',valueOnly=TRUE)
  TEXT_CHECKS[[length(TEXT_CHECKS)+1L]]<<-data.frame(Device=names(dev.cur()),Item=label,Text_width_in=x+.30+tw,Available_width_in=width,Fits=x+.30+tw<width)
}
draw_A_footer<-function(width) {
  key(sprintf('H-reference (n = %d)',length(D)),H_COLOR,.55,.78,width,point=TRUE,size=14)
  key(sprintf('Other vOTUs (n = %d)',Ntip(tree)-length(D)),OTHER_COLOR,4.55,.78,width,point=TRUE,size=14)
  grid.text(sprintf('%d vOTUs | Original topology and branch lengths',Ntip(tree)),x=.5,y=.48,
    gp=gpar(fontfamily=FONT,fontsize=13.5,col=TEXT))
  grid.text('Outer dots show H-reference membership.\nBranch lengths represent proteomic similarity distances, not evolutionary time.',x=.5,y=.17,
    gp=gpar(fontfamily=FONT,fontsize=12.3,col='#59656D',lineheight=1.12))
}
draw_B_footer<-function() {
  grid.text(sprintf('%d/%d significant after BH correction   |   Minimum q = %.4f',sum(stats$BH_q<.05),nrow(stats),min(stats$BH_q)),
    x=.5,y=.66,gp=gpar(fontfamily=FONT,fontsize=13,col=TEXT))
  grid.text(sprintf('%d tests across %d different member sets; no significance stars',nrow(stats),nrow(audit)),
    x=.5,y=.22,gp=gpar(fontfamily=FONT,fontsize=11.5,col='#59656D'))
}
draw_C_footer<-function(width) {
  key('Observed H-reference',H_COLOR,.20,.84,width,line=TRUE,size=12)
  key('Random-set mean',NULL_MEAN_COLOR,3.65,.84,width,line=TRUE,dashed=TRUE,size=12)
  key('Randomized reference distribution (10,000 saved values)',NULL_COLOR,.20,.54,width,size=12)
  grid.text(sprintf('Observed = %.6f   |   Null mean = %.6f\nOne-sided empirical P = %.4f',nn$observed,nn$random_mean,nn$empirical_p_clustering),
    x=.5,y=.17,gp=gpar(fontfamily=FONT,fontsize=12.5,col=TEXT,lineheight=1.05))
}
draw_A<-function(width,height,labeled=FALSE) {
  header<-.64;footer<-if(labeled)1.12 else 1.20
  pushViewport(viewport(layout=grid.layout(3,1,heights=unit(c(header,height-header-footer,footer),'in'))))
  pushViewport(viewport(layout.pos.row=1));draw_header(if(labeled)'S'else'A',
    if(labeled)'Complete labeled ViPTreeGen BIONJ proteomic similarity tree'else'ViPTreeGen BIONJ\nproteomic similarity tree',width);popViewport()
  pushViewport(viewport(layout.pos.row=2));grid.draw(if(labeled)gFull else gA);popViewport()
  pushViewport(viewport(layout.pos.row=3));draw_A_footer(width);popViewport(2)
}
draw_right<-function(panel,width,height) {
  footer<-if(panel=='B').64 else 1.10
  pushViewport(viewport(layout=grid.layout(3,1,heights=unit(c(HEADER,height-HEADER-footer,footer),'in'))))
  pushViewport(viewport(layout.pos.row=1));draw_header(panel,if(panel=='B')'Branch-level enrichment of\nH-reference members'else'Nearest-neighbor distance\nrandomization test',width);popViewport()
  pushViewport(viewport(layout.pos.row=2));grid.draw(if(panel=='B')gB else gC);popViewport()
  pushViewport(viewport(layout.pos.row=3));if(panel=='B')draw_B_footer()else draw_C_footer(width);popViewport(2)
}
draw_main<-function() {
  grid.newpage();pushViewport(viewport(x=.5,y=.5,width=unit(W,'in'),height=unit(H,'in'),
    layout=grid.layout(3,3,widths=unit(c(A_W,GAP,R_W),'in'),heights=unit(c(R_H,ROW_GAP,R_H),'in'))))
  pushViewport(viewport(layout.pos.row=1:3,layout.pos.col=1));draw_A(A_W,H);popViewport()
  for(j in c(1,3)) {
    panel<-if(j==1)'B'else'C';pushViewport(viewport(layout.pos.row=j,layout.pos.col=3))
    BOUNDS[[length(BOUNDS)+1L]]<<-data.frame(Device=names(dev.cur()),Panel=panel,
      Width_in=convertWidth(unit(1,'npc'),'in',valueOnly=TRUE),Height_in=convertHeight(unit(1,'npc'),'in',valueOnly=TRUE),
      Left_in=MARGIN+A_W+GAP,Top_in=if(j==1)11-MARGIN else 11-MARGIN-R_H-ROW_GAP)
    draw_right(panel,R_W,R_H);popViewport()
  }
  popViewport()
}
export<-function(name,fun,width,height) {
  grDevices::cairo_pdf(file.path(OUT,paste0(name,'.pdf')),width=width,height=height,family=FONT,onefile=TRUE)
  fun();invisible(dev.off())
  ragg::agg_png(file.path(OUT,paste0(name,'.png')),width=width,height=height,units='in',res=600,background='white')
  fun();invisible(dev.off())
  EXPORTS[[length(EXPORTS)+1L]]<<-data.frame(File_stem=name,Width_in=width,Height_in=height,PNG_dpi=600,Font=FONT)
}
export('Figure6_ABC_final',draw_main,16,11)
export('Figure6_A_tree',function(){grid.newpage();draw_A(A_W,H)},A_W,H)
export('Figure6_B_enrichment',function(){grid.newpage();draw_right('B',R_W,R_H)},R_W,R_H)
export('Figure6_C_randomization',function(){grid.newpage();draw_right('C',R_W,R_H)},R_W,R_H)
export('FigureS_full_BIONJ_tree_labeled',function(){grid.newpage();draw_A(18,18,TRUE)},18,18)
csv(bind_rows(EXPORTS),'Figure6_export_dimensions.csv');csv(bind_rows(TEXT_CHECKS),'qa/Text_width_checks.csv');csv(bind_rows(BOUNDS),'qa/Panel_outer_bounds.csv')
check('All measured titles and legend labels fit',all(bind_rows(TEXT_CHECKS)$Fits))
check('B and C have identical external width and height',length(unique(bind_rows(BOUNDS)$Width_in))==1&&length(unique(bind_rows(BOUNDS)$Height_in))==1)
for(panel in c('A','B','C','Full')) {
  built<-ggplot_build(get(paste0('p',panel)))
  for(j in seq_along(built$data))csv(built$data[[j]],sprintf('qa/Built_%s_layer_%02d.csv',panel,j))
  if(panel=='B')check('All 50 original enrichment tests plotted',nrow(built$data[[1]])==50)
  if(panel=='C') {
    check('Histogram frequencies sum to all saved 10000 values',sum(built$data[[1]]$count)==10000)
    axis_labels<-built$layout$panel_params[[1]]$x$get_labels()
    axis_labels<-axis_labels[!is.na(axis_labels)]
    csv(data.frame(Label=axis_labels),'qa/C_axis_tick_labels.csv')
    check('C axis labels explicitly formatted to two decimals',all(grepl('^[0-9][.][0-9]{2}$',axis_labels)))
  }
  if(panel%in%c('A','Full'))check(paste(panel,'tree contains all 302 annotation markers'),nrow(built$data[[2]])==302)
  if(panel=='Full')check('Full tree contains all 302 original ID labels',nrow(built$data[[3]])==302&&setequal(built$data[[3]]$label,tree$tip.label))
}
check('Original tree object topology and lengths unchanged',identical(tree$edge,original_tree$edge)&&identical(tree$edge.length,original_tree$edge.length)&&
  identical(tree$tip.label,original_tree$tip.label)&&identical(tree$root.edge,original_tree$root.edge))
after<-data.frame(Path=original_paths,Bytes=file.info(original_paths)$size,Modified_time=as.character(file.info(original_paths)$mtime),
  MD5=unname(tools::md5sum(original_paths)))
csv(after,'qa/Original_file_MD5_after.csv')
check('All original inputs and historical outputs unchanged',identical(before,after),paste(length(original_paths),'protected files'))
pkg<-c('ape','ggplot2','readr','dplyr','grid','ragg','jsonlite')
csv(data.frame(Package=c('R',pkg),Version=c(as.character(getRversion()),vapply(pkg,function(z)as.character(packageVersion(z)),character(1)))),
  'Figure6_package_versions.csv')
writeLines(capture.output(sessionInfo()),file.path(OUT,'Figure6_sessionInfo.txt'),useBytes=TRUE)
caption_en<-paste0('**Figure 6. Proteomic similarity distribution of donor-reference vOTUs.** ',
  '(A) Circular display of the existing ViPTreeGen BIONJ tree of ',Ntip(tree),' Caudoviricetes vOTUs, preserving original topology, branch lengths and leaf order. ',
  'Outer dots identify ',length(D),' H-reference members (teal) and ',Ntip(tree)-length(D),' other members (grey); their common-radius placement is an identity annotation and does not replace terminal branch lengths. ',
  'H-reference denotes detection in either H_1 or H_2, technical reference measurements from the same human donor. Branch lengths represent proteomic similarity distances rather than evolutionary time. ',
  '(B) All ',nrow(stats),' existing cluster enrichment tests at k = 5, 10, 15 and 20, representing ',nrow(audit),' different member sets. ',
  'Point size indicates cluster size; fill indicates the observed-to-expected H-reference count ratio, with expected count = 131 × cluster size / 302. ',
  'Existing one-sided enrichment P values and global BH correction over all 50 tests are retained. No cluster is significant after correction (minimum q = ',sprintf('%.4f',min(stats$BH_q)),'). ',
  '(C) Histogram of the ',nrow(null),' original saved random-set mean nearest-neighbor distances. The teal solid line marks the H-reference observation; the ochre dashed line marks the random-set mean. ',
  'Random sets contained 131 members drawn without replacement from 302. Existing observed distance = ',sprintf('%.6f',nn$observed),
  ', random-set mean = ',sprintf('%.6f',nn$random_mean),', and one-sided clustering P = ',sprintf('%.4f',nn$empirical_p_clustering),
  '. The lower-tail P uses the plus-one correction. No randomization was rerun. ',
  'These tests evaluate the distribution of the fixed H-reference set and do not directly test preservation-specific lineage selection, donor transmission or stable engraftment.')
caption_cn<-paste0('**图6. 供体参考vOTU在蛋白组相似性空间中的分布特征。** ',
  '（A）302个Caudoviricetes vOTU的已有ViPTreeGen BIONJ蛋白组相似性树，采用环形布局，保持原始拓扑、枝长及叶序。外圈青绿色点表示131个H-reference成员，浅灰点表示171个其他成员；外圈固定半径仅用于身份注释，不替代真实枝长。',
  'H-reference为同一人源供体两次技术参考H_1/H_2中至少一次检出的集合。枝长表示蛋白组相似性距离，不表示进化时间。',
  '（B）完整展示k=5、10、15和20四个划分水平的50项既有分支簇富集检验，对应30种不同成员集合。点大小表示簇成员数量，颜色表示观察供体参考成员数与期望数之比；期望数=131×簇大小/302。沿用原始单侧经验P和50项统一BH校正q，未发现显著富集簇，最小q=',sprintf('%.4f',min(stats$BH_q)),'。',
  '（C）读取原始保存的10,000次随机集合平均最近邻距离，绘制频数直方图。青绿色实线表示观察值，赭色虚线表示随机均值。观察值=',sprintf('%.6f',nn$observed),
  '，随机均值=',sprintf('%.6f',nn$random_mean),'，加一校正的单侧聚集经验P=',sprintf('%.4f',nn$empirical_p_clustering),
  '。本次未重新运行随机抽样。上述检验评价固定供体参考集合的空间分布，不能直接排除保存策略相关的谱系选择性检出，也不能证明供体传播或稳定定植。')
writeLines(c('# Figure 6 中英文图注','','## 中文','',caption_cn,'','## English','',caption_en,'',
  '## Full labeled supplementary tree','',
  '**Figure S. Full labeled BIONJ proteomic similarity tree.** All 302 original vOTU IDs are shown with unchanged topology, branch lengths, leaf order and H-reference identity. Radial text placement and the common-radius membership annotation are graphical layouts; they do not alter the tree or imply evolutionary time.'),
  file.path(OUT,'Figure6_caption_CN_EN.md'),useBytes=TRUE)
paragraph<-paste0('为评价供体参考成员在蛋白组相似性空间中的分布，将131个H-reference成员映射至302个Caudoviricetes vOTU的已有ViPTreeGen BIONJ树（图6A）。',
  '在k=5、10、15和20四个分支划分水平，共保留50项簇层面富集检验，对应30种不同成员集合；部分分支在不同划分水平重复出现。',
  '经50项检验统一BH校正后，未检出显著富集簇（最小q=',sprintf('%.4f',min(stats$BH_q)),'；图6B）。',
  'H-reference成员的平均树上最近邻距离为',sprintf('%.6f',nn$observed),'，10,000个同规模随机集合的均值为',sprintf('%.6f',nn$random_mean),
  '，单侧聚集经验P=',sprintf('%.6f',nn$empirical_p_clustering),'（图6C）。',
  '上述结果未提供该供体参考集合局部分支富集或整体聚集的统计支持。该分析针对固定H-reference集合，不能据此排除不同保存策略对某些病毒谱系的选择性检出，亦不能推断噬菌体传播或长期定植。')
writeLines(c('# Figure 6 中文Results','',paragraph,'',
  '| 指标 | 原始真实结果 |','|---|---:|',sprintf('| 树末端数 | %d |',Ntip(tree)),sprintf('| H-reference / other | %d / %d |',length(D),Ntip(tree)-length(D)),
  sprintf('| 簇检验 / 不同成员集合 | %d / %d |',nrow(stats),nrow(audit)),sprintf('| BH显著簇 | %d |',sum(stats$BH_q<.05)),
  sprintf('| 最小BH q | %.15f |',min(stats$BH_q)),sprintf('| 最近邻观察值 | %.15f |',nn$observed),
  sprintf('| 随机均值 | %.15f |',nn$random_mean),sprintf('| 单侧经验P | %.15f |',nn$empirical_p_clustering)),
  file.path(OUT,'Figure6_results_summary_CN.md'),useBytes=TRUE)
methods<-c('# Figure 6 方法与复现说明','',
  '本次只读取已有Newick、分支统计与逐次最近邻随机分布，未运行原分析脚本。原树和原统计结果不覆盖。',
  '原分析按分支剩余最大叶深度递归拆分，保留k=5、10、15和20共50项检验。分支跨层级重复，30种成员集合从tree_cluster_membership.csv精确恢复；MS01–MS30为原CSV首次出现顺序的稳定审计编号，不是独立生物学谱系名称。',
  '原抽样从302个成员无放回抽取131个，重复10000次，种子20261008。分支富集事件为随机落入分支的成员数≥观察数；最近邻聚集事件为随机集合平均最近邻距离≤观察距离。两者原经验P均使用加一校正。沿用50项全局BH列FDR；FDR_within_k仅附表保存，不代替全局q。',
  '绘图效果量Expected_count=131×cluster_size/302，ratio=observed/expected；这些新派生绘图字段不改变P、q或分支定义。',
  '原始10,000个最近邻统计量完整存在，本次直接读取。仅核验它们的均值、SD、下尾计数与原摘要一致，没有生成替代随机值。直方图频数总和=10000。',
  '圆形图使用ape读取原树并取得原始有枝长的矩形节点坐标。原始节点深度统一线性缩放为半径，叶序映射为角度；每条原边的径向增量与原枝长一致。角向弧线只连接同一节点分支，不替代或加到统计树距离中。原始树未ladderize、reroot、剪枝或重聚类。12度视觉开口防止最首末叶的身份点与补充标签拥挤。',
  '身份点位于统一外圈半径，仅表示Yes/No。未将末端枝长延长至外圈。主图不显示302个名字；补充图保持所有原始vOTU ID。',
  '脚本使用ape、ggplot2和grid原生矢量元素；没有对已安装的ggtree进行兼容性修改。',
  '复现："D:/Program Files/R/R-4.4.1/bin/Rscript.exe" "G:/2026_ME/codex_result2/Figure6_Proteomic_Tree_final/Figure6_analysis_and_plot.R"',
  '可选参数：项目根目录、输出目录。已有主图时自动创建run子目录。')
writeLines(methods,file.path(OUT,'Figure6_methods_and_reproduction.md'),useBytes=TRUE)
qc<-c('# Figure 6 核验报告','',
  sprintf('实际运行Windows R %s。输入绝对路径、大小、修改时间及MD5见Figure6_source_manifest.csv。',getRversion()),
  sprintf('原树MD5=%s，与原分析审计相同。',unname(tools::md5sum(P['tree']))),
  'Newick正常读取，302个唯一Caudoviricetes末端；H-reference完整131个，其余171个。原17列相对丰度与用户选定根目录主表一致。H_1/H_2为同一供体技术参考。',
  '树对象的edge、edge.length、tip.label、root.edge未变。每条绘图径向增量与原枝长一致；不使用等长cladogram。身份外圈属于注释，与树枝终点不同。',
  '50项原始富集检验全部保留，真实成员集合去重为30种；每一簇人数及H-reference数均与原始成员矩阵一致。P和全局BH q直接读取，未重新执行BH或随机富集检验。',
  sprintf('显著簇=%d/50；最小q=%.15f。',sum(stats$BH_q<.05),min(stats$BH_q)),
  sprintf('原始最近邻观察值=%.15f；随机均值=%.15f；单侧经验P=%.15f。',nn$observed,nn$random_mean,nn$empirical_p_clustering),
  sprintf('直接读取原始10000次逐次随机值，下尾事件次数=%d，(1+次数)/10001与原始P一致；未重新抽样。',lower_tail_n),
  '富集方向：随机成员数≥观察数。最近邻聚集方向：随机距离≤观察距离。',
  '主图16×11英寸、9600×6600像素600dpi；补充完整标注图18×18英寸。PDF由Cairo输出Arial字体矢量元素，色条使用矩形矢量绘制。',
  sprintf('左侧A宽度%.2f英寸，占可用宽度%.1f%%；右侧B/C等宽%.2f英寸、等高%.2f英寸。',A_W,100*A_W/W,R_W,R_H),
  sprintf('全部%d个原始输入及历史输出文件MD5、大小及修改时间不变。',length(original_paths)),
  'R检查详见qa/R_validation_checks.csv；枝长、绘图数据、50项映射及成员集合审计均已输出。',
  '', '## 渲染核验','',
  'R图件已生成。正式交付前将分别读取PNG、渲染PDF，检查标签、图例、矢量资源、字体与分辨率，记录独立核验结果。',
  '', '## 解释范围','',
  '该结果描述固定供体参考集合在相似性树上的分布，不能直接作为不同处理组谱系选择性的阴性检验。无显著富集不等于不存在谱系效应。树枝不是进化时间。')
writeLines(qc,file.path(OUT,'Figure6_validation_report.md'),useBytes=TRUE)
writeLines(c('# Figure 6','',
  'Figure6_ABC_final为主图，A为原树，B为全部50项富集效果量，C为保存的10000次随机化分布。独立图件及带302个ID的补充图同步输出。',
  '输入溯源与结果核验见Figure6_validation_report.md，正式图注见Figure6_caption_CN_EN.md。',
  '完整代码和软件版本保留；再运行时保存到独立run子目录。无原始文件修改，未重新建树，未运行新的随机化检验。'),file.path(OUT,'README.md'),useBytes=TRUE)
required<-c(paste0(c('Figure6_ABC_final','Figure6_A_tree','Figure6_B_enrichment','Figure6_C_randomization','FigureS_full_BIONJ_tree_labeled'),'.pdf'),
  paste0(c('Figure6_ABC_final','Figure6_A_tree','Figure6_B_enrichment','Figure6_C_randomization','FigureS_full_BIONJ_tree_labeled'),'.png'),
  'Figure6_tree_tip_annotation.csv','Figure6_Hreference_131members.csv','Figure6_cluster_enrichment_50tests.csv',
  'Figure6_cluster_unique_set_audit.csv','Figure6_nearest_neighbor_summary.csv','Figure6_nearest_neighbor_null_distribution.csv',
  'Figure6_analysis_and_plot.R','Figure6_caption_CN_EN.md','Figure6_results_summary_CN.md','Figure6_validation_report.md',
  'Figure6_source_manifest.csv','Figure6_sessionInfo.txt')
check('All mandatory outputs exist and are nonempty',all(file.exists(file.path(OUT,required)))&&all(file.info(file.path(OUT,required))$size>0))
files<-list.files(OUT,recursive=TRUE,full.names=TRUE)
files<-files[basename(files)!='Figure6_output_manifest_MD5.csv'&!grepl('R_run_log',files)]
csv(data.frame(Path=files,Bytes=file.info(files)$size,MD5=unname(tools::md5sum(files))),'Figure6_output_manifest_MD5.csv')
message('COMPLETE: ',normalizePath(OUT,winslash='/'))
print(nn);message('Cluster tests: ',nrow(stats),'; unique sets: ',nrow(audit),'; significant: ',sum(stats$BH_q<.05),'; min q: ',min(stats$BH_q))
