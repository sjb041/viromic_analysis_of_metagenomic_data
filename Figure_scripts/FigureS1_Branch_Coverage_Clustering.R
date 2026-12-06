#!/usr/bin/env Rscript
# Windows R 4.4.1; real detections, original BIONJ tree, new reference-set sampling.
# Usage: Rscript FigureS_branchCoverage_SES_analysis.R [project_root] [new_output_dir]
options(stringsAsFactors=FALSE, digits=17)
invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
stopifnot(as.character(getRversion())=='4.4.1')
suppressPackageStartupMessages({library(ape);library(readr);library(dplyr)
  library(tidyr);library(ggplot2);library(patchwork);library(matrixStats)})
stopifnot(requireNamespace('ragg',quietly=TRUE))
args<-commandArgs(trailingOnly=TRUE)
ROOT<-if(length(args))args[1]else'G:/2026_ME/codex_result2'
BASE<-if(length(args)>1)args[2]else file.path(ROOT,'Figure6_Proteomic_Tree_final/Supplementary_branch_coverage_SES')
OUT<-if(file.exists(file.path(BASE,'FigureS_mouse_level_MNTD_SES.csv')))
  file.path(BASE,paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))else BASE
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
for(d in c('qa','qa/null_draws'))dir.create(file.path(OUT,d),recursive=TRUE,showWarnings=FALSE)
script<-sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])
if(file.exists(script)&&normalizePath(script,winslash='/')!=normalizePath(file.path(OUT,basename(script)),winslash='/',mustWork=FALSE))
  file.copy(script,file.path(OUT,basename(script)),overwrite=FALSE)
GROUPS<-c('F1','F2','FG','L1','L2');MICE<-unlist(lapply(GROUPS,function(g)paste0(g,'_',1:3)),use.names=FALSE)
K_VALUES<-c(5L,10L,15L,20L);B<-10000L;SEED<-20261014L
COLS<-c(F1='#2C827C',F2='#C18D50',FG='#7B70A8',L1='#BC718B',L2='#78956D')
FONT<-'Arial';TEXT<-'#26333C';AXIS<-'#46545E';GRID<-'#E8ECEF'
CHECKS<-list();csv<-function(d,n)write_csv(d,file.path(OUT,n),na='NA')
check<-function(n,ok,detail=''){
  CHECKS[[length(CHECKS)+1L]]<<-data.frame(Check=n,Status=if(isTRUE(ok))'PASS'else'FAIL',Detail=detail)
  csv(bind_rows(CHECKS),'qa/R_validation_checks.csv')
  if(!isTRUE(ok))stop(n,': ',detail)
}
rd<-function(p)read_delim(p,delim=if(tolower(tools::file_ext(p))%in%c('tsv','txt'))'\t'else',',
  col_types=cols(.default=col_character()),name_repair='minimal',na=c('NA',''),progress=FALSE,show_col_types=FALSE)
num<-function(v)if(is.numeric(v))v else suppressWarnings(as.numeric(v))
P_rel<-c(tree='phylogeny/all.bionj.desc.newick',master='votu_master.tsv',
  href='Figure6_Proteomic_Tree_final/Figure6_Hreference_131members.csv',
  reference_original='donor_votu_retention_results/H_donor_reference_votus.tsv',
  tree_meta='phylogeny/metadata_ordered.tsv',leaf_order='phylogeny/leaf_order.tsv',
  sample_meta='beta_diversity_FEAST_final/01_sample_metadata.csv',
  cluster_logic='results/ecological_enrichment/ecological_enrichment_analysis.R',
  cluster_members='results/ecological_enrichment/tree_cluster_membership.csv',
  enrichment='results/ecological_enrichment/H_reference_cluster_enrichment.csv',
  nearest_original='results/ecological_enrichment/H_reference_nearest_neighbor_test.csv',
  Figure6_script='Figure6_Proteomic_Tree_final/Figure6_analysis_and_plot.R',
  Figure6_report='Figure6_Proteomic_Tree_final/Figure6_validation_report.md',
  Figure3_mouse='Figure3_Hreference_final/Figure3_stratified_20261013/Figure3_A_Mouse_level.csv',
  Figure3_group='Figure3_Hreference_final/Figure3_stratified_20261013/Figure3_B_Group_level.csv',
  Figure5_palette='Figure5_SCFA_module_final/Figure5_palette_from_Figure3_Figure4.csv')
P<-setNames(file.path(ROOT,unname(P_rel)),names(P_rel))
check('Every selected original input exists',all(file.exists(P)))
tables<-lapply(P[names(P)%in%c('master','href','reference_original','tree_meta','leaf_order','sample_meta',
  'cluster_members','enrichment','nearest_original','Figure3_mouse','Figure3_group','Figure5_palette')],rd)
columns<-vapply(names(P),function(r)if(r%in%names(tables))paste(names(tables[[r]]),collapse=' | ')else
  if(r=='tree')'Newick tip IDs, topology, original edge lengths'else'UTF-8 source script/report',character(1))
manifest<-data.frame(Role=names(P),Path=gsub('\\\\','/',unname(P)),Bytes=file.info(P)$size,
  Modified_time=as.character(file.info(P)$mtime),MD5=unname(tools::md5sum(P)),Fields=unname(columns),
  Selection_basis=ifelse(names(P)=='master','User-selected root master; same hash as formal Figure 6',
    ifelse(names(P)=='tree','Original Figure 6 desc tree; no rebuilding',
      ifelse(names(P)%in%c('Figure3_mouse','Figure3_group'),'Read-only verification; never substitutes for vOTU matrix',
        'Formal Figure 6 inputs or exact-ID cross-check'))))
csv(manifest,'FigureS_source_manifest.csv')
candidates<-unique(c(unname(P),list.files(file.path(ROOT,'phylogeny'),pattern='^all[.]bionj[.]desc.*[.]newick$|^metadata_ordered.*[.]tsv$',full.names=TRUE),
  file.path(ROOT,c('results2/votu_master_S2.tsv','votu_master_S2.tsv','votu_master_S3.tsv','votu_master_S4.tsv'))))
candidates<-candidates[file.exists(candidates)]
csv(data.frame(Path=gsub('\\\\','/',candidates),Bytes=file.info(candidates)$size,MD5=unname(tools::md5sum(candidates)),
  Selected=candidates%in%P,Reason=ifelse(candidates%in%P,'Formal Figure 6 provenance / source audit',
    'Unselected historical alternative; root master and original desc tree retained')),'FigureS_candidate_input_versions.csv')
hist_paths<-unique(c(unname(P),unlist(lapply(file.path(ROOT,c('Figure6_Proteomic_Tree_final','results/ecological_enrichment',
  'Figure3_Hreference_final','Figure4_H88_4panel_final','Figure5_SCFA_module_final')),function(d)list.files(d,recursive=TRUE,full.names=TRUE)))))
hist_paths<-hist_paths[file.exists(hist_paths)&!startsWith(gsub('\\\\','/',hist_paths),paste0(gsub('\\\\','/',BASE),'/'))]
before<-data.frame(Path=gsub('\\\\','/',hist_paths),Bytes=file.info(hist_paths)$size,
  Modified_time=as.character(file.info(hist_paths)$mtime),MD5=unname(tools::md5sum(hist_paths)))
csv(before,'qa/Original_file_MD5_before.csv')

# Audit original 308-catalogue relative abundance and exact sample IDs.
master<-tables$master;meta<-tables$tree_meta;ref<-tables$href;smeta<-tables$sample_meta
check('308 unique nonmissing original vOTU IDs',nrow(master)==308&&!anyDuplicated(master$vOTU)&&!anyNA(master$vOTU)&&all(nzchar(master$vOTU)))
check('Selected root master hash matches formal Figure 6',unname(tools::md5sum(P['master']))=='4ab94ed28197cdc4d8b4ddcd8dbca0b0')
rel_cols<-grep('^rel_abun_',names(master),value=TRUE)
check('Only original 17 relative-abundance columns selected',setequal(rel_cols,paste0('rel_abun_',c(MICE,'H_1','H_2')))&&length(rel_cols)==17)
A<-sapply(master[rel_cols],num);rownames(A)<-master$vOTU;colnames(A)<-sub('^rel_abun_','',rel_cols)
check('All abundance values finite nonnegative with positive column sums',all(is.finite(A))&&all(A>=0)&&all(colSums(A)>0))
check('Original relative abundance sums to one; no new threshold or pseudocount',max(abs(colSums(A)-1))<1e-8)
check('Metadata sample IDs unique and include all recipients',!anyDuplicated(smeta$sample_id)&&all(MICE%in%smeta$sample_id))
smeta<-smeta[match(MICE,smeta$sample_id),]
check('Five true groups n=3 exact IDs',identical(smeta$sample_id,MICE)&&identical(smeta$group,rep(GROUPS,each=3)))
csv(smeta,'FigureS_sample_metadata_used.csv')
csv(data.frame(Group=GROUPS,Colour=unname(COLS),Basis='Explicit palette supplied in this supplementary task'),
  'FigureS_palette_used.csv')
csv(tables$Figure5_palette,'qa/Prior_Figure3_5_palette_read_only.csv')
H<-ref$vOTU
root_H<-rownames(A)[A[,'H_1']>0|A[,'H_2']>0]
check('131 H-reference unique IDs match root union and original reference',length(H)==131&&!anyDuplicated(H)&&
  setequal(H,root_H)&&setequal(H,tables$reference_original$vOTU))
write_csv(data.frame(vOTU=rownames(A),A[,MICE,drop=FALSE],check.names=FALSE),file.path(OUT,'FigureS_308_original_relative_abundance.csv'))
csv(data.frame(Draw_index=seq_along(H),vOTU=H),'FigureS_Hreference_draw_index.csv')
DET<-A[H,MICE,drop=FALSE]>0
csv(data.frame(vOTU=H,1L*DET,check.names=FALSE),'FigureS_Hreference_detection_matrix.csv')
unions<-lapply(GROUPS,function(g)rownames(A)[rowSums(A[,paste0(g,'_',1:3),drop=FALSE]>0)>0]);names(unions)<-GROUPS
unions_H<-lapply(unions,intersect,y=H)
cores_H<-lapply(GROUPS,function(g)H[rowSums(DET[,paste0(g,'_',1:3),drop=FALSE])==3]);names(cores_H)<-GROUPS
gm<-tables$Figure3_group[match(GROUPS,tables$Figure3_group$group),]
check('True unions agree with Figure 3; no group-core substitution',all(lengths(unions_H)==num(gm$union_shared_n)))
check('Core sets agree with Figure 3 only as a verification',all(lengths(cores_H)==num(gm$core_n)))
oldmouse<-tables$Figure3_mouse[match(MICE,tables$Figure3_mouse$sample_id),]
check('All 15 detected H-reference counts agree with Figure 3',identical(oldmouse$sample_id,MICE)&&
  all(colSums(DET)==num(oldmouse$detect_n)))
csv(data.frame(group=GROUPS,union_href_n=lengths(unions_H),core_href_n=lengths(cores_H),
  union_all_votu_n=lengths(unions)),'FigureS_group_union_core_verification.csv')

# Read the original tree, never alter it. Reproduce the original topology-preserving split.
tree<-read.tree(P['tree']);tree_original<-unserialize(serialize(tree,NULL));n<-Ntip(tree)
check('Exactly 302 unique tree terminal IDs',n==302&&!anyDuplicated(tree$tip.label)&&!anyNA(tree$tip.label))
check('Original finite nonnegative lengths for all 602 edges',nrow(tree$edge)==602&&all(is.finite(tree$edge.length))&&all(tree$edge.length>=0))
check('Tree IDs exactly match Caudoviricetes metadata',setequal(tree$tip.label,meta$vOTU)&&nrow(meta)==302&&all(meta$viral_Class=='Caudoviricetes'))
check('Leaf order used by original split is retained',identical(meta$vOTU,tables$leaf_order$vOTU))
check('131 H-reference members all lie on the original tree',all(H%in%tree$tip.label)&&setequal(H,meta$vOTU[num(meta$H_reference)==1]))
check('Tree metadata abundance agrees with chosen root master',max(abs(sapply(meta[rel_cols],num)-A[match(meta$vOTU,rownames(A)),colnames(A)]))<1e-12)
check('Tree hash unchanged from Figure 6 provenance',unname(tools::md5sum(P['tree']))=='7571a2336f3eaedb28e1a436238a9565')
logic<-paste(readLines(P['cluster_logic'],encoding='UTF-8',warn=FALSE),collapse='\n')
check('Original greatest-height clade split logic found',grepl('pick<-eligible[which.max(sapply(nodes[eligible],height))]',logic,fixed=TRUE)&&
  grepl('order(sapply(nodes,function(z)min(match(tree$tip.label[desc(z)],meta$vOTU))))',logic,fixed=TRUE))
root<-setdiff(tree$edge[,1],tree$edge[,2]);children<-split(tree$edge[,2],tree$edge[,1])
check('One original root and bifurcating internal nodes',length(root)==1&&all(lengths(children)==2))
desc<-function(node){if(node<=n)return(node);unlist(lapply(children[[as.character(node)]],desc),use.names=FALSE)}
depth<-node.depth.edgelength(tree)
height<-function(node)max(depth[desc(node)]-depth[node])
partition<-function(k){
  nodes<-root
  while(length(nodes)<k){eligible<-which(nodes>n);if(!length(eligible))stop('No branch to split')
    pick<-eligible[which.max(sapply(nodes[eligible],height))]
    nodes<-c(nodes[-pick],children[[as.character(nodes[pick])]])}
  nodes<-nodes[order(sapply(nodes,function(z)min(match(tree$tip.label[desc(z)],meta$vOTU))))]
  membership<-integer(n)
  for(j in seq_along(nodes))membership[match(tree$tip.label[desc(nodes[j])],meta$vOTU)]<-j
  list(membership=membership,nodes=nodes)
}
csv(data.frame(Tip_index=seq_len(n),vOTU=tree$tip.label,H_reference=tree$tip.label%in%H),'FigureS_tree_tip_ids.csv')
csv(data.frame(Edge_index=seq_len(nrow(tree$edge)),Parent=tree$edge[,1],Child=tree$edge[,2],Length=tree$edge.length),
  'FigureS_original_tree_edges.csv')
coverages<-list();mappings<-list()
for(k in K_VALUES){
  pt<-partition(k);saved<-tables$cluster_members[match(meta$vOTU,tables$cluster_members$vOTU),]
  check(paste('Original member partition exactly reproduced at k',k),
    identical(saved$vOTU,meta$vOTU)&&all(pt$membership==num(saved[[paste0('cluster_k',k)]])))
  mapping<-data.frame(vOTU=meta$vOTU,k=k,branch_id=paste0('k',k,'_C',sprintf('%02d',pt$membership)),
    H_reference=meta$vOTU%in%H,Original_tree_node=pt$nodes[pt$membership])
  for(g in GROUPS)mapping[[paste0('detected_',g)]]<-as.integer(mapping$vOTU%in%unions[[g]])
  mappings[[as.character(k)]]<-mapping
  rows<-lapply(seq_len(k),function(j){
    branch<-mapping[mapping$branch_id==paste0('k',k,'_C',sprintf('%02d',j)),]
    ids<-branch$vOTU[branch$H_reference]
    row<-data.frame(branch_id=paste0('k',k,'_C',sprintf('%02d',j)),k=k,
      branch_size=nrow(branch),href_in_branch=length(ids),valid_for_coverage=length(ids)>0)
    for(g in GROUPS){row[[paste0('detected_',g)]]<-length(intersect(ids,unions[[g]]))
      row[[paste0('coverage_',g)]]<-if(length(ids))100*length(intersect(ids,unions[[g]]))/length(ids)else NA_real_}
    row
  })
  tab<-bind_rows(rows);coverages[[as.character(k)]]<-tab
  check(paste('Complete disjoint branch accounting at k',k),sum(tab$branch_size)==302&&sum(tab$href_in_branch)==131)
  old<-tables$enrichment[tables$enrichment$k==as.character(k),]
  old<-old[match(tab$branch_id,old$cluster),]
  check(paste('Branch sizes and H counts match original enrichment at k',k),
    all(tab$branch_size==num(old$n_total_vOTU))&&all(tab$href_in_branch==num(old$n_H_reference)))
  for(g in GROUPS){
    check(paste('Fixed H denominators and group union coverage',k,g),
      sum(tab[[paste0('detected_',g)]])==length(unions_H[[g]])&&
      all(is.na(tab[[paste0('coverage_',g)]])|(tab[[paste0('coverage_',g)]]>=0&tab[[paste0('coverage_',g)]]<=100)))
  }
  csv(tab,paste0('FigureS_branch_coverage_k',k,'.csv'))
  csv(mapping,paste0('FigureS_branch_member_mapping_k',k,'.csv'))
}
all_cov<-bind_rows(coverages);csv(all_cov,'FigureS_branch_detection_matrix_raw.csv')
plotA<-coverages[['10']]%>%filter(valid_for_coverage)%>%arrange(desc(href_in_branch),branch_id)
check('Panel A only displays H-containing k10 branches',all(plotA$k==10&plotA$href_in_branch>=1))
for(g in GROUPS){
  check(paste('Weighted branch coverage equals whole-reference union',g),
    abs(sum(plotA[[paste0('coverage_',g)]]*plotA$href_in_branch)/131-100*length(unions_H[[g]])/131)<1e-12)
}
csv(plotA,'FigureS_PanelA_display_rows.csv')

# New per-mouse null distributions: ONLY the 131 reference members; independent draws.
pat<-cophenetic.phylo(tree)[H,H,drop=FALSE]
check('Valid original H-reference patristic distances',identical(rownames(pat),H)&&identical(colnames(pat),H)&&
  max(abs(pat-t(pat)))<1e-12&&all(is.finite(pat))&&all(pat>=0)&&all(diag(pat)==0))
csv(data.frame(vOTU=H,pat,check.names=FALSE),'FigureS_Hreference_patristic_distances.csv')
diag(pat)<-Inf
nn<-function(index)mean(matrixStats::rowMins(pat[index,index,drop=FALSE]))
RNGkind('Mersenne-Twister','Inversion','Rejection');set.seed(SEED)
mouse_rows<-list();null_rows<-list();rng_states<-list();nearest_rows<-list()
for(i in seq_along(MICE)){
  s<-MICE[i];idx<-which(DET[,s]);ni<-length(idx);rng_states[[s]]<-.Random.seed
  if(ni<2){mouse_rows[[i]]<-data.frame(sample_id=s,group=smeta$group[i],detected_href_n=ni,mntd_obs=NA_real_,
    mntd_null_mean=NA_real_,mntd_null_sd=NA_real_,ses=NA_real_,empirical_p=NA_real_,
    null_clustering_events=NA_integer_,null_draws=0L,valid_for_analysis=FALSE,status='Fewer than two detected reference members');next}
  obs<-nn(idx)
  draws<-replicate(B,sample.int(length(H),ni,replace=FALSE))
  check(paste('Random draw index bounds and column count',s),ncol(draws)==B&&nrow(draws)==ni&&all(draws>=1&draws<=131))
  check(paste('Every random subset contains distinct reference members',s),
    all(vapply(seq_len(B),function(j)!anyDuplicated(draws[,j]),logical(1))))
  null<-vapply(seq_len(B),function(j)nn(draws[,j]),numeric(1))
  mn<-mean(null);ss<-sd(null);events<-sum(null<=obs)
  check(paste('Finite positive null variability',s),all(is.finite(null))&&is.finite(ss)&&ss>0)
  ses<-(obs-mn)/ss;p<-(1+events)/(B+1)
  mouse_rows[[i]]<-data.frame(sample_id=s,group=smeta$group[i],detected_href_n=ni,mntd_obs=obs,mntd_null_mean=mn,
    mntd_null_sd=ss,ses=ses,empirical_p=p,null_clustering_events=events,null_draws=B,valid_for_analysis=TRUE,status='Computed')
  null_rows[[i]]<-data.frame(sample_id=s,draw_id=seq_len(B),mntd_null=null)
  near<-pat[idx,idx,drop=FALSE];nearest_rows[[i]]<-data.frame(sample_id=s,vOTU=H[idx],
    nearest_neighbor_id=H[idx][max.col(-near,ties.method='first')],nearest_distance=matrixStats::rowMins(near))
  con<-gzfile(file.path(OUT,'qa/null_draws',paste0(s,'.csv.gz')),'wt')
  write.csv(data.frame(draw_id=seq_len(B),t(draws),check.names=FALSE),con,row.names=FALSE);close(con)
  message(s,': detected=',ni,', SES=',format(ses,digits=6),', empirical P=',format(p,digits=6))
}
mouse<-bind_rows(mouse_rows);null_data<-bind_rows(null_rows)
mouse$point_dx<-rep(c(-.16,0,.16),length(GROUPS));mouse$x<-match(mouse$group,GROUPS)
mouse$point_x<-mouse$x+mouse$point_dx
csv(mouse,'FigureS_mouse_level_MNTD_SES.csv');csv(null_data,'FigureS_null_MNTD_values.csv')
csv(bind_rows(nearest_rows),'FigureS_observed_member_nearest_neighbors.csv')
saveRDS(rng_states,file.path(OUT,'qa/FigureS_RNG_state_per_mouse.rds'))
csv(data.frame(Seed=SEED,Draws_per_valid_mouse=B,Pool='131 H-reference members only',
  Pool_order='FigureS_Hreference_draw_index.csv',Mouse_order=paste(MICE,collapse=' | '),
  RNG=paste(RNGkind(),collapse=' | '),Replacement=FALSE,P_tail='null <= observed; (1+events)/10001',
  Multiplicity='No new group significance tests; per-mouse empirical P unadjusted and exploratory'),
  'FigureS_randomization_parameters.csv')
check('All 15 original mice retained',identical(mouse$sample_id,MICE)&&nrow(mouse)==15&&all(table(factor(mouse$group,levels=GROUPS))==3))
check('Exactly 10000 individual draws per valid mouse',all(mouse$null_draws[mouse$valid_for_analysis]==B)&&nrow(null_data)==B*sum(mouse$valid_for_analysis))
check('SES and lower-tail P formulas',all(abs(mouse$ses[mouse$valid_for_analysis]-(mouse$mntd_obs-mouse$mntd_null_mean)[mouse$valid_for_analysis]/mouse$mntd_null_sd[mouse$valid_for_analysis])<1e-12)&&
  all(abs(mouse$empirical_p[mouse$valid_for_analysis]-(1+mouse$null_clustering_events[mouse$valid_for_analysis])/10001)<1e-12))
summary<-mouse%>%group_by(group)%>%summarise(n_mice=n(),n_valid=sum(valid_for_analysis),
  mean_detected_href_n=mean(detected_href_n),mean_ses=if(any(valid_for_analysis))mean(ses[valid_for_analysis])else NA_real_,
  sd_ses=if(sum(valid_for_analysis)>1)sd(ses[valid_for_analysis])else NA_real_,
  median_ses=if(any(valid_for_analysis))median(ses[valid_for_analysis])else NA_real_,
  min_ses=if(any(valid_for_analysis))min(ses[valid_for_analysis])else NA_real_,
  max_ses=if(any(valid_for_analysis))max(ses[valid_for_analysis])else NA_real_,.groups='drop')
summary<-summary[match(GROUPS,summary$group),];csv(summary,'FigureS_group_level_MNTD_SES_summary.csv')
coverage_summary<-data.frame(group=GROUPS,Valid_k10_branches=nrow(plotA),
  Any_detection_branches=vapply(GROUPS,function(g)sum(plotA[[paste0('detected_',g)]]>0),integer(1)),
  Fully_covered_branches=vapply(GROUPS,function(g)sum(plotA[[paste0('detected_',g)]]==plotA$href_in_branch),integer(1)),
  Union_reference_n=lengths(unions_H),Overall_reference_coverage_percent=100*lengths(unions_H)/131,
  Minimum_branch_coverage_percent=vapply(GROUPS,function(g)min(plotA[[paste0('coverage_',g)]]),numeric(1)),
  Maximum_branch_coverage_percent=vapply(GROUPS,function(g)max(plotA[[paste0('coverage_',g)]]),numeric(1)))
csv(coverage_summary,'FigureS_group_branch_coverage_summary.csv')

# Scientific figures: vector tiles/colour bar, all real mice, no stars or group tests.
theme_base<-theme_classic(base_size=16,base_family=FONT)+theme(text=element_text(colour=TEXT),
  axis.text=element_text(colour=AXIS),axis.line=element_line(colour=AXIS,linewidth=.45),
  axis.ticks=element_line(colour=AXIS,linewidth=.4),plot.title=element_text(face='bold',size=18,margin=margin(b=9)),
  plot.subtitle=element_text(size=13,colour=AXIS,margin=margin(b=16)),plot.margin=margin(16,16,16,16),
  legend.title=element_text(size=13),legend.text=element_text(size=12))
long<-plotA%>%pivot_longer(cols=starts_with('coverage_'),names_to='group',values_to='coverage')%>%
  mutate(group=sub('^coverage_','',group),group=factor(group,levels=GROUPS),
    branch=factor(branch_id,levels=rev(plotA$branch_id)))
row_labels<-setNames(sprintf('%s  |  N=%d  |  H=%d',plotA$branch_id,plotA$branch_size,plotA$href_in_branch),plotA$branch_id)
pA<-ggplot(long,aes(group,branch,fill=coverage))+geom_tile(colour='white',linewidth=1.0)+
  geom_text(aes(label=sprintf('%.0f',coverage)),family=FONT,size=4.5,colour=TEXT)+
  scale_fill_gradientn(colours=c('#F3F6F8','#A9C5D3','#2C7C78'),limits=c(0,100),breaks=c(0,25,50,75,100),
    name='Detected H-reference members (%)',guide=guide_colourbar(direction='horizontal',display='rectangles',
      barwidth=grid::unit(3.9,'in'),barheight=grid::unit(.15,'in'),title.position='top'))+
  scale_y_discrete(labels=row_labels,expand=expansion(add=.25))+scale_x_discrete(expand=expansion(add=.05))+
  labs(title='A   Branch-level donor-reference detection coverage',
    subtitle='k = 10; group union (at least one of three mice)\nN: all branch members; H: donor-reference denominator',x=NULL,y=NULL)+
  theme_base+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.y=element_text(size=13),
    axis.text.x=element_text(face='bold',size=15),legend.position='bottom')
v<-mouse[mouse$valid_for_analysis,]
y_range<-range(c(v$ses,summary$mean_ses-summary$sd_ses,summary$mean_ses+summary$sd_ses,0),na.rm=TRUE)
y_pad<-max(.12,diff(y_range)*.12)
pB<-ggplot()+geom_hline(yintercept=0,linetype='dashed',colour='#9CA7AE',linewidth=.55)+
  geom_errorbar(data=summary,aes(x=match(group,GROUPS),ymin=mean_ses-sd_ses,ymax=mean_ses+sd_ses),
    width=.12,linewidth=.65,colour='#111111')+
  geom_point(data=v,aes(point_x,ses,colour=group),size=3.5)+
  geom_segment(data=summary,aes(x=match(group,GROUPS)-.14,xend=match(group,GROUPS)+.14,y=mean_ses,yend=mean_ses),
    linewidth=.8,colour='#111111')+scale_colour_manual(values=COLS,guide='none')+
  scale_x_continuous(breaks=seq_along(GROUPS),labels=GROUPS,limits=c(.55,5.45),expand=expansion(mult=0))+
  scale_y_continuous(labels=function(z)sprintf('%.1f',z),expand=expansion(mult=0))+
  coord_cartesian(ylim=y_range+c(-y_pad,y_pad))+
  labs(title='B   Nearest-neighbor distance (SES)',
    subtitle='Individual mice; group mean ± sample SD\n10,000 reference-subset draws per mouse; n = 3/group',
    x=NULL,y='SES of H-reference MNTD')+theme_base+theme(axis.text.x=element_text(face='bold',size=15))
# Native grid layout avoids legacy patchwork annotation-theme incompatibility.
# Align the ggplot panel rows while retaining each panel's own external width.
metric_probe<-file.path(OUT,'qa/Layout_metric_probe.pdf')
grDevices::cairo_pdf(metric_probe,width=15,height=10,family=FONT)
ga<-ggplotGrob(pA);gb<-ggplotGrob(pB)
if(length(ga$heights)==length(gb$heights)){
  shared_heights<-grid::unit.pmax(ga$heights,gb$heights)
  ga$heights<-shared_heights;gb$heights<-shared_heights
}
invisible(dev.off());unlink(metric_probe)
combo<-gtable::gtable(widths=grid::unit(c(.20,8.58,.24,5.78,.20),'in'),
  heights=grid::unit(c(.20,.90,.10,8.20,.40,.20),'in'))
combo<-gtable::gtable_add_grob(combo,ga,t=4,l=2,clip='off')
combo<-gtable::gtable_add_grob(combo,gb,t=4,l=4,clip='off')
combo<-gtable::gtable_add_grob(combo,grid::textGrob(
  'Branch-level coverage and tree-based clustering\nof donor-reference members across recipient groups',
  x=0,y=.5,just=c('left','centre'),gp=grid::gpar(fontfamily=FONT,fontsize=20,fontface='bold',col=TEXT)),
  t=2,l=2,r=4,clip='off')
combo<-gtable::gtable_add_grob(combo,grid::textGrob(
  'Exploratory reference-set analysis. SES < 0: more clustered; SES > 0: greater nearest-neighbor distance than expected.',
  x=0,y=.5,just=c('left','centre'),gp=grid::gpar(fontfamily=FONT,fontsize=10.5,col=AXIS)),
  t=5,l=2,r=4,clip='off')
EXPORTS<-list()
save_plot<-function(p,stem,w,h){
  ggsave(file.path(OUT,paste0(stem,'.pdf')),p,width=w,height=h,device=grDevices::cairo_pdf,bg='white',limitsize=FALSE)
  ggsave(file.path(OUT,paste0(stem,'.png')),p,width=w,height=h,dpi=600,device=ragg::agg_png,bg='white',limitsize=FALSE)
  EXPORTS[[length(EXPORTS)+1L]]<<-data.frame(File_stem=stem,Width_in=w,Height_in=h,PNG_dpi=600,Font=FONT)
}
save_plot(combo,'Supplementary_Figure_branchCoverage_SES',15,10)
save_plot(pA,'Supplementary_Figure_A_branchCoverage',8.8,8.8)
save_plot(pB,'Supplementary_Figure_B_MNTD_SES',7.2,8.8)
csv(bind_rows(EXPORTS),'FigureS_export_dimensions.csv')
for(nm in c('A','B')){built<-ggplot_build(if(nm=='A')pA else pB)
  for(j in seq_along(built$data))csv(built$data[[j]],sprintf('qa/Built_%s_layer_%02d.csv',nm,j))}
check('All valid genuine mouse points plotted in panel B',nrow(ggplot_build(pB)$data[[3]])==sum(mouse$valid_for_analysis))
check('Panel A tile count equals valid branches times five',nrow(ggplot_build(pA)$data[[1]])==nrow(plotA)*5)
check('Original tree object unaltered',identical(tree,tree_original))
after<-data.frame(Path=before$Path,Bytes=file.info(before$Path)$size,Modified_time=as.character(file.info(before$Path)$mtime),
  MD5=unname(tools::md5sum(before$Path)))
check('All recorded originals and Figure 6 history unchanged',identical(before,after))
csv(after,'qa/Original_file_MD5_after.csv')
capture.output(sessionInfo(),file=file.path(OUT,'FigureS_sessionInfo.txt'))
packages<-c('ape','ggplot2','patchwork','ragg','readr','dplyr','tidyr','matrixStats')
csv(data.frame(Package=c('R',packages),Version=c(as.character(getRversion()),vapply(packages,function(p)as.character(packageVersion(p)),character(1)))),
  'FigureS_package_versions.csv')

caption<-c('# 补充图｜五组受体中供体参考成员的分支检出覆盖率及树上聚集特征','',
  '## 中文图注','',
  'A，原302个Caudoviricetes vOTU的ViPTreeGen BIONJ蛋白组相似性树，沿用Figure 6的原根与逐次最大剩余枝长跨度分割逻辑，划分为k=10个互斥分支。仅展示至少含一个H-reference成员的分支。N为分支全部vOTU数，H为分支中的供体参考成员数。对每个处理组，用3只小鼠至少一只检出的vOTU并集计算覆盖率：100×检出的分支内H-reference成员数/分支内H-reference成员总数。格内整数为覆盖率百分比，CSV保留未舍入结果。k=5、15、20敏感性结果另存CSV。该指标描述组水平成员检出覆盖，不使用group core，不进行组间显著性检验。',
  'B，对15只小鼠各自检出的H-reference集合计算平均最近邻树上路径距离（MNTD）。每只小鼠分别从固定131个H-reference成员中无放回抽取与真实检出数相同的成员，重复10,000次；随机种子20261014，样本顺序F1_1–F1_3、F2_1–F2_3、FG_1–FG_3、L1_1–L1_3、L2_1–L2_3。SES=(观察MNTD−随机MNTD均值)/随机MNTD样本SD。SES<0表示较相同成员数的随机参考更聚集；SES>0表示平均最近邻距离较大。彩色点表示真实小鼠，黑色横线及误差线表示组均值±样本SD，虚线表示SES=0。经验聚集P=(1+随机MNTD≤观察MNTD的次数)/10001，保留于逐鼠表，未经多重校正，不标注显著性。',
  'H_1和H_2为同一供体技术参考，构成131成员并集，不作为独立供体。树上距离为蛋白组相似性树的路径距离，不是进化时间；SES不解释为进化聚集。分支覆盖率与SES不证明活性病毒保存、感染、供体传播或长期定植。笼位、批次及配对信息未核实，图为描述性/探索性补充分析。',
  '', '# Supplementary Figure. Branch-level coverage and tree-based clustering of donor-reference members across recipient groups','',
  '**A, Branch-level donor-reference detection coverage.** The original 302-tip ViPTreeGen BIONJ proteomic-similarity tree was partitioned into k=10 mutually exclusive branches using the topology-preserving, greatest-remaining-height split used for Figure 6. Only branches containing at least one H-reference member are displayed. N denotes all vOTUs in a branch and H denotes its donor-reference members. Coverage is 100 times the number of branch-specific H-reference members detected in at least one of the three mice per group divided by the total H-reference membership of that branch. Tile labels are rounded percentages; CSV tables retain full precision. Partitions at k=5, 15 and 20 are provided as sensitivity tables. These group-union summaries are descriptive; no branch-coverage significance tests were performed.',
  '**B, Standardized nearest-neighbor distance of detected H-reference members.** For each of 15 mice, observed mean nearest-taxon distance (MNTD) was calculated as the mean minimum pairwise path distance among detected donor-reference vOTUs. Each mouse had its own 10,000 random subsets sampled without replacement from the 131-member H-reference pool, matched to its observed detection count. Seed 20261014 was used with the documented mouse and reference-ID order. SES equals observed MNTD minus the null mean, divided by the null sample SD. Negative SES indicates shorter nearest-neighbor distances than expected; positive SES indicates greater distances. Coloured points represent individual mice, and black bars and error bars indicate group mean ± sample SD (n=3). The dashed line denotes SES=0. The exploratory lower-tail empirical P=(1+number of null MNTDs≤observed MNTD)/10001 is reported without multiple-testing correction in the mouse-level table; no significance stars are shown.',
  'H_1 and H_2 are technical reference measurements of one donor. Proteomic tree distances do not represent evolutionary time, and SES is not evidence of evolutionary clustering. These findings describe sequence detection and reference-set spatial patterns, not preservation of active viruses, infection, donor transmission or long-term engraftment. Cage, batch and pairing information remains unverified. The reference pool differs from the original Figure 6 test, which sampled 131 members from all 302 tips; those main results were not rerun or modified.')
writeLines(caption,file.path(OUT,'FigureS_caption_CN_EN.md'),useBytes=TRUE)
range_ses<-range(mouse$ses,na.rm=TRUE)
res<-c('# 五组供体参考分支覆盖与逐鼠SES：探索性补充结果','',
  sprintf('沿用Figure 6原302末端蛋白组相似性树及分支划分逻辑，k=10层级共有%d个分支，其中%d个含H-reference成员并进入热图。其他分支没有供体参考分母，其覆盖率记录为NA且不绘制。',10,nrow(plotA)),
  '', '## 分支覆盖模式',
  vapply(seq_len(nrow(coverage_summary)),function(i){r<-coverage_summary[i,];sprintf('%s：在%d/%d个有效分支检出至少一个供体参考成员；%d个分支覆盖率100%%；分支覆盖率范围%.2f%%–%.2f%%；合计检出%d/131个参考成员（%.2f%%）。',
    r$group,r$Any_detection_branches,r$Valid_k10_branches,r$Fully_covered_branches,
    r$Minimum_branch_coverage_percent,r$Maximum_branch_coverage_percent,r$Union_reference_n,r$Overall_reference_coverage_percent)},character(1)),
  '', '分支检出覆盖率与全体131成员覆盖率不同：前者使用各分支内H-reference数为分母；以分支H-reference数加权后可回到全体131成员group-union覆盖率。未比较不同分支覆盖率的统计显著性，未将核心集合替代group union。',
  '', '## 逐鼠标准化最近邻距离',
  sprintf('15只小鼠实际检出H-reference成员数为%d–%d个；n<2的样本为%d个。每只有效小鼠均具有独立的10,000次固定规模H-reference随机参考抽样。SES范围为%.6f至%.6f。',
    min(mouse$detected_href_n),max(mouse$detected_href_n),sum(mouse$detected_href_n<2),range_ses[1],range_ses[2]),
  vapply(seq_len(nrow(summary)),function(i){r<-summary[i,];sprintf('%s：SES均值±SD为%.6f±%.6f，中位数%.6f，范围%.6f至%.6f；n=%d。',
    r$group,r$mean_ses,r$sd_ses,r$median_ses,r$min_ses,r$max_ses,r$n_valid)},character(1)),
  '', '逐鼠经验P采用null≤observed的下尾事件和加一校正，未进行组间推断检验或新增显著性标记。负SES仅描述该检出集合的最近邻距离较同等成员数的随机H-reference子集短；正SES仅描述距离较长。不据此解释进化选择、活性病毒保存、传播或长期定植。',
  '', '## 与Figure 6主分析的关系',
  '原Figure 6检验固定131个H-reference是否在全部302个末端构成的空间中聚集；本补充检验每只鼠检出的H-reference子集是否相对其供体参考集合偏聚集。两者研究集合及随机抽样池不同，不能直接合并P值或用本结果改写原主分析。原树、原分支富集P/q及原最近邻主结果全部保留。')
writeLines(res,file.path(OUT,'FigureS_results_summary_CN.md'),useBytes=TRUE)
qc<-c('# 补充图运行与QC报告（渲染/独立核验另行追加）','',
  sprintf('实际Windows R %s；树302个唯一末端，H-reference131个；15只真实小鼠，五组各n=3。',getRversion()),
  sprintf('Panel A k=10，展示%d个H-containing分支；分母固定为各分支H-reference数，group union为至少1/3检出。',nrow(plotA)),
  'k=5/10/15/20每个成员分支归属逐项匹配Figure 6原有tree_cluster_membership.csv，未构建新树、未改拓扑/枝长、未超度量转换。',
  sprintf('Panel B抽样池131；15个鼠各自抽样%d次；种子%d；n<2样本%d；null SD为0样本%d。',B,SEED,sum(mouse$detected_href_n<2),sum(mouse$mntd_null_sd==0,na.rm=TRUE)),
  '每次随机成员索引及131-member顺序均保存，可独立核验。SES使用null样本SD；经验P方向null≤observed，加一校正。',
  '每组SES仅报告均值、样本SD、中位数与范围；不新增KW/Dunn、分支富集或组间显著性检验。逐鼠经验P是未校正的探索性随机参考指标。',
  sprintf('记录保护的%d个原文件，MD5、大小及修改时间均未改变；仅声明清单内范围。',nrow(before)),
  '任务明确给出的补充配色为F1 #2C827C、F2 #C18D50、FG #7B70A8、L1 #BC718B、L2 #78956D；与旧正式色值存在细微差异，按本次显式配色执行，并保留旧色表仅作审计。',
  'PNG按600dpi输出，PDF由cairo_pdf绘制，热图和色条为矢量矩形。实际字体嵌入、PDF对象和PNG元数据须由输出文件独立检查。',
  '笼位、批次及配对未知；没有伪造或假定已核验的独立性。树上聚集指标不表示进化意义、病毒活性或供体传播。',
  '输入路径、大小、MD5和字段见FigureS_source_manifest.csv；未选版本见FigureS_candidate_input_versions.csv；全部R检查见qa/R_validation_checks.csv。')
writeLines(qc,file.path(OUT,'FigureS_validation_report.md'),useBytes=TRUE)
writeLines(c('# Reproduction','',
  'Run FigureS_branchCoverage_SES_analysis.R in Windows R 4.4.1; optional arguments are project root and a new output directory.',
  'On subsequent execution, existing statistics are protected by writing into a new run_timestamp subdirectory.',
  'The script audits original inputs, reproduces the recorded partitions, computes coverage and 15 separate null distributions, plots vector PDF/600dpi PNG, and writes captions/results/QC.',
  'Inspect qa/null_draws for the exact 10,000 subsets per mouse; indices refer to FigureS_Hreference_draw_index.csv. These are randomized reference sets, not fabricated experimental observations.',
  'The original Figure 6 statistics are read only for provenance and consistency. New per-mouse lower-tail empirical P values are unadjusted and exploratory.',
  'Independent numeric/output validation and manual rendering are recorded separately; a fresh reproduction needs new visual inspection.'),file.path(OUT,'README.md'))
final_files<-list.files(OUT,recursive=TRUE,full.names=TRUE)
final_files<-final_files[!grepl('FigureS_output_manifest_MD5[.]csv$|_log[.]txt$',final_files)]
csv(data.frame(Absolute_path=gsub('\\\\','/',final_files),Bytes=file.info(final_files)$size,
  MD5=unname(tools::md5sum(final_files))),'FigureS_output_manifest_MD5.csv')
message('COMPLETED: ',OUT)
message('Valid k10 branches: ',nrow(plotA),'; SES range: ',paste(format(range_ses,digits=8),collapse=' to '))
