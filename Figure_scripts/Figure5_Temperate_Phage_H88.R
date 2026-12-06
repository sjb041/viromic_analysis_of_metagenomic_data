#!/usr/bin/env Rscript
# Pure layout update to Figure4_analysis_and_plot.R, Windows R 4.4.1.
# Biological results are read from the original verified outputs; no recomputation.
# D is reused from the original vector PDF and original PNG, not redrawn.
# Rscript Figure4_ABCD_equal_layout.R [original_folder] [new_output_folder]
options(stringsAsFactors=FALSE,digits=17)
invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
stopifnot(as.character(getRversion())=='4.4.1')
args<-commandArgs(trailingOnly=TRUE)
BASE<-if(length(args))args[1]else'G:/2026_ME/codex_result2/Figure4_H88_4panel_final'
base_out<-if(length(args)>1)args[2]else file.path(BASE,'Figure4_ABC_equal_layout')
revise<-length(args)>2 && args[3]=='--revise-current-layout'
OUT<-if(file.exists(file.path(base_out,'Figure4_ABCD_equal_layout.pdf'))&&!revise)
  file.path(base_out,paste0('run_',format(Sys.time(),'%Y%m%d_%H%M%S')))else base_out
dir.create(OUT,recursive=TRUE,showWarnings=FALSE);dir.create(file.path(OUT,'qa'),showWarnings=FALSE)
suppressPackageStartupMessages({library(readr);library(dplyr);library(ggplot2);library(grid)})
stopifnot(requireNamespace('ragg',quietly=TRUE),requireNamespace('jsonlite',quietly=TRUE))
PYTHON<-'C:/Users/xue22/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe'
stopifnot(file.exists(PYTHON))
FONT<-'Arial';GROUPS<-c('F1','F2','FG','L1','L2')
MICE<-unlist(lapply(GROUPS,function(g)paste0(g,'_',1:3)),use.names=FALSE)
SOURCE_NAMES<-c('Figure4_analysis_and_plot.R','Figure4_ABCD_final.pdf','Figure4_ABCD_final.png',
  'Figure4_Mouse_level.csv','Figure4_Group_summary.csv','Figure4_H88_union_core.csv',
  'Figure4_A_catalogue_plot_data.csv','Figure4_C_dumbbell_plot_data.csv','Figure4_set_cardinality_QC.csv',
  'Figure4_H88_abundance_matrix.csv','Figure4_H88_heatmap_row_order.csv','Figure4_H88_detection_frequency.csv',
  'Figure4_palette_from_Figure3.csv')
SOURCE<-file.path(BASE,SOURCE_NAMES);stopifnot(all(file.exists(SOURCE)))
HASH<-tools::md5sum(SOURCE)
CHECKS<-list()
csv<-function(z,name)write_csv(z,file.path(OUT,name),na='NA')
check<-function(name,ok,detail='') {
  CHECKS[[length(CHECKS)+1L]]<<-data.frame(check=name,status=if(ok)'PASS'else'FAIL',detail=detail)
  if(!ok){csv(bind_rows(CHECKS),'qa/R_layout_checks.csv');stop(name,': ',detail)}
}
rd<-function(name)read_csv(file.path(BASE,name),col_types=cols(.default=col_character()),
  name_repair='minimal',na='NA',progress=FALSE,show_col_types=FALSE)
num<-function(z)if(is.numeric(z))z else as.numeric(z)
original_script<-readLines(file.path(BASE,'Figure4_analysis_and_plot.R'),encoding='UTF-8',warn=FALSE)
original_text<-paste(original_script,collapse='\n')
# Verify the actual original D viewport geometry before using it as a crop boundary.
check('Original main viewport verified',grepl('x=0.5,y=0.477,width=0.98,height=0.92',original_text,fixed=TRUE))
check('Original main row heights verified',grepl('heights=unit(c(4.3,6.3)',original_text,fixed=TRUE))
check('Original output size verified',grepl("export_draw('Figure4_ABCD_final',draw_main,16,11)",original_text,fixed=TRUE))
D_CUT_IN<-11*(.477-.92/2)+(11*.92)*6.3/(4.3+6.3)
ABC_WIDTH<-15.64;ABC_HEIGHT<-4.35;COLUMN_GAP<-.24;TOP_MARGIN<-.18
COL_WIDTH<-(ABC_WIDTH-2*COLUMN_GAP)/3
ABC_BOTTOM<-11-TOP_MARGIN-ABC_HEIGHT
check('Uniform vertical space between ABC and preserved D',ABC_BOTTOM-D_CUT_IN>.20)
mouse<-rd('Figure4_Mouse_level.csv');sm<-rd('Figure4_Group_summary.csv')
uc<-rd('Figure4_H88_union_core.csv');catalog<-rd('Figure4_A_catalogue_plot_data.csv')
dl<-rd('Figure4_C_dumbbell_plot_data.csv');pal<-rd('Figure4_palette_from_Figure3.csv')
sets<-rd('Figure4_set_cardinality_QC.csv')
check('Original locked catalogue sizes reused',identical(num(sets$Observed),c(308,302,204,98,131,88)))
for(k in c('H88_detected_n','horizontal_offset','group_position'))mouse[[k]]<-num(mouse[[k]])
for(k in c('n','Mean','Sample_SD','group_position'))sm[[k]]<-num(sm[[k]])
for(k in c('H88_union_n','H88_core_n'))uc[[k]]<-num(uc[[k]])
for(k in c('vOTU_n','Percent','ymax','ymin','ymid'))catalog[[k]]<-num(catalog[[k]])
for(k in c('y','n'))dl[[k]]<-num(dl[[k]])
COLORS<-setNames(pal$HEX,pal$group)
check('All 15 real recipient samples',identical(mouse$sample_id,MICE))
check('Five groups have three observations',identical(sm$group,GROUPS)&&all(sm$n==3))
check('Original mean and SD are read, not recalculated',all(is.finite(sm$Mean))&&all(is.finite(sm$Sample_SD)))
check('All 15 values and SD endpoints fit 0-60',all(mouse$H88_detected_n<=60)&all(sm$Mean+sm$Sample_SD<=60))
check('All original union/core counts fit 0-60',all(dl$n>=0&dl$n<=60))

STYLE<-theme_classic(base_size=14,base_family=FONT)+theme(
  axis.text=element_text(size=14,color='#222222'),axis.title=element_text(size=14,color='#202020'),
  axis.line=element_line(linewidth=.45),axis.ticks=element_line(linewidth=.4),
  strip.text=element_text(size=14,face='bold'),strip.background=element_rect(fill='#F4F4F4',color=NA),
  legend.position='none',plot.margin=margin(4,8,4,8),panel.spacing=unit(2.5,'mm'))
mouse$preservation_method<-factor(mouse$preservation_method,levels=c('Frozen','Lyophilized'))
sm$preservation_method<-factor(sm$preservation_method,levels=c('Frozen','Lyophilized'))
boundaries<-data.frame(preservation_method=factor(rep(c('Frozen','Lyophilized'),each=2),levels=c('Frozen','Lyophilized')),
  group_position=c(.5,3.5,3.5,5.5),y=0)
pB<-ggplot()+geom_blank(data=boundaries,aes(x=group_position,y=y))+
  geom_errorbar(data=sm,aes(x=group_position,ymin=Mean-Sample_SD,ymax=Mean+Sample_SD),width=.16,color='#4B4B4B',linewidth=.6)+
  geom_segment(data=sm,aes(x=group_position-.25,xend=group_position+.25,y=Mean,yend=Mean),color='black',linewidth=.8)+
  geom_point(data=mouse,aes(x=group_position+horizontal_offset,y=H88_detected_n,color=group),size=3)+
  facet_grid(~preservation_method,scales='free_x',space='free_x')+
  scale_x_continuous(breaks=1:5,labels=GROUPS,expand=expansion(mult=0,add=0))+
  scale_y_continuous(limits=c(0,60),breaks=seq(0,60,10),expand=expansion(mult=0))+
  scale_color_manual(values=COLORS,guide='none')+labs(x='Preservation group',y='Detected H88 vOTUs')+STYLE
uc$y<-dl$y[match(uc$group,dl$group)];uc$placeholder<-' ';dl$placeholder<-' '
labels<-dl;labels$label_x<-labels$n+ifelse(labels$Set=='Group core (3/3 mice)',-2,2)
labels$hjust<-ifelse(labels$Set=='Group core (3/3 mice)',1,0)
pC<-ggplot()+geom_hline(yintercept=2.35,color='#D0D0D0',linetype='dashed',linewidth=.45)+
  geom_segment(data=uc,aes(x=H88_core_n,xend=H88_union_n,y=y,yend=y),color='#CBCBCB',linewidth=1)+
  geom_point(data=dl,aes(x=n,y=y,color=Set),size=3.3)+
  geom_text(data=labels,aes(x=label_x,y=y,label=n,hjust=hjust),family=FONT,size=4.8,color='#202020')+
  annotate('text',x=3,y=5.6,label='Frozen',hjust=0,family=FONT,size=4.8,color='#555555')+
  annotate('text',x=3,y=2.05,label='Lyophilized',hjust=0,family=FONT,size=4.8,color='#555555')+
  scale_color_manual(values=c('Group core (3/3 mice)'='#C76F94','Group union (>=1/3 mice)'='#5285B3'),guide='none')+
  scale_y_continuous(breaks=uc$y,labels=uc$group,limits=c(.15,5.95),expand=c(0,0))+
  scale_x_continuous(limits=c(0,60),breaks=seq(0,60,10),expand=expansion(mult=0))+
  facet_grid(~placeholder)+labs(x='Number of H88 vOTUs',y=NULL)+STYLE+
  theme(strip.text=element_text(size=14,color='white'),strip.background=element_blank())
grDevices::cairo_pdf(file.path(OUT,'qa/Font_metrics_device.pdf'),width=16,height=11,family=FONT)
gB<-ggplotGrob(pB);gC<-ggplotGrob(pC)
check('B/C matching row layout',length(gB$heights)==length(gC$heights))
heights<-unit.pmax(gB$heights,gC$heights);gB$heights<-heights;gC$heights<-heights
COLLECT_BOUNDS<-list();TEXT_WIDTHS<-list()
draw_header<-function(letter,title) {
  grid.text(letter,x=unit(2,'mm'),y=unit(1,'npc')-unit(1,'mm'),just=c('left','top'),
    gp=gpar(fontfamily=FONT,fontface='bold',fontsize=22))
  grid.text(title,x=unit(11,'mm'),y=unit(1,'npc')-unit(1.5,'mm'),just=c('left','top'),
    gp=gpar(fontfamily=FONT,fontface='bold',fontsize=17,lineheight=1.08))
  w<-convertWidth(grobWidth(textGrob(title,gp=gpar(fontfamily=FONT,fontface='bold',fontsize=17))),'in',valueOnly=TRUE)
  TEXT_WIDTHS[[length(TEXT_WIDTHS)+1L]]<<-data.frame(panel=letter,title_width_in=w,
    title_offset_in=11/25.4,panel_width_in=COL_WIDTH,fits=w+11/25.4<COL_WIDTH)
}
draw_donut<-function() {
  cx<-convertWidth(unit(.5,'npc'),'in',valueOnly=TRUE);cy<-convertHeight(unit(.5,'npc'),'in',valueOnly=TRUE)
  radius<-1;inner<-.62;total<-catalog$ymax[nrow(catalog)]
  fill<-c(Temperate='#659A93',Lytic='#8996B8')
  for(j in seq_len(nrow(catalog))) {
    start<-pi/2-2*pi*catalog$ymin[j]/total;end<-pi/2-2*pi*catalog$ymax[j]/total
    a<-seq(start,end,length.out=361)
    grid.polygon(unit(c(cx+radius*cos(a),cx+inner*cos(rev(a))),'in'),
      unit(c(cy+radius*sin(a),cy+inner*sin(rev(a))),'in'),gp=gpar(fill=fill[catalog$Lifestyle[j]],col='white',lwd=.8))
    middle<-(start+end)/2
    grid.text(catalog$vOTU_n[j],x=unit(cx+.80*cos(middle),'in'),y=unit(cy+.80*sin(middle),'in'),
      gp=gpar(fontfamily=FONT,fontface='bold',fontsize=16,col='white'))
  }
  grid.text(paste0(total,'\nvOTUs'),x=unit(cx,'in'),y=unit(cy,'in'),
    gp=gpar(fontfamily=FONT,fontface='bold',fontsize=25,lineheight=1.04))
}
centered_legend<-function(label,color,y,point=FALSE) {
  gp<-gpar(fontfamily=FONT,fontsize=14,col='#202020')
  w<-convertWidth(grobWidth(textGrob(label,gp=gp)),'in',valueOnly=TRUE)
  width<-w+.25;left<-(COL_WIDTH-width)/2
  if(point)grid.points(x=unit(left+.06,'in'),y=y,pch=16,size=unit(3.3,'mm'),gp=gpar(col=color))
  else grid.rect(x=unit(left+.06,'in'),y=y,width=unit(.12,'in'),height=unit(.12,'in'),gp=gpar(fill=color,col=NA))
  grid.text(label,x=unit(left+.23,'in'),y=y,just='left',gp=gp)
  check(paste('Centered legend within column',label),left>=0 && left+width<COL_WIDTH)
}
draw_ABC_layer<-function() {
  grid.newpage()
  pushViewport(viewport(x=.5,y=(11-TOP_MARGIN-ABC_HEIGHT/2)/11,
    width=unit(ABC_WIDTH,'in'),height=unit(ABC_HEIGHT,'in'),
    layout=grid.layout(3,5,widths=unit(c(COL_WIDTH,COLUMN_GAP,COL_WIDTH,COLUMN_GAP,COL_WIDTH),'in'),
      heights=unit(c(.58,3.10,.67),'in'))))
  titles<-c('Reliable lifestyle\nprediction catalogue','Donor-reference temperate\nvOTU detection','Group-level detection\nof H88 members')
  for(j in 1:3) {
    col<-2*j-1
    pushViewport(viewport(layout.pos.row=1,layout.pos.col=col))
    draw_header(LETTERS[j],titles[j]);popViewport()
    pushViewport(viewport(layout.pos.row=2,layout.pos.col=col))
    COLLECT_BOUNDS[[length(COLLECT_BOUNDS)+1L]]<<-data.frame(device=names(dev.cur()),panel=LETTERS[j],
      width_in=convertWidth(unit(1,'npc'),'in',valueOnly=TRUE),height_in=convertHeight(unit(1,'npc'),'in',valueOnly=TRUE),
      left_in=.18+(j-1)*(COL_WIDTH+COLUMN_GAP),header_top_in=11-TOP_MARGIN,
      body_top_in=11-TOP_MARGIN-.58,body_bottom_in=11-TOP_MARGIN-.58-3.10)
    if(j==1)draw_donut()else grid.draw(if(j==2)gB else gC)
    popViewport()
  }
  pushViewport(viewport(layout.pos.row=3,layout.pos.col=1))
  centered_legend(sprintf('Temperate: 204 (%.1f%%)',catalog$Percent[1]),'#659A93',.79)
  centered_legend(sprintf('Lytic: 98 (%.1f%%)',catalog$Percent[2]),'#8996B8',.43)
  grid.text('Member counts, not relative abundance',x=.5,y=.09,gp=gpar(fontfamily=FONT,fontsize=12,col='#555555'))
  popViewport()
  pushViewport(viewport(layout.pos.row=3,layout.pos.col=3))
  grid.text('n = 3 mice per group',x=.5,y=.65,gp=gpar(fontfamily=FONT,fontsize=14))
  grid.text('Individual points and mean +/- SD',x=.5,y=.25,gp=gpar(fontfamily=FONT,fontsize=12,col='#555555'))
  popViewport()
  pushViewport(viewport(layout.pos.row=3,layout.pos.col=5))
  centered_legend('Group core (3/3 mice)','#C76F94',.70,TRUE)
  centered_legend('Group union (>=1/3 mice)','#5285B3',.30,TRUE)
  popViewport(2)
}
grDevices::cairo_pdf(file.path(OUT,'qa/ABC_layout_layer.pdf'),width=16,height=11,family=FONT,onefile=TRUE)
draw_ABC_layer();invisible(dev.off())
ragg::agg_png(file.path(OUT,'qa/ABC_layout_layer.png'),width=16,height=11,units='in',res=600,background='white')
draw_ABC_layer();invisible(dev.off())
csv(bind_rows(COLLECT_BOUNDS),'qa/Panel_outer_bounds.csv');csv(bind_rows(TEXT_WIDTHS),'qa/Header_text_widths.csv')
for(k in c('B','C')) {
  built<-ggplot_build(get(paste0('p',k)))
  for(j in seq_along(built$data))csv(built$data[[j]],sprintf('qa/Built_%s_layer_%02d.csv',k,j))
  rr<-bind_rows(lapply(seq_along(built$layout$panel_params),function(j){
    p<-built$layout$panel_params[[j]]
    data.frame(panel=j,x_min=p$x.range[1],x_max=p$x.range[2],y_min=p$y.range[1],y_max=p$y.range[2])
  }));csv(rr,paste0('qa/Facet_ranges_',k,'.csv'))
}
invisible(dev.off())
# This embedded helper preserves D's existing vector content and exact PNG pixels.
# No heatmap rendering, clustering, sorting or biological calculation occurs.
PY_CODE<-r"(
import sys,json,copy,hashlib
from pathlib import Path
from pypdf import PdfReader,PdfWriter
from PIL import Image
base=Path(sys.argv[1]);out=Path(sys.argv[2]);cut=float(sys.argv[3])*72
original=PdfReader(base/'Figure4_ABCD_final.pdf')
upper=PdfReader(out/'qa/ABC_layout_layer.pdf')
assert len(original.pages)==len(upper.pages)==1
w=float(original.pages[0].mediabox.width);h=float(original.pages[0].mediabox.height)
assert (w,h)==(1152,792)
bottom=copy.deepcopy(original.pages[0]);bottom.cropbox.lower_left=(0,0);bottom.cropbox.upper_right=(w,cut)
top=copy.deepcopy(upper.pages[0]);top.cropbox.lower_left=(0,cut);top.cropbox.upper_right=(w,h)
writer=PdfWriter();page=writer.add_blank_page(width=w,height=h)
page.merge_page(bottom,expand=False);page.merge_page(top,expand=False)
with (out/'Figure4_ABCD_equal_layout.pdf').open('wb') as f:writer.write(f)
with Image.open(base/'Figure4_ABCD_final.png') as old,Image.open(out/'qa/ABC_layout_layer.png') as new:
    assert old.size==new.size==(9600,6600)
    old=old.convert('RGB');new=new.convert('RGB')
    cut_px=int((h-cut)/72*600)
    region=old.crop((0,cut_px,9600,6600))
    new.paste(region,(0,cut_px))
    assert hashlib.sha256(region.tobytes()).hexdigest()==hashlib.sha256(new.crop((0,cut_px,9600,6600)).tobytes()).hexdigest()
    new.save(out/'Figure4_ABCD_equal_layout.png',dpi=(600,600))
    audit={'PDF_D_crop_top_points':cut,'PNG_D_crop_top_row':cut_px,'D_original_pixel_SHA256':hashlib.sha256(region.tobytes()).hexdigest(),
           'D_final_pixel_SHA256':hashlib.sha256(new.crop((0,cut_px,9600,6600)).tobytes()).hexdigest(),
           'D_redrawn':False,'D_scaled':False,'D_pixel_region_size':list(region.size),'original_canvas':[16,11],
           'source_D':'Original Figure4_ABCD_final.pdf vector content and Figure4_ABCD_final.png pixel region'}
(out/'qa/Preserved_D_composition.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
print(json.dumps(audit))
)"
helper<-file.path(OUT,'qa/compose_preserved_D.py')
writeLines(PY_CODE,helper,useBytes=TRUE)
status<-system2(PYTHON,args=c(shQuote(helper),shQuote(BASE),shQuote(OUT),sprintf('%.17g',D_CUT_IN)),
  stdout=file.path(OUT,'qa/D_composition_log.txt'),stderr=file.path(OUT,'qa/D_composition_errors.txt'))
check('Original D vector/pixel composition succeeded',status==0)
csv(data.frame(source_path=SOURCE,MD5_before=unname(HASH),MD5_after=unname(tools::md5sum(SOURCE))),
  'qa/Source_MD5_after.csv')
check('All original sources unchanged',identical(unname(HASH),unname(tools::md5sum(SOURCE))))
csv(bind_rows(CHECKS),'qa/R_layout_checks.csv')
capture.output(sessionInfo(),file=file.path(OUT,'qa/sessionInfo.txt'))
cat('Equal-width Figure 4 complete:',OUT,'\n')
