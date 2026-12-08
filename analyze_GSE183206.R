options(stringsAsFactors=FALSE, timeout=900, future.globals.maxSize=4*1024^3)
args <- commandArgs(trailingOnly=TRUE)
stage <- if(length(args)) args[1] else Sys.getenv('GSE183206_STAGE',unset='final')
stopifnot(stage %in% c('cluster','markers','final','all'))
root <- '/Users/hjy/Documents/Work/01 Tetrahedron/08 RP Minocycline/27 Minocycline conception/12_GSE183206_single_cell_20261027'
.libPaths(c(file.path(root,'R_library'), .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(ggplot2); library(patchwork); library(data.table); library(ggrepel)})
set.seed(183206)
future::plan('sequential')
stamp <- function(...) message(format(Sys.time(),'%H:%M:%S'), ' ', paste0(...,collapse=''))
outcsv <- function(x,path) fwrite(as.data.frame(x), file.path(root,path), bom=TRUE)
figdir <- file.path(root,'05_figures')
dir.create(file.path(figdir,'panels'),showWarnings=FALSE)
theme_set(theme_classic(base_size=10, base_family='Arial'))
theme_update(plot.title=element_text(face='bold',size=11), legend.title=element_text(size=9), legend.text=element_text(size=8), axis.text=element_text(color='#333333'))
pdf_device <- function(filename,width,height,...) grDevices::quartz(type='pdf',file=filename,width=width,height=height,family='Arial')
saveplot <- function(p,name,w=6,h=4) ggsave(file.path(figdir,name),p,width=w,height=h,device=pdf_device,bg='white',limitsize=FALSE)
markers <- list(
 Rods=c('Rho','Gnat1','Nrl','Nr2e3','Pde6a','Cnga1'),
 Cones=c('Arr3','Gnat2','Opn1sw','Opn1mw','Pde6c','Pde6h'),
 'Muller glia'=c('Rlbp1','Glul','Slc1a3','Dkk3','Aqp4'),
 'Bipolar cells'=c('Vsx2','Vsx1','Grm6','Trpm1','Prkca'),
 'Amacrine cells'=c('Gad1','Gad2','Slc6a9','Tfap2a','Tfap2b'),
 'Horizontal cells'=c('Lhx1','Onecut1','Onecut2','Calb1'),
 Microglia=c('C1qa','C1qb','Aif1','Cx3cr1','Tyrobp'),
 Endothelial=c('Pecam1','Kdr','Cldn5','Vwf'),
 Pericytes=c('Rgs5','Pdgfrb','Acta2','Des'),
 Astrocytes=c('Gfap','S100b','Aldh1l1'),
 'Ganglion cells'=c('Rbpms','Pou4f1','Pou4f2','Sncg'),
 RPE=c('Rpe65','Best1','Lrat','Rdh5'))
palette <- c(Rods='#8A78AE', Cones='#D89A4A', 'Muller glia'='#69AFA5', 'Bipolar cells'='#87B9D2',
 'Amacrine cells'='#D593A7', 'Horizontal cells'='#B8BC75',Microglia='#A97764',Endothelial='#819FBD',
 Pericytes='#C4A789',Astrocytes='#8CA77B','Ganglion cells'='#C5AACD',RPE='#999999',
 'Mixed/low-quality'='#CCCCCC',Uncertain='#BDBDBD')
groupcols <- c(WT='#5D90B3',rd10='#CD756C')
meta_path <- file.path(root,'02_annotation/cell_metadata.csv')
object_path <- file.path(root,'06_objects/GSE183206_clustered.rds')
export_top_markers <- function(obj) {
 ex <- LayerData(obj,layer='data'); global_mean <- Matrix::rowMeans(ex)
 tabs <- lapply(levels(Idents(obj)),function(k){
   ids <- which(Idents(obj)==k); n<-length(ids)
   av<-Matrix::rowMeans(ex[,ids,drop=FALSE]);pct<-Matrix::rowMeans(ex[,ids,drop=FALSE]>0)*100
   other<-(global_mean*ncol(obj)-av*n)/(ncol(obj)-n)
   q<-data.frame(cluster=k,gene=rownames(ex),mean_log=av,percent=pct,mean_log_difference=av-other)
   q<-q[q$percent>=25 & !grepl('^mt-|^Rpl|^Rps|^Hbb|^Hba',q$gene),]
   head(q[order(-q$mean_log_difference),],30)
 })
 outcsv(rbindlist(tabs),'02_annotation/cluster_top30_descriptive_markers.csv')
}
if(stage=='markers') export_top_markers(readRDS(object_path))

if(stage %in% c('cluster','all')) {
 stamp('Reading author-provided Cell Ranger aggregate count matrix')
 h5 <- file.path(root,'00_raw/GSE183206_aggr_filtered_counts_matrix.h5')
 if(!file.exists(h5)) download.file('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183206/suppl/GSE183206_aggr_filtered_counts_matrix.h5',h5,mode='wb')
 counts <- Read10X_h5(h5, use.names=TRUE, unique.features=TRUE)
 stopifnot(inherits(counts,'sparseMatrix'), all(counts@x==round(counts@x)))
 obj <- CreateSeuratObject(counts,project='GSE183206',min.cells=3,min.features=0)
 rm(counts);gc()
 suffix <- sub('.*[_-]([1-4])$','\\1',colnames(obj))
 stopifnot(all(suffix %in% as.character(1:4)))
 samples <- data.frame(gem_suffix=as.character(1:4),sample=c('rd10_m','rd10_f','WT_m','WT_f'),
   accession=c('GSM5553304','GSM5553305','GSM5553306','GSM5553307'),genotype=c('rd10','rd10','WT','WT'),sex=c('M','F','M','F'))
 md <- samples[match(suffix,samples$gem_suffix),]; rownames(md)<-colnames(obj)
 obj <- AddMetaData(obj,md)
 obj$percent.mt <- PercentageFeatureSet(obj,pattern='^mt-')
 obj$QC_pass <- obj$nFeature_RNA>=200 & obj$nFeature_RNA<=6000 & obj$nCount_RNA>=1000 & obj$nCount_RNA<=20000 & obj$percent.mt<20
 outcsv(samples,'00_raw/sample_manifest.csv')
 outcsv(data.frame(barcode=colnames(obj),obj[[]]),'01_QC/all_cells_QC.csv')
 outcsv(as.data.frame.matrix(table(obj$sample,obj$QC_pass)) |> transform(sample=rownames(as.data.frame.matrix(table(obj$sample,obj$QC_pass)))),'01_QC/QC_counts_by_sample.csv')
 stamp('Input ',ncol(obj),' cells; QC retained ',sum(obj$QC_pass))
 obj <- subset(obj,cells=colnames(obj)[obj$QC_pass])
 saveRDS(obj,file.path(root,'06_objects/GSE183206_QC_before_doublets.rds'),compress=FALSE)
 obj$doublet_class <- 'not_run'
 if(requireNamespace('scDblFinder',quietly=TRUE)) {
   stamp('Calling doublets per biological sample with scDblFinder')
   calls <- list()
   for(s in unique(obj$sample)) {
     cache <- file.path(root,'01_QC',paste0('doublets_',s,'.csv'))
     if(file.exists(cache)) calls[[s]] <- fread(cache,data.table=FALSE) else {
       stamp('Doublet detection sample: ',s)
       code <- system2(file.path(R.home('bin'),'Rscript'),c(shQuote(file.path(root,'scripts/detect_doublets_one_sample.R')),s))
       if(code!=0 || !file.exists(cache)) stop('Doublet detection failed for ',s)
       calls[[s]] <- fread(cache,data.table=FALSE)
     }
   }
   calls <- rbindlist(calls)
   obj$doublet_class <- calls$class[match(colnames(obj),calls$barcode)]
   stopifnot(!anyNA(obj$doublet_class))
   outcsv(calls,'01_QC/doublet_calls.csv')
   obj <- subset(obj,cells=colnames(obj)[obj$doublet_class=='singlet'])
   rm(calls);gc()
 }
 stamp('Normalizing and identifying variable features')
 obj <- NormalizeData(obj,verbose=FALSE)
 obj <- FindVariableFeatures(obj,selection.method='vst',nfeatures=3000,verbose=FALSE)
 hvgs <- VariableFeatures(obj)
 hvgs <- hvgs[!grepl('^mt-|^Rpl|^Rps|^Xist$|^Ddx3y$|^Eif2s3y$|^Kdm5d$|^Uty$',hvgs)]
 VariableFeatures(obj)<-hvgs
 obj <- ScaleData(obj,features=hvgs,verbose=FALSE)
 obj <- RunPCA(obj,features=hvgs,npcs=40,verbose=FALSE,seed.use=183206)
 obj <- FindNeighbors(obj,dims=1:30,verbose=FALSE)
 obj <- FindClusters(obj,resolution=.6,algorithm=1,random.seed=183206,verbose=FALSE)
 obj <- RunUMAP(obj,dims=1:30,n.neighbors=30,min.dist=.3,seed.use=183206,verbose=FALSE)
 clusters <- levels(Idents(obj)); genes <- intersect(unique(unlist(markers)),rownames(obj))
 expr <- LayerData(obj,layer='data')
 av <- sapply(clusters,function(k) Matrix::rowMeans(expr[genes,Idents(obj)==k,drop=FALSE]))
 pct <- sapply(clusters,function(k) Matrix::rowMeans(expr[genes,Idents(obj)==k,drop=FALSE]>0)*100)
 outcsv(data.frame(gene=rownames(av),av,check.names=FALSE),'02_annotation/cluster_marker_mean_log_expression.csv')
 outcsv(data.frame(gene=rownames(pct),pct,check.names=FALSE),'02_annotation/cluster_marker_percent.csv')
 z <- t(scale(t(av)));z[!is.finite(z)]<-0
 scores <- sapply(markers,function(gs) colMeans(z[intersect(gs,rownames(z)),,drop=FALSE]))
 suggestions <- colnames(scores)[max.col(scores,ties.method='first')]
 annot <- data.frame(cluster=clusters,cells=as.integer(table(Idents(obj))),suggested_type=suggestions,
   cell_type=suggestions,exclude=FALSE,annotation_note='Marker-score suggestion; manually review before final stage')
 outcsv(annot,'02_annotation/cluster_annotation_suggestions.csv')
 outcsv(data.frame(cluster=clusters,scores,check.names=FALSE),'02_annotation/cluster_marker_scores.csv')
 outcsv(data.frame(barcode=colnames(obj),obj[[]],Embeddings(obj,'umap')),'02_annotation/preannotation_cell_metadata.csv')
 saveRDS(obj,object_path,compress=FALSE)
 export_top_markers(obj)
 p<-DimPlot(obj,label=TRUE,repel=TRUE,raster=FALSE,pt.size=.1)+ggtitle('Unannotated clusters')
 saveplot(p,'QC_cluster_review.pdf',8,6)
 stamp('CLUSTER_STAGE_COMPLETE: review marker CSVs and create cluster_annotation_reviewed.csv')
 if(stage=='cluster') stamp('Review annotation before running the final stage.')
}

if(stage %in% c('final','all')) {
 annotation_path<-file.path(root,'02_annotation/cluster_annotation_reviewed.csv')
 if(!file.exists(annotation_path)) stop('Manual cluster review is required: create 02_annotation/cluster_annotation_reviewed.csv from suggestions.')
 obj<-readRDS(object_path)
 ann<-fread(annotation_path,data.table=FALSE)
 stopifnot(!anyDuplicated(ann$cluster),all(as.character(unique(Idents(obj))) %in% as.character(ann$cluster)))
 ix<-match(as.character(Idents(obj)),as.character(ann$cluster))
 obj$cell_type<-ann$cell_type[ix]
 obj$annotation_exclude<-as.logical(ann$exclude[ix])
 obj<-subset(obj,cells=colnames(obj)[!obj$annotation_exclude])
 obj$genotype<-factor(obj$genotype,levels=c('WT','rd10'))
 md<-data.frame(barcode=colnames(obj),obj[[]],Embeddings(obj,'umap'),check.names=FALSE)
 names(md)[(ncol(md)-1):ncol(md)]<-c('UMAP_1','UMAP_2')
 outcsv(md,'02_annotation/cell_metadata.csv')
 outcsv(as.data.frame(table(sample=obj$sample,cell_type=obj$cell_type)),'02_annotation/cell_counts_by_sample_type.csv')
 expr<-LayerData(obj,layer='data'); counts<-LayerData(obj,layer='counts')
 celltypes<-names(palette)[names(palette) %in% unique(obj$cell_type)]
 obj$cell_type<-factor(obj$cell_type,levels=celltypes)
 md$cell_type<-factor(md$cell_type,levels=celltypes)
 stamp('Annotated cells ',ncol(obj),'; rods ',sum(obj$cell_type=='Rods'),'; cones ',sum(obj$cell_type=='Cones'))
 pA<-ggplot(md,aes(UMAP_1,UMAP_2,color=cell_type))+geom_point(size=.35,alpha=.85,stroke=0)+
   scale_color_manual(values=palette,drop=TRUE)+guides(color=guide_legend(override.aes=list(size=2,alpha=1),ncol=1))+
   coord_equal()+labs(title='Retinal cell atlas',subtitle=paste(format(nrow(md),big.mark=','),'cells after filtering'),color=NULL)+theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text=element_blank(),legend.position='right')
 marker_display<-c('Rho','Gnat1','Nrl','Arr3','Gnat2','Opn1sw','Rlbp1','Glul','Vsx2','Grm6','Gad1','Tfap2a','Lhx1','Onecut2','C1qa','Aif1','Pecam1','Cldn5','Rgs5','Pdgfrb','Gfap','Rbpms')
 marker_display<-intersect(marker_display,rownames(obj))
 pB<-DotPlot(obj,features=marker_display,group.by='cell_type',dot.scale=5,cols=c('#E8EDF1','#426A8C'))+
   RotatedAxis()+labs(title='Cell-type marker expression',x=NULL,y=NULL,color='Scaled mean\nexpression',size='Cells (%)')+
   guides(color=guide_colorbar(title='Scaled mean expression',order=1,direction='horizontal',title.position='top',barwidth=grid::unit(3,'cm'),barheight=grid::unit(.25,'cm'),display='rectangles'),
     size=guide_legend(title='Cells (%)',order=2,title.position='top',nrow=1,override.aes=list(color='#555555')))+
   theme(axis.text.x=element_text(size=7),axis.text.y=element_text(size=8),legend.position='bottom',legend.box='vertical')
 pr<-md[md$cell_type %in% c('Rods','Cones'),]
 pC<-ggplot(pr,aes(UMAP_1,UMAP_2,color=cell_type))+geom_point(size=.35,alpha=.85,stroke=0)+facet_wrap(~genotype)+
   scale_color_manual(values=palette)+coord_equal()+labs(title='Rod and cone photoreceptors',color=NULL)+
   guides(color=guide_legend(override.aes=list(size=2.5,alpha=1)))+
   theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text=element_blank(),legend.position='bottom')
 de_list<-list();norm_list<-list();de_counts<-list()
 for(ct in c('Rods','Cones')) {
   stamp('Pseudobulk DE for ',ct)
   ids<-which(obj$cell_type==ct);samps<-c('WT_m','WT_f','rd10_m','rd10_f')
   nper<-table(factor(obj$sample[ids],levels=samps))
   if(any(nper<20)) stop('Fewer than 20 ',ct,' in a biological sample; DE not run.')
   agg<-sapply(samps,function(s) Matrix::rowSums(counts[,ids[obj$sample[ids]==s],drop=FALSE]))
   storage.mode(agg)<-'integer'
   coldata<-data.frame(row.names=samps,genotype=factor(c('WT','WT','rd10','rd10'),levels=c('WT','rd10')),sex=factor(c('M','F','M','F')))
   outcsv(data.frame(gene=rownames(agg),agg),'03_pseudobulk_DE/' |> paste0(ct,'_pseudobulk_counts.csv'))
   tested<-rowSums(agg>=10)>=2
   dds<-DESeq2::DESeqDataSetFromMatrix(agg[tested,,drop=FALSE],coldata,~genotype)
   dds<-DESeq2::DESeq(dds,sfType='poscounts',quiet=TRUE)
   res<-as.data.frame(DESeq2::results(dds,contrast=c('genotype','rd10','WT'),alpha=.05))
   res$gene<-rownames(res)
   res$pct_WT<-Matrix::rowMeans(counts[res$gene,ids[obj$genotype[ids]=='WT'],drop=FALSE]>0)*100
   res$pct_rd10<-Matrix::rowMeans(counts[res$gene,ids[obj$genotype[ids]=='rd10'],drop=FALSE]>0)*100
   res$status<-ifelse(!is.na(res$padj)&res$padj<.05&res$log2FoldChange>=.5,'Up',ifelse(!is.na(res$padj)&res$padj<.05&res$log2FoldChange<=-.5,'Down','Not significant'))
   res$cell_type<-ct
   nc<-DESeq2::counts(dds,normalized=TRUE)
   res$sex_direction_consistent<-((nc[res$gene,'rd10_m']-nc[res$gene,'WT_m'])*res$log2FoldChange>0)&((nc[res$gene,'rd10_f']-nc[res$gene,'WT_f'])*res$log2FoldChange>0)
   outcsv(res,paste0('03_pseudobulk_DE/',ct,'_rd10_vs_WT_all_results.csv'))
   outcsv(res[res$status!='Not significant',],paste0('03_pseudobulk_DE/',ct,'_significant_DEGs.csv'))
   outcsv(data.frame(gene=rownames(nc),nc),paste0('03_pseudobulk_DE/',ct,'_normalized_pseudobulk_counts.csv'))
   ddssex<-DESeq2::DESeqDataSetFromMatrix(agg[tested,,drop=FALSE],coldata,~sex+genotype)
   ddssex<-DESeq2::DESeq(ddssex,sfType='poscounts',quiet=TRUE)
   rs<-as.data.frame(DESeq2::results(ddssex,contrast=c('genotype','rd10','WT'),alpha=.05));rs$gene<-rownames(rs)
   outcsv(rs,paste0('03_pseudobulk_DE/',ct,'_sex_adjusted_sensitivity.csv'))
   de_list[[ct]]<-res;norm_list[[ct]]<-nc
   de_counts[[ct]]<-data.frame(cell_type=ct,tested=nrow(res),Up=sum(res$status=='Up'),Down=sum(res$status=='Down'),WT_m=nper[1],WT_f=nper[2],rd10_m=nper[3],rd10_f=nper[4])
 }
 de<-rbindlist(de_list);outcsv(rbindlist(de_counts),'03_pseudobulk_DE/DEG_summary.csv')
 de$mlogq<--log10(pmax(de$padj,1e-100))
 pD<-ggplot(de,aes(log2FoldChange,mlogq,color=status))+geom_point(size=.6,alpha=.65,na.rm=TRUE)+
   geom_vline(xintercept=c(-.5,.5),linewidth=.25,linetype=2,color='#999999')+geom_hline(yintercept=-log10(.05),linewidth=.25,linetype=2,color='#999999')+
   facet_wrap(~cell_type,scales='free')+scale_color_manual(values=c(Up='#C7766C',Down='#6F98B7','Not significant'='#D3D7DA'))+
   labs(title='Mouse-level pseudobulk differential expression',x=expression(log[2]*' fold change (rd10 / WT)'),y=expression(-log[10]*' adjusted P'),color=NULL)+theme(legend.position='bottom')
 rodsup<-de_list$Rods$gene[de_list$Rods$status=='Up'];conesup<-de_list$Cones$gene[de_list$Cones$status=='Up']
 shared<-intersect(rodsup,conesup)
 allup<-union(rodsup,conesup)
 evidence<-merge(de_list$Rods,de_list$Cones,by='gene',all=TRUE,suffixes=c('_Rods','_Cones'))
 evidence$up_support<-ifelse(evidence$gene %in% shared,'Both',ifelse(evidence$gene %in% rodsup,'Rods only',ifelse(evidence$gene %in% conesup,'Cones only','Neither')))
 evidence$globin_transcript_flag<-grepl('^Hba|^Hbb',evidence$gene)
 outcsv(evidence,'04_candidate_genes/all_rod_cone_gene_evidence.csv')
 outcsv(evidence[evidence$gene %in% shared,],'04_candidate_genes/unrestricted_shared_UP_rod_cone.csv')
 writeLines(shared,file.path(root,'04_candidate_genes/unrestricted_shared_UP_mouse_symbols.txt'))
 refpath<-file.path(dirname(root),'05_mouse_to_human_CMap_query/babelgene_mouse_human_reference.csv')
 if(file.exists(refpath)) {
   ref<-fread(refpath,data.table=FALSE)
   ref<-ref[ref$unambiguous_one_to_one==TRUE & ref$support_n>=3,c('symbol','human_symbol','support_n')]
   names(ref)[1]<-'gene'
   hm<-merge(evidence[evidence$gene %in% shared,],ref,by='gene',all.x=TRUE)
   outcsv(hm,'04_candidate_genes/shared_UP_mouse_human_ortholog_evidence.csv')
   writeLines(sort(unique(na.omit(hm$human_symbol))),file.path(root,'04_candidate_genes/shared_UP_human_symbols.txt'))
   file.copy(refpath,file.path(root,'00_raw/ortholog_reference_snapshot.csv'),overwrite=TRUE)
 }
 overlaps<-data.frame(group=c('Rods only','Both','Cones only'),count=c(length(setdiff(rodsup,conesup)),length(shared),length(setdiff(conesup,rodsup))))
 overlaps$group<-factor(overlaps$group,levels=rev(c('Rods only','Both','Cones only')))
 outcsv(overlaps,'04_candidate_genes/unrestricted_UP_overlap_counts.csv')
 pE<-ggplot(overlaps,aes(count,group,fill=group))+geom_col(width=.6)+geom_text(aes(label=count),hjust=-.15,size=3)+
   scale_fill_manual(values=c('Rods only'=unname(palette['Rods']),'Both'='#74A89C','Cones only'=unname(palette['Cones'])))+
   scale_x_continuous(expand=expansion(mult=c(0,.15)))+labs(title='Overlap of upregulated genes',x='Number of mouse genes',y=NULL)+theme(legend.position='none')
 common<-evidence[evidence$gene %in% shared,]
 common$worst_FDR<-pmax(common$padj_Rods,common$padj_Cones)
 common<-common[order(common$worst_FDR,common$gene),]
 top<-head(common$gene,20)
 if(length(top)) {
   dots<-de[de$gene %in% top,];dots$gene<-factor(dots$gene,levels=rev(top));dots$cell_type<-factor(dots$cell_type,levels=c('Rods','Cones'))
   pF<-ggplot(dots,aes(cell_type,gene,size=pmin(mlogq,20),color=log2FoldChange))+geom_point()+
    scale_color_gradient(low='#F0D3BA',high='#B2594F',guide=guide_colorbar(display='rectangles'))+scale_size_area(max_size=5)+
    labs(title=paste0('Shared upregulated genes (top ',length(top),')'),x=NULL,y=NULL,color=expression(log[2]*FC),size='-log10 adjusted P\n(capped at 20)')+
    theme(legend.position='right',axis.text.y=element_text(size=7))
 } else pF<-ggplot()+annotate('text',x=0,y=0,label='No shared upregulated genes\nat the specified thresholds')+theme_void()+ggtitle('Shared upregulated genes')
 panels<-list(A=pA,B=pB,C=pC,D=pD,E=pE,F=pF)
 for(nm in names(panels)) saveplot(panels[[nm]],paste0('panels/Panel_',nm,'.pdf'),if(nm=='B')8 else 6,if(nm=='F')6 else 4)
 plot_caption<-'P21 retina. WT: 2 mice; rd10: 2 mice. Upregulated genes: BH-adjusted P < 0.05 and log2FC >= 0.5.'
 main<-((pA|pB)/(pC|pD)/(pE|pF))+plot_annotation(tag_levels='A',caption=plot_caption,theme=theme(plot.tag=element_text(face='bold',size=14),plot.caption=element_text(size=8)))
 saveplot(main,'Figure1_GSE183206_main.pdf',14,15)
 core<-((pA|pB)/(pE|pF))+plot_annotation(tag_levels='A',caption=plot_caption) & theme(plot.tag=element_text(face='bold',size=13),plot.caption=element_text(size=8))
 saveplot(core,'Figure1_GSE183206_core_panels.pdf',13,10)
 qc<-fread(file.path(root,'01_QC/all_cells_QC.csv'),data.table=FALSE)
 qcplots<-lapply(c('nFeature_RNA','nCount_RNA','percent.mt'),function(v)ggplot(qc,aes(sample,.data[[v]],fill=sample))+geom_violin(scale='width',linewidth=.2)+labs(x=NULL,y=v,title=paste('QC:',v))+theme(legend.position='none'))
 qcgrid<-wrap_plots(qcplots,nrow=1)
 sampleUMAP<-ggplot(md,aes(UMAP_1,UMAP_2,color=cell_type))+geom_point(size=.35,alpha=.8,stroke=0)+facet_wrap(~sample)+scale_color_manual(values=palette)+coord_equal()+guides(color=guide_legend(override.aes=list(size=2.5,alpha=1)))+theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position='bottom')+labs(title='Cell-type annotations by biological sample',color=NULL)
 ctab<-as.data.frame(table(sample=obj$sample,cell_type=obj$cell_type));ctab<-ctab[ctab$Freq>0,]
 cp<-ggplot(ctab,aes(sample,Freq,fill=cell_type))+geom_col()+scale_fill_manual(values=palette)+labs(title='Captured cells per sample',x=NULL,y='Cells',fill=NULL)+theme(legend.position='bottom')
 pca_list<-list();hm_list<-list();full_hm_list<-list()
 for(ct in c('Rods','Cones')){
   nc<-norm_list[[ct]];keep<-head(names(sort(apply(log2(nc+1),1,var),decreasing=TRUE)),1000)
   pc<-prcomp(t(log2(nc[keep,,drop=FALSE]+1)),scale.=FALSE)
   pcdf<-data.frame(sample=rownames(pc$x),PC1=pc$x[,1],PC2=pc$x[,2],genotype=c('WT','WT','rd10','rd10'),sex=c('M','F','M','F'))
   pca_list[[ct]]<-ggplot(pcdf,aes(PC1,PC2,color=genotype,shape=sex,label=sample))+geom_point(size=3)+geom_text_repel(size=3)+scale_color_manual(values=groupcols)+labs(title=paste(ct,'pseudobulk PCA'),color=NULL)
   if(length(top)){
     z<-t(scale(t(log2(nc[top,,drop=FALSE]+1))));z[!is.finite(z)]<-0
     ht<-as.data.frame(as.table(z));names(ht)<-c('gene','sample','z')
     ht$gene<-factor(ht$gene,levels=rev(top));ht$sample<-factor(ht$sample,levels=c('WT_m','WT_f','rd10_m','rd10_f'))
     hm_list[[ct]]<-ggplot(ht,aes(sample,gene,fill=z))+geom_tile()+scale_fill_gradient2(low='#6791AE',mid='white',high='#CB786C',limits=c(-2,2),oob=scales::squish,guide=guide_colorbar(display='rectangles'))+labs(title=paste(ct,'sample-level expression'),x=NULL,y=NULL,fill='Row z-score')+theme(axis.text.x=element_text(angle=45,hjust=1),axis.text.y=element_text(size=8))
   }
   if(length(shared)){
     alltop<-common$gene
     zz<-t(scale(t(log2(nc[alltop,,drop=FALSE]+1))));zz[!is.finite(zz)]<-0
     htall<-as.data.frame(as.table(zz));names(htall)<-c('gene','sample','z')
     htall$gene<-factor(htall$gene,levels=rev(alltop));htall$sample<-factor(htall$sample,levels=c('WT_m','WT_f','rd10_m','rd10_f'))
     full_hm_list[[ct]]<-ggplot(htall,aes(sample,gene,fill=z))+geom_tile()+scale_fill_gradient2(low='#6791AE',mid='white',high='#CB786C',limits=c(-2,2),oob=scales::squish,guide=guide_colorbar(display='rectangles'))+labs(title=paste(ct,'all shared upregulated genes'),x=NULL,y=NULL,fill='Row z-score')+theme(axis.text.x=element_text(angle=45,hjust=1),axis.text.y=element_text(size=6))
   }
 }
 pdf_device(file.path(figdir,'Supplement_GSE183206_QC_and_validation.pdf'),width=12,height=8)
 print(qcgrid);print(sampleUMAP);print(cp);print(wrap_plots(pca_list,nrow=1));if(length(hm_list))print(wrap_plots(hm_list,nrow=1));if(length(full_hm_list))print(wrap_plots(full_hm_list,nrow=1));dev.off()
 if(length(args)>=2 && file.exists(args[2])) {
   candidate_species<-if(length(args)>=3)args[3] else 'human'
   file<-args[2]
   if(grepl('\\.csv$',file,ignore.case=TRUE)){
     input<-fread(file,data.table=FALSE);coln<-intersect(c('human_symbol','gene_symbol','mouse_symbol','gene','symbol'),names(input))[1]
     if(is.na(coln)) stop('Candidate CSV needs a recognizable symbol column')
     cand<-unique(na.omit(input[[coln]]))
   }else cand<-unique(trimws(readLines(file,warn=FALSE)))
   cand<-cand[nzchar(cand)]
   if(candidate_species=='human'){
     ref<-fread(file.path(dirname(root),'05_mouse_to_human_CMap_query/babelgene_mouse_human_reference.csv'),data.table=FALSE)
     ref<-ref[ref$unambiguous_one_to_one==TRUE&ref$support_n>=3,]
     cm<-data.frame(human_symbol=cand);cm<-merge(cm,ref[,c('human_symbol','symbol')],by='human_symbol',all.x=TRUE);names(cm)[names(cm)=='symbol']<-'gene'
   }else cm<-data.frame(gene=cand)
   cm<-merge(cm,evidence,by='gene',all.x=TRUE)
   outcsv(cm,'04_candidate_genes/submitted_candidates_rod_cone_evidence.csv')
   outcsv(cm[!is.na(cm$up_support)&cm$up_support=='Both',],'04_candidate_genes/submitted_candidates_shared_UP.csv')
   file.copy(file,file.path(root,'00_raw',paste0('submitted_candidates_',basename(file))),overwrite=TRUE)
   writeLines(paste('Confirmed candidate input:',normalizePath(file),'unique symbols:',length(cand),'species:',candidate_species),file.path(root,'04_candidate_genes/candidate_input_status.txt'))
 }else writeLines('User requested an independent stepwise analysis without a prespecified 76-gene list. Shared-UP genes are derived de novo from mouse-level rod/cone DE. No target gene count or drug outcome was imposed.',file.path(root,'04_candidate_genes/candidate_input_status.txt'))
 saveRDS(obj,file.path(root,'06_objects/GSE183206_annotated.rds'),compress=FALSE)
 writeLines(capture.output(sessionInfo()),file.path(root,'scripts/R_sessionInfo.txt'))
 outcsv(data.frame(file=c('GSE183206_aggr_filtered_counts_matrix.h5','GSE183206_family.soft.gz'),md5=unname(tools::md5sum(file.path(root,'00_raw',c('GSE183206_aggr_filtered_counts_matrix.h5','GSE183206_family.soft.gz'))))),'00_raw/input_checksums.csv')
 if(requireNamespace('qpdf',quietly=TRUE)) for(f in list.files(figdir,pattern='\\.pdf$',recursive=TRUE,full.names=TRUE)){
   fixed<-tempfile(pattern='pdf_xref_',tmpdir=dirname(f),fileext='.pdf')
   qpdf::pdf_compress(f,output=fixed)
   stopifnot(file.exists(fixed),file.info(fixed)$size>100)
   file.copy(fixed,f,overwrite=TRUE);unlink(fixed)
 }
 writeLines(capture.output(sessionInfo()),file.path(root,'scripts/R_sessionInfo.txt'))
 stamp('FINAL_COMPLETE; shared UP genes: ',length(shared))
}
