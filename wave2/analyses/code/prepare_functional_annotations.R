options(stringsAsFactors=FALSE)
args<-commandArgs(TRUE);stopifnot(length(args)==1)
O<-args[1];D<-file.path(O,"functional_cell");dir.create(file.path(D,"annotations"),showWarnings=FALSE)
suppressPackageStartupMessages({library(AnnotationDbi);library(org.Hs.eg.db)})
stopifnot(as.character(packageVersion("org.Hs.eg.db"))=="3.21.0")
write.table(AnnotationDbi::metadata(org.Hs.eg.db),file.path(D,"annotations","ORG_HS_METADATA.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
loc<-read.table(file.path(O,"references/magma_official/NCBI37.3.zip.contents/NCBI37.3.gene.loc"),header=FALSE,sep="\t",colClasses="character",quote="")
colnames(loc)<-c("ENTREZID","CHR","START","END","STRAND","SYMBOL")
sym<-unique(loc[,c("SYMBOL","ENTREZID")]);bad_sym<-names(which(table(sym$SYMBOL)>1))
sym<-sym[!sym$SYMBOL %in% bad_sym,]
write.table(sym,file.path(D,"annotations","NCBI37_UNIQUE_SYMBOL_ENTREZ.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
gmt<-readLines(file.path(O,"references/magma_official/ReactomePathways.gmt.zip.contents/ReactomePathways.gmt"))
sets<-strsplit(gmt,"\t",fixed=TRUE)
audit<-list();kept<-list();smap<-setNames(sym$ENTREZID,sym$SYMBOL)
ids<-vapply(sets,function(x)x[2],character(1));duplicate_ids<-ids[duplicated(ids)|duplicated(ids,fromLast=TRUE)]
for(i in seq_along(sets)){
 x<-sets[[i]];id<-x[2];gs<-unique(x[-c(1,2)]);mapped<-unique(unname(smap[gs]));mapped<-mapped[!is.na(mapped)]
 why<-if(!grepl("^R-HSA-",id))"NOT_HUMAN_PATHWAY" else if(id %in% duplicate_ids)"DUPLICATE_ID" else if(length(mapped)<10)"LT10_MAPPED" else if(length(mapped)>500)"GT500_MAPPED" else "INCLUDED"
 audit[[i]]<-data.frame(SET=id,NAME=x[1],SOURCE_GENES=length(gs),MAPPED_GENES=length(mapped),STATUS=why)
 if(why=="INCLUDED")kept[[id]]<-paste(c(id,sort(mapped)),collapse=" ")
}
writeLines(unlist(kept),file.path(D,"annotations","REACTOME_HUMAN_10_500.sets"))
write.table(do.call(rbind,audit),file.path(D,"annotations","REACTOME_MAPPING_AUDIT.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
g<-read.table(file.path(O,"references/magma_official/FUMA_GTEx54_v8.data"),header=TRUE,sep="\t",check.names=FALSE,quote="")
g$GENE<-sub("\\.[0-9]+$","",g$GENE);stopifnot(ncol(g)==56)
valid<-intersect(unique(g$GENE),keys(org.Hs.eg.db,keytype="ENSEMBL"))
m<-unique(AnnotationDbi::select(org.Hs.eg.db,keys=valid,keytype="ENSEMBL",columns=c("ENTREZID","SYMBOL")))
write.table(m,file.path(D,"annotations","GTEX_SOURCE_ID_MAP_ALL.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
me<-unique(m[!is.na(m$ENTREZID),c("ENSEMBL","ENTREZID")])
bad_e<-names(which(table(me$ENSEMBL)>1));bad_n<-names(which(table(me$ENTREZID)>1))
me<-me[!me$ENSEMBL %in% bad_e & !me$ENTREZID %in% bad_n & me$ENTREZID %in% loc$ENTREZID,]
bad_g<-g$GENE[duplicated(g$GENE)|duplicated(g$GENE,fromLast=TRUE)]
g<-g[!g$GENE %in% bad_g,];v<-match(me$ENSEMBL,g$GENE)
ok<-!is.na(v);me<-me[ok,];v<-v[ok]
gg<-g[v,-1];stopifnot(all(is.finite(as.matrix(gg))),length(unique(me$ENTREZID))==nrow(me))
gg<-data.frame(GENE=me$ENTREZID,gg,check.names=FALSE)
write.table(gg,file.path(D,"annotations","GTEX54_ENTREZ.covar"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(me,file.path(D,"annotations","GTEX_ACCEPTED_ID_MAP.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
summary<-data.frame(metric=c("NCBI_gene_rows","ambiguous_NCBI_symbols","Reactome_source_sets","Reactome_included_sets","GTEx_source_genes","GTEx_ambiguous_Ensembl","GTEx_ambiguous_Entrez","GTEx_accepted_genes","GTEx_tissue_targets"),value=c(nrow(loc),length(bad_sym),length(sets),length(kept),nrow(g),length(bad_e),length(bad_n),nrow(gg),ncol(gg)-2))
write.table(summary,file.path(D,"annotations","MAPPING_RECEIPT.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(D,"annotations","R_SESSION.txt"))
print(summary)
