suppressPackageStartupMessages(library(data.table));setDTthreads(1)
src=file.path(Sys.getenv('H'),'functional_cell')
out=file.path(Sys.getenv('D'),'magma');dir.create(out,showWarnings=FALSE)
setwd(src)
for(mode in c("working_N","asymptotic_N1e9")) for(test in c('gtex54','reactome')){
 nm=paste0(if(test=='gtex54')'GTEX54' else 'REACTOME','_TRAIT_',if(mode!='working_N')'N_LIMIT_' else '',if(test=='gtex54')'ALL432.tsv' else 'ALL.tsv')
 x=fread(nm,na.strings=c('','NA','nan'))
 id=if(test=='gtex54')'FULL_NAME' else 'VARIABLE'
 stopifnot(!anyDuplicated(x,by=c("trait",id)))
 readone=function(t){
 prefix=file.path(mode,paste0(t,'_',test));log=readLines(paste0(prefix,'.log'));gl=readLines(file.path(mode,paste0(t,'.log')))
 stopifnot(any(grepl('MAGMA v1.10',log,fixed=T)),any(grepl('MAGMA v1.10',gl,fixed=T)),any(grepl(if(mode=='working_N')'ncol=N' else 'N=1000000000',gl,fixed=T)))
 if(test=='gtex54')stopifnot(any(grepl('condition-hide=Average',log,fixed=T)))
 path=paste0(prefix,'.gsa.out')
 stopifnot(any(grepl('one-sided, positive (set), two-sided (covar)',readLines(path,n=6),fixed=T)))
 z=fread(path,skip='VARIABLE',header=T);z[,trait:=t]
 stopifnot(!anyDuplicated(z,by=id))
 z
 }
 y=rbindlist(lapply(unique(x$trait),readone))
 z=merge(x,y,by=c('trait',id),all=T,suffixes=c('_archive',''))
 stopifnot(nrow(z)==nrow(x))
 for(col in c('NGENES','BETA','BETA_STD','SE','P')){
   a=z[[col]];b=z[[paste0(col,'_archive')]]
   stopifnot(isTRUE(all.equal(a,b,check.attributes=FALSE,tolerance=1e-10)))
 }
 z[is.finite(P),BH:=stats::p.adjust(P,'BH')]
 z[is.finite(P),BONF:=stats::p.adjust(P,'bonferroni'),by=trait]
 print(list(nm,nrow(y),nrow(z),sum(z$BH<.05,na.rm=T),max(abs(z$BH-z$BH_ALL_ESTIMABLE),na.rm=T),max(abs(z$BONF-z$BONF_WITHIN_TRAIT),na.rm=T)))
 z[,status:=fifelse(is.finite(P),'estimated','not_estimable')]
 fwrite(z,file.path(out,nm),sep='\t',na='NA')
}

