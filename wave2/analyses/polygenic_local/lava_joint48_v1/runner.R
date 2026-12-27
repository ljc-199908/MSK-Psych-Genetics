#!/usr/bin/env Rscript
.libPaths(c('./references/phase4_gene_to_cell_20260914/Rlib',.libPaths()))
suppressPackageStartupMessages(library(LAVA));if(as.character(packageVersion('LAVA'))!='0.1.5')stop('LAVA version must be 0.1.5');suppressPackageStartupMessages(library(data.table));suppressPackageStartupMessages(library(jsonlite));setDTthreads(1)
script_path<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]));source(file.path(dirname(script_path),'shard_state.R'))
a<-commandArgs(trailingOnly=TRUE);if(length(a)!=1L)stop('expected prepared contract JSON')
cfg<-fromJSON(a[1],simplifyVector=TRUE);stopifnot(cfg$contract_state=='LOCKED',length(cfg$admitted)>0L)
input<-process.input(input.info.file=cfg$input_info,sample.overlap.file=cfg$overlap_file,ref.prefix=cfg$reference_prefix,phenos=cfg$admitted)
loc<-read.loci(cfg$loci_file);pairs<-fread(cfg$pair_file);traits<-cfg$all_traits
trait_state<-function(t)as.character(cfg$traits[[t]]$status)
stopifnot(nrow(loc)==2495L,nrow(pairs)==48L,length(traits)==14L,identical(sort(unique(loc$CHR)),1:22))
if(is.null(input$analysis.snps))stop('official process.input lacks analysis.snps; inspect installed schema')
seeds<-fread(file.path(cfg$work_dir,'seed_grid.tsv'))
# Persist the official common-support object without reconstructing its contents.
saveRDS(input$analysis.snps,file.path(cfg$work_dir,'analysis_snps.rds'))
ref<-as.data.table(input$reference$snp.info);ref<-ref[SNP %in% input$analysis.snps];positions<-lapply(split(ref$POS,ref$CHR),sort);cov<-ref[,.(common_aligned_snps=.N),by=CHR];fwrite(cov,file.path(cfg$work_dir,'COMMON_SUPPORT_BY_CHR.tsv'),sep='\t')
write_json(list(common_aligned_snps=length(input$analysis.snps),aligned_per_trait=setNames(vapply(input$sum.stats,nrow,integer(1)),names(input$sum.stats)),unalignable_snps=length(input$unalignable.snps),traits=cfg$admitted),file.path(cfg$work_dir,'COMMON_SUPPORT_RECEIPT.json'),auto_unbox=TRUE,pretty=TRUE)
qa_done<-file.exists(file.path(cfg$work_dir,'UNIV_SUBSET_QA.json'))
scalar<-function(x,n){if(is.null(x)||!n%in%names(x)||!length(x[[n]]))NA_real_ else as.numeric(x[[n]][1])}
for(i in seq_len(nrow(loc))){
 f<-file.path(cfg$work_dir,'shards',sprintf('%04d.rds',i));if(!is.null(shard_load(f,cfg$identity,i)))next
 l<-loc[i,,drop=FALSE];err<-'';diag<-character();pos<-positions[[as.character(l$CHR)]];n_before<-count_common_region(pos,l$START,l$STOP)
 out<-capture.output(obj<-tryCatch(withCallingHandlers(process.locus(l,input,phenos=cfg$admitted),warning=function(w){diag<<-c(diag,paste('WARNING',conditionMessage(w)))},message=function(m){diag<<-c(diag,paste('MESSAGE',conditionMessage(m)))}),error=function(e){err<<-conditionMessage(e);NULL}))
 if(is.null(obj)&&!nzchar(err))err<-'official process.locus returned NULL; see region diagnostic'
 dir.create(file.path(cfg$work_dir,'region_logs'),showWarnings=FALSE);regionlog<-file.path(cfg$work_dir,'region_logs',sprintf('%04d.%s.log',i,Sys.getpid()))
 writeLines(c(paste('LOC',l$LOC,'CHR',l$CHR,'START',l$START,'STOP',l$STOP),out,diag,if(nzchar(err))paste('ERROR',err)),regionlog)
 u<-NULL;present<-character();n<-k<-NA_integer_;N<-NULL
 if(!is.null(obj)){present<-obj$phenos;n<-obj$n.snps;k<-obj$K;N<-obj$N;u<-tryCatch(run.univ(obj,phenos=present),error=function(e){err<<-conditionMessage(e);NULL})}
 candidate<-qa_candidate(u)
 if(!qa_done && !is.na(candidate)){one<-run.univ(obj,phenos=candidate);allrow<-u[match(candidate,u$phen),,drop=FALSE];equal<-isTRUE(all.equal(as.data.frame(one),as.data.frame(allrow),check.attributes=FALSE));write_json(list(LOC=as.character(l$LOC),trait=candidate,match=equal),file.path(cfg$work_dir,'UNIV_SUBSET_QA.json'),auto_unbox=TRUE);if(!equal)stop('univ subset QA failed');qa_done<-TRUE}
 dropped<-if(is.null(obj))NA_character_ else setdiff(cfg$admitted,present);n_removed<-if(is.finite(n))n_before-n else NA_integer_
 uni<-rbindlist(lapply(traits,function(t){q<-if(!is.null(u)&&t%in%u$phen)u[match(t,u$phen),,drop=FALSE] else NULL;data.table(LOC=as.character(l$LOC),CHR=l$CHR,START=l$START,STOP=l$STOP,trait=t,n_common_before_processing=n_before,n_snps=n,n_removed_processing=n_removed,official_dropped_traits=paste(dropped,collapse='|'),region_log=regionlog,K=k,N=if(!is.null(N)&&t%in%names(N))as.numeric(N[t]) else NA_real_,h2_obs=scalar(q,'h2.obs'),p=scalar(q,'p'),status=if(!t%in%cfg$admitted)trait_state(t) else if(is.null(obj))'LOCUS_ERROR' else if(!t%in%present)'OFFICIAL_DROPPED' else if(is.null(q)||!is.finite(scalar(q,'p')))'UNIV_UNESTIMABLE' else 'UNIV_ESTIMATED',error=err)}))
 bi<-rbindlist(lapply(seq_len(nrow(pairs)),function(j){
  t<-as.character(unlist(pairs[j,.(msk,psy)]));p1<-uni[trait==t[1]]$p;p2<-uni[trait==t[2]]$p;state<-'PENDING';b<-NULL;raw<-NA_real_;e<-''
  if(!all(t%in%cfg$admitted))state<-if(any(vapply(t,trait_state,character(1))=='NOT_APPLICABLE'))'NOT_APPLICABLE' else 'HOLD' else if(is.null(obj))state<-'LOCUS_ERROR' else if(!all(t%in%present))state<-'OFFICIAL_DROPPED' else if(!is.finite(p1)||!is.finite(p2))state<-'UNIV_UNESTIMABLE' else if(p1>=.05/2495||p2>=.05/2495)state<-'UNIV_SCREEN_NOT_PASSED' else {
   om<-obj$omega[t,t,drop=FALSE];if(all(is.finite(om))&&om[1,1]>0&&om[2,2]>0)raw<-om[1,2]/sqrt(om[1,1]*om[2,2])
   set.seed(seeds[index==i & pair_index==j]$seed)
   b<-tryCatch(run.bivar(obj,phenos=t),error=function(ex){e<<-conditionMessage(ex);NULL})
   state<-if(!is.null(b)&&nrow(b)==1L&&is.finite(scalar(b,'p'))&&is.finite(scalar(b,'rho')))'BIVARIATE_ESTIMATED' else 'BIVARIATE_UNESTIMABLE'
  }
  rho<-scalar(b,'rho');data.table(LOC=as.character(l$LOC),CHR=l$CHR,START=l$START,STOP=l$STOP,n_common_before_processing=n_before,n_removed_processing=n_removed,official_dropped_traits=paste(dropped,collapse='|'),region_log=regionlog,pair=paste(t,collapse='|'),trait1=t[1],trait2=t[2],n_snps=n,K=k,raw_omega_correlation=raw,rho=rho,rho_boundary_capped=is.finite(rho)&&abs(rho)>=1,bivar_p=scalar(b,'p'),rho_lower=scalar(b,'rho.lower'),rho_upper=scalar(b,'rho.upper'),status=state,error=e)
 }))
 shard_save(f,list(identity=cfg$identity,index=i,univ=uni,bivar=bi))
 if(i%%50==0)cat('CHECKPOINT',i,'/',nrow(loc),'\n')
}
all<-lapply(seq_len(2495),function(i){x<-shard_load(file.path(cfg$work_dir,'shards',sprintf('%04d.rds',i)),cfg$identity,i);if(is.null(x))stop('missing shard');x})
fwrite(rbindlist(lapply(all,`[[`,'univ')),file.path(cfg$work_dir,'UNIV_ALL.tsv'),sep='\t',na='NA')
fwrite(rbindlist(lapply(all,`[[`,'bivar')),file.path(cfg$work_dir,'BIVAR_ALL.tsv'),sep='\t',na='NA')
write_json(list(terminal_shards=2495,identity=cfg$identity),file.path(cfg$work_dir,'EXPORT_RECEIPT.json'),auto_unbox=TRUE,pretty=TRUE)
cat('ALL_SHARDS_WRITTEN\n')
