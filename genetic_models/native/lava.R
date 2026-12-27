suppressPackageStartupMessages({library(data.table);library(jsonlite)})
.libPaths(c('./Rlib',.libPaths()))
suppressPackageStartupMessages(library(LAVA));setDTthreads(1)
stopifnot(as.character(packageVersion('LAVA'))=='0.1.5')
H=Sys.getenv("H");src=file.path(H,'functional_cell/whole_gwas')
cfg=fromJSON(file.path(H,'polygenic_local/lava_joint48_v1/run_full_v1/FINAL_LOCKED_CONTRACT.json'))
v=c('MSKdg','F4','MSKai','MSKbm','F2','F3','F5')
dir.create("local",showWarnings=FALSE);setwd("local")
for(t in v){
 j=fromJSON(file.path(src,paste0(t,'.json')))
 stopifnot(j$status=='COMPLETE',j$build=='GRCh37',j$trait==t)
 fn=paste0(t,'.tsv.gz')
 if(file.exists(fn))next
 stopifnot(strsplit(system2('sha256sum',j$output,stdout=T),' ')[[1]][1]==j$sha256)
 d=fread(j$output,select=c("SNP","A1","A2","SOURCE_Z","N"))
 stopifnot(!anyDuplicated(d$SNP),nrow(d)==j$counts$output_rows,all(is.finite(d$SOURCE_Z)),all(d$N>0))
 d=d[!paste0(A1,A2)%chin%c('AT','TA','GC','CG')]
 print(list(t,nrow(d),range(d$N)))
 setnames(d,'SOURCE_Z','Z');fwrite(d,'staging.gz',sep='\t');stopifnot(file.rename('staging.gz',fn))
 rm(d);gc()
}
f=readRDS(file.path(Sys.getenv('G'),'results/construct/JOINT_FIT.rds'))
dimnames(f$I)=list(colnames(f$S),colnames(f$S))
M=stats::cov2cor(f$I)[v,v]
stopifnot(min(eigen(M,symmetric=T,only.values=T)$values)>0)
write.table(M,'overlap.tsv',sep='\t',quote=FALSE,col.names=NA)
fwrite(data.table(phenotype=v,cases=NA_integer_,controls=NA_integer_,filename=normalizePath(paste0(v,'.tsv.gz'))),'info.tsv',sep='\t',na='NA')
input=LAVA::process.input('info.tsv','overlap.tsv',cfg$reference_prefix,phenos=v)
loc=LAVA::read.loci(cfg$loci_file);stopifnot(nrow(loc)==2495,length(input$analysis.snps)>0)
print(length(input$analysis.snps))
pairs=CJ(x=v[c(1,3,4)],y=v[c(2,5:7)],sorted=FALSE)
dir.create("regions",showWarnings=FALSE)
field=function(d,n)if(!is.null(d)&&n%in%names(d))d[[n]][1] else NA_real_
for(i in seq_len(nrow(loc))){
 out=sprintf('regions/%04d.rds',i)
 if(file.exists(out))next
 l=loc[i,,drop=FALSE];err=''
 o=tryCatch(LAVA::process.locus(l,input,phenos=v),error=function(e){err<<-conditionMessage(e);NULL})
 u=if(!is.null(o))tryCatch(LAVA::run.univ(o,phenos=o$phenos),error=function(e){err<<-conditionMessage(e);NULL}) else NULL
 a=rbindlist(lapply(v,function(t){
 r=if(t%in%u$phen)u[match(t,u$phen),,drop=FALSE] else NULL
 data.table(LOC=l$LOC,trait=t,h2=field(r,'h2.obs'),p=field(r,'p'),reason=if(!is.null(r))'' else if(nzchar(err))err else 'official_drop')
 }))
 b=rbindlist(lapply(seq_len(nrow(pairs)),function(k){
 t=c(pairs$x[k],pairs$y[k]);ps=a$p[match(t,a$trait)];s='screen_failed';r=NULL
 if(anyNA(ps))s='unavailable' else if(all(ps<0.05/2495)){
 s='tested';set.seed(20261222L+i*12L+k)
 r=tryCatch(LAVA::run.bivar(o,phenos=t),error=function(e){s<<-conditionMessage(e);NULL})
 if(!is.finite(field(r,'p'))&&s=='tested')s='not_estimable'
 }
 data.table(LOC=l$LOC,CHR=l$CHR,START=l$START,STOP=l$STOP,msk=t[1],psych=t[2],p1=ps[1],p2=ps[2],rho=field(r,'rho'),lower=field(r,'rho.lower'),upper=field(r,'rho.upper'),p=field(r,'p'),status=s)
 }))
 saveRDS(list(a,b),'next.rds');stopifnot(file.rename('next.rds',out))
 if(i%%25==0||i==1)cat('LOC_DONE',i,format(Sys.time()),'\n')
 if(i==1&&is.null(u)&&nzchar(err))stop(err)
}
lst=lapply(sort(list.files('regions',full.names=TRUE,pattern='rds$')),readRDS)
stopifnot(length(lst)==2495)
b=rbindlist(lapply(lst,'[[',2));b[is.finite(p),q:=stats::p.adjust(p,'BH')]
fwrite(rbindlist(lapply(lst,'[[',1)),'uni.tsv',sep='\t',na='NA')
fwrite(b,'regions.tsv',sep='\t',na='NA')

