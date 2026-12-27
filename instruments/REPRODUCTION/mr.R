library(data.table)
library(TwoSampleMR)
setDTthreads(1)
set.seed(20261202)
options(digits=17)
print(sessionInfo())
G="../wave2/analyses/g3_mainline_completion_20261202_v1"
ivs=fread("iv.tsv")
cand=fread(file.path(G,"MR_IV_MANIFEST.tsv"))
stopifnot(nrow(unique(ivs))==nrow(ivs),!anyDuplicated(cand,by=c("exposure","SNP")))
iv=merge(ivs,cand,by=c("exposure","SNP"))
stopifnot(nrow(iv)==nrow(ivs))
plan=fread(file.path(G,"MR_DIRECTION_UNIVERSE.tsv"))[state=="ADMITTED"]
stopifnot(nrow(plan)==80)
para=default_parameters();para$nboot=1000L
pairs=list(); align=list();loo=list()
for(i in 1:nrow(plan)){
 x=plan$exposure[i];y=plan$outcome[i]
 a=iv[exposure==x,.(SNP,exposure,id.exposure=exposure,chr=CHR37,pos=BP37,beta.exposure=beta,se.exposure=se,effect_allele.exposure=EA,other_allele.exposure=OA)]
 b=fread(paste0("outcome/",y,".tsv"),na.strings=c("NA",""))
 stopifnot(!anyDuplicated(b$SNP))
 b=b[is.finite(BETA)&BETA!=0&is.finite(SE)&SE>0&between(P,0,1)&(is.na(INFO)|INFO>=.8)&A1%in%c("A","C","G","T")&A2%in%c("A","C","G","T")&A1!=A2]
 b=b[match(b$SNP,a$SNP,nomatch=0)>0]
 b=b[CHR37==a$chr[match(SNP,a$SNP)]&BP37==a$pos[match(SNP,a$SNP)]]
 b=b[,.(SNP,outcome=y,id.outcome=y,beta.outcome=BETA,se.outcome=SE,effect_allele.outcome=A1,other_allele.outcome=A2)]
 a$eaf.exposure=NA_real_;b$eaf.outcome=NA_real_
 z=as.data.table(harmonise_data(as.data.frame(a),as.data.frame(b),action=3))
 z=z[mr_keep==TRUE]
 stopifnot(!anyDuplicated(z$SNP),nrow(z)>0)
 align[[i]]=z[,.(exposure,outcome,SNP,chr,pos,effect_allele.exposure,other_allele.exposure,beta.exposure,se.exposure,beta.outcome,se.outcome)]
 n=nrow(z)
 run=function(f,d=z) f(d$beta.exposure,d$beta.outcome,d$se.exposure,d$se.outcome,para)
 w=run(if(n==1)mr_wald_ratio else mr_ivw)
 row=data.table(exposure=x,outcome=y,n_exposure_iv=nrow(a),n=n,mean_F=mean((z$beta.exposure/z$se.exposure)^2),min_F=min((z$beta.exposure/z$se.exposure)^2),beta=w$b,se=w$se,P=w$pval,lo=w$b-qnorm(.975)*w$se,hi=w$b+qnorm(.975)*w$se,method=if(n==1)"WALD_NOME" else "IVW_MULTIPLICATIVE_RANDOM_EFFECTS")
 if(n>1)row[,c("Q_P","Q_estimate","Q_df"):=list(w$Q_pval,w$Q,w$Q_df)]
 if(n>=3){
  e=run(mr_egger_regression)
  m=run(mr_weighted_median)
  for(label in c("egger_intercept","egger_slope","median")){
   est=switch(label,egger_intercept=e$b_i,egger_slope=e$b,median=m$b)
   se1=switch(label,egger_intercept=e$se_i,egger_slope=e$se,median=m$se)
   p=switch(label,egger_intercept=e$pval_i,egger_slope=e$pval,median=m$pval)
   cv=if(label=="median")qnorm(.975) else qt(.975,n-2)
   row[,(paste0(label,c("_beta","_se","_P","_lo","_hi"))):=list(est,se1,p,est-cv*se1,est+cv*se1)]
  }
  v=rbindlist(lapply(1:n,function(k){
    u=run(mr_ivw,z[-k]);data.table(exposure=x,outcome=y,excluded_SNP=z$SNP[k],beta=u$b,se=u$se,P=u$pval)
  }))
  loo[[i]]=v
  idx=which.max(abs(v$beta-w$b))
  row[,c("loo_n","loo_min","loo_max","loo_most_influential_SNP","loo_max_abs_delta","loo_sign_flip","median_same_sign","egger_slope_same_sign"):=list(n,min(v$beta),max(v$beta),v$excluded_SNP[idx],abs(v$beta[idx]-w$b),any(sign(v$beta)!=sign(w$b)),sign(m$b)==sign(w$b),sign(e$b)==sign(w$b))]
 }
 pairs[[i]]=row
}
v=rbindlist(pairs,fill=TRUE)
v[,q_BH80:=p.adjust(P,"BH",n=80L)]
print(v[,.(n=.N,hits=sum(q_BH80<.05),hetero=sum(q_BH80<.05&Q_P<.05,na.rm=TRUE))])
stopifnot(all(is.finite(v$beta)),all(is.finite(v$P)))
fwrite(v,"mr.tsv",sep="\t",na="NA")
fwrite(rbindlist(align),"harmonized.tsv",sep="\t")
fwrite(rbindlist(loo),"loo.tsv",sep="\t")
