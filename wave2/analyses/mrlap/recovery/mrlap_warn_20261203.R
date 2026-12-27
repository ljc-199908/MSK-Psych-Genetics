args=commandArgs(TRUE)
x=args[1];y=args[2];tag=args[3];out=args[4];ld=args[5];hm=args[6]
suppressPackageStartupMessages(library(MRlap))
data.table::setDTthreads(1)
set.seed(20261202L)
fx=normalizePath(paste0("inputs/",x,".",tag,".mrlap.tsv.gz"))
fy=normalizePath(paste0("inputs/",y,".",tag,".mrlap.tsv.gz"))
setwd(out)
z=withCallingHandlers(MRlap(exposure=fx,exposure_name=x,outcome=fy,outcome_name=y,ld=ld,hm3=hm,
          MR_threshold=5e-8,MR_pruning_dist=500,MR_pruning_LD=0,MR_reverse=1e-3,
          save_logfiles=TRUE,verbose=TRUE),
    warning=function(w){
      cat("WARNING_DETAIL ",conditionMessage(w),"\n",file=stderr(),sep="")
      invokeRestart("muffleWarning")
    })
saveRDS(z,"FULL_FIT.rds")
a=z$MRcorrection
stopifnot(length(a$corrected_effect)==1,is.finite(a$corrected_effect),
  is.finite(a$corrected_effect_se),a$corrected_effect_se>0)
b=data.frame(exposure=x,outcome=y,status="ESTIMATED",instrument_n=a$m_IVs,
     observed=a$observed_effect,observed_se=a$observed_effect_se,observed_P=a$observed_effect_p,
     corrected=a$corrected_effect,corrected_se=a$corrected_effect_se,corrected_P=a$corrected_effect_p,
     difference_P=a$p_difference,int_cross=z$LDSC$int_crosstrait,int_cross_se=z$LDSC$int_crosstrait_se,
     h2_exposure=z$LDSC$h2_exp,scale="Observed binary-phenotype SD per observed SD")
b$corrected_lo=b$corrected-1.959964*b$corrected_se
b$corrected_hi=b$corrected+1.959964*b$corrected_se
b$observed_lo=b$observed-1.959964*b$observed_se
b$observed_hi=b$observed+1.959964*b$observed_se
write.table(b,"ESTIMATE.tsv",sep="\t",quote=FALSE,row.names=FALSE)

