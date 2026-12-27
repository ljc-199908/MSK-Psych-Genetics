args <- commandArgs(TRUE)
input <- normalizePath(args[1])
output <- args[2]
base <- args[3]
w <- args[4]
suppressPackageStartupMessages(library(GenomicSEM))
stopifnot(as.character(packageVersion("GenomicSEM"))=="0.0.5")
data.table::setDTthreads(1L)
meta <- jsonlite::fromJSON(file.path(input,"INPUTS.json"))
traits <- meta$traits
dir.create(output,showWarnings=FALSE)
setwd(output)
stopifnot(!file.exists("JOINT_FIT.rds"),length(traits)>2L,meta$SNPs>=200000L)
fit <- withCallingHandlers(
    GenomicSEM::ldsc(traits=file.path(input,paste0(traits,".sumstats.gz")),sample.prev=rep(NA_real_,length(traits)),
       population.prev=rep(NA_real_,length(traits)),ld=base,wld=w,trait.names=traits,n.blocks=200,
       stand=FALSE,chisq.max=Inf,ldsc.log="common_SNP_free_int"),
    warning=function(w){cat("WARNING_DETAIL ",conditionMessage(w),"\n",file=stderr(),sep="");invokeRestart("muffleWarning")})
stopifnot(identical(colnames(fit$S),as.character(traits)))
saveRDS(fit,"JOINT_FIT.rds")
for(k in c("S","V","I","N"))write.table(fit[[k]],paste0(k,".tsv"),sep="\t",quote=FALSE,col.names=NA)
writeLines(capture.output(sessionInfo()),"sessionInfo.txt")
