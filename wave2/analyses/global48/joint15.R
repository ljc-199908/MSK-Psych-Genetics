options(stringsAsFactors=FALSE)
O <- "./wave2/analyses/global48"
base <- "./references/public_inputs"
.libPaths(c(file.path(base,"R_LIBRARY"),.libPaths()))
suppressPackageStartupMessages(library(GenomicSEM));stopifnot(as.character(packageVersion("GenomicSEM"))=="0.0.5");data.table::setDTthreads(1)
mode<-commandArgs(TRUE)[1];stopifnot(mode %in% c("rounding_compatible","signedP"))
traits<-c("KNEE","HIP","DISC","SPONDYLOSIS","RA","PSA","AS","OSTEOPOROSIS","MDD","ADHD","SCZ","BIP","ANX","PTSD","PAIN")
inputs<-file.path(O,paste0("joint15_inputs_",mode),paste0(traits,".sumstats.gz"))
out<-file.path(O,paste0("joint15_results_",mode));stopifnot(all(file.exists(inputs)),!dir.exists(out));dir.create(out);setwd(out)
fit<-GenomicSEM::ldsc(traits=inputs,sample.prev=rep(NA_real_,15),population.prev=rep(NA_real_,15),ld=file.path(base,"LD_REFERENCE/eur_w_ld_chr"),wld=file.path(base,"LD_REFERENCE/eur_w_ld_chr"),trait.names=traits,n.blocks=200,stand=FALSE,chisq.max=Inf,ldsc.log=paste0("joint15_",mode))
saveRDS(fit,"fit_raw.rds")
for(k in c("S","V","I","N"))write.table(fit[[k]],paste0(k,".tsv"),sep="\t",quote=FALSE,col.names=NA)
writeLines(capture.output(sessionInfo()),"sessionInfo.txt")
cat("JOINT15_FINISHED\n")
