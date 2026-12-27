options(stringsAsFactors=FALSE)
root <- "./wave2/factor_inputs"
base <- "./references/public_inputs"
.libPaths(c(file.path(base,"R_LIBRARY"),.libPaths()))
suppressPackageStartupMessages(library(GenomicSEM))
stopifnot(as.character(packageVersion("GenomicSEM"))=="0.0.5")
data.table::setDTthreads(1)
traits <- c("MSK_MSKai","MSK_MSKbm","MSK_MSKdg","PSYCH_F2_SchizophreniaBipolar","PSYCH_F3_Neurodevelopmental","PSYCH_F4_Internalizing","PSYCH_F5_SubstanceUse")
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L || !args[1] %in% c("primary","qsnp_sensitivity")) stop("Specify primary or qsnp_sensitivity")
which <- args[1]
inputs <- file.path(root,"harmonized",paste0(which,"_",traits,".sumstats.gz"))
stopifnot(all(file.exists(inputs)),file.exists(file.path(root,"harmonized/qc/complete.json")))
out <- file.path(root,"results",paste0("ldsc_",which))
if(dir.exists(out)) stop("Existing output directory: preserve and inspect before rerun")
dir.create(out)
setwd(out)
# Input selection has already applied per-trait max(.001*max(N),80).
# Inf prevents any second, hidden sample-dependent exclusion; log reports counts.
fit <- GenomicSEM::ldsc(traits=inputs, sample.prev=rep(NA_real_,7), population.prev=rep(NA_real_,7),
 ld=file.path(base,"LD_REFERENCE/eur_w_ld_chr"), wld=file.path(base,"LD_REFERENCE/eur_w_ld_chr"),
 trait.names=traits,n.blocks=200,stand=FALSE,chisq.max=Inf,ldsc.log=which)
saveRDS(fit,"fit_raw.rds")
write.table(fit$S,"S.tsv",sep="\t",quote=FALSE,col.names=NA)
write.table(fit$V,"V.tsv",sep="\t",quote=FALSE,col.names=NA)
write.table(fit$I,"I.tsv",sep="\t",quote=FALSE,col.names=NA)
write.table(fit$N,"N.tsv",sep="\t",quote=FALSE,col.names=NA)
# Loop order j=1..7, k=j..7 = lower triangle column-major.
pairs <- do.call(rbind,lapply(seq_along(traits),function(j) data.frame(position=NA_integer_,i=j:7,j=j,trait_i=traits[j:7],trait_j=traits[j])))
pairs$position <- seq_len(nrow(pairs))
write.table(pairs,"V_ORDER.tsv",sep="\t",quote=FALSE,row.names=FALSE)
eig <- data.frame(matrix=c(rep("S",nrow(fit$S)),rep("V",nrow(fit$V))),
 value=c(eigen(fit$S,symmetric=TRUE,only.values=TRUE)$values,eigen(fit$V,symmetric=TRUE,only.values=TRUE)$values))
write.table(eig,"eigenvalues.tsv",sep="\t",quote=FALSE,row.names=FALSE)
if(all(is.finite(diag(fit$S))) && all(diag(fit$S)>0)) {
 ratio <- tcrossprod(1/sqrt(diag(fit$S)))
 S_Stand <- fit$S*ratio
 scaleO <- gdata::lowerTriangle(ratio,diag=TRUE)
 V_Stand <- fit$V*tcrossprod(scaleO)
 write.table(S_Stand,"S_Stand.tsv",sep="\t",quote=FALSE,col.names=NA)
 write.table(V_Stand,"V_Stand.tsv",sep="\t",quote=FALSE,col.names=NA)
} else writeLines("Standardized matrices not calculated: one or more h2 nonpositive/nonfinite.","standardization_unavailable.txt")
writeLines(capture.output(sessionInfo()),"sessionInfo.txt")
writeLines(c("No smoothing applied.","PGC N values are working scaling constants, not SNP Neff; do not interpret absolute h2 or liability.","V_Stand is the package's scaled V, not delta-method rg uncertainty.","Chi-square filtering precedes intersection; model chisq.max=Inf."),"NOTES.txt")
