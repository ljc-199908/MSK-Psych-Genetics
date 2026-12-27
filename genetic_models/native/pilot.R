suppressPackageStartupMessages(library(GenomicSEM))
data.table::setDTthreads(1)
options(warn=1,digits=15)
f=readRDS(file.path(Sys.getenv('G'),'results/construct/JOINT_FIT.rds'))
print(colnames(f$S));print(dim(f$V));print(f$I);print(f$N)
stopifnot(identical(colnames(f$S),c("MSKai","MSKbm","MSKdg","F2","F3","F4","F5","MIXED","MCP")),identical(dim(f$V),c(45L,45L)))
model='MSKdg ~~ x*MSKdg + xy*F4 + xa*MIXED + xb*MCP
F4 ~~ y*F4 + ya*MIXED + yb*MCP
MIXED ~~ a*MIXED + ab*MCP
MCP ~~ b*MCP
raw := xy/sqrt(x*y)
mixed := (xy-xa*ya/a)/sqrt((x-xa^2/a)*(y-ya^2/a))
mcp := (xy-xb*yb/b)/sqrt((x-xb^2/b)*(y-yb^2/b))
change := mcp-mixed'
r=GenomicSEM::usermodel(f,estimation='DWLS',model=model,CFIcalc=FALSE,fix_resid=FALSE)
print(r);saveRDS(r,'pilot.rds')
write.table(r$results,'pilot.tsv',sep='\t',quote=FALSE,row.names=FALSE)
print(sessionInfo())
