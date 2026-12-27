set -eu
cd "$D"
mkdir tau;cd tau
L=./references/ldsc_finish_20260912/assets
export PYTHONDONTWRITEBYTECODE=1
"$L/venv/bin/python" -u ../tau.py > output.log 2>&1
Rscript - <<'RS'
library(data.table);setDTthreads(1)
x=rbindlist(lapply(list.files(pattern='[.]tsv$'),fread))
stopifnot(nrow(x)==84,!anyDuplicated(x,by=c('trait','annotation')))
x[,BH84:=stats::p.adjust(p_positive,'BH',n=84)]
fwrite(x,'../cortex84.tsv',sep='\t',na='NA')
RS
