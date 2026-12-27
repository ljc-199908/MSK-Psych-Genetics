set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
H=../wave2/analyses
G=$H/g3_mainline_completion_20261202_v1
mkdir -p outcome
for t in $(tail -n+2 iv.tsv | cut -f1 | sort -u);do
 f="outcome/$t.tsv"
 if [ ! -s "$f" ];then
 gzip -dc "$H/global48/full_gwas/$t.full.tsv.gz" | LC_ALL=C awk -F '\t' 'NR==FNR {id[$2]=1;next} FNR==1||$1 in id {print $0}' iv.tsv - > "$f.part"
 mv "$f.part" "$f"
 fi
 wc -l "$f"
done
