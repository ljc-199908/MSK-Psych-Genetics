set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
H=../wave2/analyses
G=$H/g3_mainline_completion_20261202_v1
P="${PLINK_BIN:-plink}"
"$P" --version
mkdir -p clump logs
awk -F '\t' 'NR>1 && ($11=="KEPT" || $11=="LD_CLUMPED"){print $2}' "$G/MR_IV_MANIFEST.tsv" | sort -u > clump/rs
"$P" --bfile "$H/references/magma_official/g1000_eur/g1000_eur" --extract clump/rs --make-bed --keep-allele-order --threads 1 --memory 2800 --out clump/ref > logs/extract.log
for trait in $(cut -f1 "$G/MR_IV_MANIFEST.tsv" | tail -n+2 | sort -u); do
 awk -F '\t' -v t="$trait" 'BEGIN{print "SNP P"}$1==t && ($11=="KEPT" || $11=="LD_CLUMPED"){print $2,$9}' "$G/MR_IV_MANIFEST.tsv" > clump/$trait.in
 "$P" --bfile clump/ref --clump clump/$trait.in --clump-kb 10000 --clump-r2 0.001 --clump-p1 5e-8 --clump-p2 5e-8 --threads 1 --memory 1800 --out clump/$trait > logs/$trait.log
done
python3 - <<'PY'
import csv,glob,pathlib
p=pathlib.Path('clump')
with open('iv.tsv','w') as h:
 print('exposure','SNP',sep='\t',file=h)
 for f in sorted(p.glob('*.clumped')):
  for line in f.read_text().splitlines()[1:]:
   if line.strip():print(f.stem,line.split()[2],sep='\t',file=h)
PY
wc -l iv.tsv

