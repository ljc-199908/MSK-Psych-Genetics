# Prepare a single harmonized common set; no fitting.
import csv,gzip,os,sys,json
from pathlib import Path
O=Path(__file__).resolve().parent;W=O.parents[1];mode=sys.argv[1]
assert mode in ("rounding_compatible","signedP")
with gzip.open(O/("JOINT15_"+mode+"_SNPS.tsv.gz"),"rt") as f: ids={r["SNP"] for r in csv.DictReader(f,delimiter="\t")}
a=W/"diagnostic_inputs/M1_global/structural_anchor/main"
paths={"KNEE":a/"KNEE.sumstats.gz","HIP":a/"HIP.sumstats.gz"}
for name in ["DISC","SPONDYLOSIS","RA","PSA","AS","OSTEOPOROSIS"]:paths[name]=O/(name+".candidate.tsv.gz")
paths.update({"MDD":W/"science_incremental_20261115_mdd_disease_v1/MDD_noUKBB.sumstats.gz","ADHD":W/"science_incremental_20261115_adhd_disease_v1/ADHD.sumstats.gz","SCZ":W/"science_incremental_20261115_scz_disease_v1/SCZ.sumstats.gz","BIP":W/"science_incremental_20261115_bip_disease_v1/BIP_noUKB.sumstats.gz","ANX":W/"science_incremental_20261115_anx_disease_v1/ANX.sumstats.gz","PTSD":O/"PTSD_casecontrol_EUR.signedPZ.tsv.gz","PAIN":W/"science_incremental_20261115_pain8_v1/PAIN8_working_scale.sumstats.gz"})
out=O/("joint15_inputs_"+mode);out.mkdir()
canonical={};stats={}
for name,path in paths.items():
 found={}
 with gzip.open(path,"rt") as f:
  for r in csv.DictReader(f,delimiter="\t"):
   snp=r["SNP"]
   if snp not in ids:continue
   assert snp not in found
   allele=(r["A1"],r["A2"])
   if snp not in canonical:canonical[snp]=allele
   assert canonical[snp]==allele,(name,snp,canonical[snp],allele)
   found[snp]=(snp,*allele,r["Z_signedP"] if name=="PTSD" else r["Z"],r["N"])
 assert len(found)==len(ids),(name,len(found),len(ids))
 with gzip.open(out/(name+".sumstats.gz"),"wt",newline="") as f:
  w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["SNP","A1","A2","Z","N"])
  for snp in sorted(ids):w.writerow(found[snp])
 stats[name]={"path":str(path),"n":len(found)}
(out/"INPUT_RECEIPT.json").write_text(json.dumps({"mode":mode,"common_n":len(ids),"traits":stats,"allele_identity":"PASS"},indent=2)+"\n")
