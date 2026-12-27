#!/usr/bin/env python3
"""Streaming, explicit allele/coordinate QC. Requires a broker allocation before running."""
import csv, gzip, io, json, math, os, sqlite3, sys, time, zipfile
from collections import Counter
from pathlib import Path

ROOT=Path(".")
W=ROOT/"wave2/factor_inputs"
REF=Path("./references/public_inputs/LD_REFERENCE/eur_w_ld_chr")
TRAITS=["MSK_MSKai","MSK_MSKbm","MSK_MSKdg","PSYCH_F2_SchizophreniaBipolar","PSYCH_F3_Neurodevelopmental","PSYCH_F4_Internalizing","PSYCH_F5_SubstanceUse"]
NS=[None,None,None,127202,84760,1637337,313395]
COMP=str.maketrans("ACGT","TGCA")
OUT=W/"harmonized"
QC=OUT/"qc"
def log(x):
 print(time.strftime("%Y-%m-%dT%H:%M:%S%z"),x,flush=True)
def atomic(path,obj):
 tmp=path.with_suffix(path.suffix+".tmp")
 tmp.write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")
 os.replace(tmp,path)
def num(v):
 try: return float(v)
 except (ValueError,TypeError): return float("nan")
def fval(x): return math.isfinite(x)
def loadref():
 hm={}
 with open(REF/"w_hm3.snplist") as f:
  for r in csv.DictReader(f,delimiter="\t"):
   s=r["SNP"]; a=r["A1"].upper(); b=r["A2"].upper()
   if s in hm: raise RuntimeError("duplicate HM3 SNP: "+s)
   hm[s]=(a,b)
 ref={}
 for ch in range(1,23):
  with gzip.open(REF/f"{ch}.l2.ldscore.gz","rt") as f:
   for r in csv.DictReader(f,delimiter="\t"):
    s=r["SNP"]
    if s in hm:
     if s in ref: raise RuntimeError("duplicate reference SNP: "+s)
     ref[s]=(int(r["CHR"]),int(r["BP"]),*hm[s])
 return ref
def open_source(t):
 files=list((ROOT/"data/raw"/t).glob("*.zip" if t.startswith("MSK_") else "*.tsv.gz"))
 if len(files)!=1: raise RuntimeError(f"expected one source for {t}: {files}")
 if t.startswith("MSK_"):
  z=zipfile.ZipFile(files[0]); members=[n for n in z.namelist() if n.lower().endswith(".txt") and not n.endswith("/")]
  if len(members)!=1 or len([x for x in z.infolist() if not x.is_dir()])!=1: raise RuntimeError("expected single ZIP member")
  return z,io.TextIOWrapper(z.open(members[0]),encoding="utf-8",newline="")
 return None,gzip.open(files[0],"rt",newline="")
def n_stats(n):
 if not n: return None
 total=sum(n.values())
 def q(frac):
  rank=(total-1)*frac; lo=math.floor(rank); hi=math.ceil(rank); a=b=None; run=0
  for value,count in sorted(n.items()):
   if a is None and run+count>lo: a=value
   if run+count>hi: b=value; break
   run+=count
  return a+(b-a)*(rank-lo)
 return {"n_finite":total,"min":min(n),"q01":q(.01),"q25":q(.25),"median":q(.5),"q75":q(.75),"q99":q(.99),"max":max(n),"unique_values":len(n)}
def scan(con,ref,t,working_n):
 c=Counter(); ns=Counter(); seen=set(); dup=set(); buf=[]
 cur=con.cursor(); owner,stream=open_source(t); is_msk=t.startswith("MSK_")
 needed={"SNP","CHR","BP","A1","A2","BETA","SE","P"} | ({"EAF","N"} if is_msk else {"MAF","Q_P"})
 with stream:
  rd=csv.DictReader(stream,delimiter="\t")
  if not needed.issubset(rd.fieldnames or []): raise RuntimeError(f"{t}: missing columns {needed-set(rd.fieldnames or [])}")
  for r in rd:
   c["raw_rows"]+=1
   if is_msk:
    n=num(r["N"])
    if fval(n): ns[n]+=1
   else: n=working_n
   s=r["SNP"]
   if s not in ref: c["excluded_not_reference"]+=1; continue
   if s in seen: dup.add(s)
   else: seen.add(s)
   ch,bp,a,b=ref[s]
   try: source_ch=int(r["CHR"]); source_bp=int(r["BP"])
   except (ValueError,TypeError): c["excluded_coordinate_invalid"]+=1; continue
   if source_ch!=ch or source_bp!=bp: c["excluded_coordinate_mismatch"]+=1; continue
   if ch==6 and 25000000<=bp<=34000000: c["excluded_mhc"]+=1; continue
   a1=r["A1"].upper(); a2=r["A2"].upper()
   if a1 not in "ACGT" or a2 not in "ACGT" or len(a1)!=1 or len(a2)!=1 or a1==a2 or {a1,a2} in ({"A","T"},{"C","G"}):
    c["excluded_invalid_or_palindromic_alleles"]+=1; continue
   if (a1,a2)==(a,b): mode="direct"; flip=False
   elif (a1,a2)==(b,a): mode="swapped"; flip=True
   elif (a1.translate(COMP),a2.translate(COMP))==(a,b): mode="complement"; flip=False
   elif (a1.translate(COMP),a2.translate(COMP))==(b,a): mode="complement_swapped"; flip=True
   else: c["excluded_allele_mismatch"]+=1; continue
   beta=num(r["BETA"]); se=num(r["SE"]); p=num(r["P"]); freq=num(r["EAF"] if is_msk else r["MAF"])
   if not fval(freq) or not 0<=freq<=1: c["excluded_invalid_frequency"]+=1; continue
   maf=min(freq,1-freq) if is_msk else freq
   if maf<.01 or maf>.5: c["excluded_maf"]+=1; continue
   if not fval(beta) or not fval(se) or se<=0 or not fval(n) or n<=0 or not fval(p) or p<0 or p>1:
    c["excluded_invalid_beta_se_n_p"]+=1; continue
   z=beta/se
   if not fval(z): c["excluded_nonfinite_z"]+=1; continue
   if flip: z=-z; beta=-beta
   qp=num(r.get("Q_P"))
   qp=qp if fval(qp) and 0<=qp<=1 else None
   if not is_msk and qp is None: c["sensitivity_missing_or_invalid_qp"]+=1
   c["accepted_before_duplicate"]+=1; c["alignment_"+mode]+=1
   buf.append((t,s,ch,bp,a,b,z,n,beta,se,maf,qp))
   if len(buf)>=10000: cur.executemany("INSERT INTO candidate VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",buf); buf=[]
  if buf: cur.executemany("INSERT INTO candidate VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",buf)
 if owner: owner.close()
 cur.executemany("INSERT INTO duplicates VALUES (?,?)",((t,s) for s in dup))
 con.commit()
 c["duplicate_reference_rsid_count"]=len(dup)
 c["excluded_duplicate_candidate_rows"]=cur.execute("SELECT count(*) FROM candidate c JOIN duplicates d ON c.trait=d.trait AND c.snp=d.snp WHERE c.trait=?",(t,)).fetchone()[0]
 cur.execute("DELETE FROM candidate WHERE trait=? AND snp IN (SELECT snp FROM duplicates WHERE trait=?)",(t,t)); con.commit()
 c["retained_unique"]=cur.execute("SELECT count(*) FROM candidate WHERE trait=?",(t,)).fetchone()[0]
 result={"trait":t,"counts":dict(c),"msk_full_scan_source_N_distribution":n_stats(ns) if is_msk else None,"pgc_working_scaling_N":working_n,"elapsed_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())}
 atomic(QC/(t+".json"),result); log(t+" complete "+str(c["retained_unique"]))
def emit(con,name,condition):
 cur=con.cursor()
 cur.execute("DROP TABLE IF EXISTS support")
 cur.execute("CREATE TABLE support AS SELECT snp FROM candidate WHERE "+condition+" GROUP BY snp HAVING count(*)=7")
 cur.execute("CREATE UNIQUE INDEX support_idx ON support(snp)")
 count=cur.execute("SELECT count(*) FROM support").fetchone()[0]
 if not count: raise RuntimeError("empty common support: "+name)
 for t in TRAITS:
  cp=OUT/(name+"_"+t+".canonical.tsv.gz"); sp=OUT/(name+"_"+t+".sumstats.gz")
  with gzip.open(cp,"wt",newline="") as cf,gzip.open(sp,"wt",newline="") as sf:
   cw=csv.writer(cf,delimiter="\t",lineterminator="\n"); sw=csv.writer(sf,delimiter="\t",lineterminator="\n")
   cw.writerow(["SNP","CHR","BP","A1","A2","Z","N","BETA","SE","MAF","Q_P"])
   sw.writerow(["SNP","A1","A2","Z","N"])
   for row in cur.execute("SELECT c.snp,c.chr,c.bp,c.a1,c.a2,c.z,c.n,c.beta,c.se,c.maf,c.qp FROM candidate c JOIN support s ON c.snp=s.snp WHERE c.trait=? ORDER BY c.chr,c.bp,c.snp",(t,)):
    cw.writerow([x if x is not None else "NA" for x in row]); sw.writerow([row[i] for i in (0,3,4,5,6)])
  log(name+" emitted "+t)
 return count
def main():
 OUT.mkdir(exist_ok=True); QC.mkdir(exist_ok=True)
 db=OUT/"harmonization_work.sqlite"
 if db.exists() or (QC/"complete.json").exists(): raise RuntimeError("Existing run detected; preserve and inspect before rerun")
 ref=loadref(); log("reference loaded "+str(len(ref)))
 con=sqlite3.connect(db)
 con.execute("PRAGMA temp_store=FILE")
 con.execute("CREATE TABLE candidate (trait TEXT,snp TEXT,chr INTEGER,bp INTEGER,a1 TEXT,a2 TEXT,z REAL,n REAL,beta REAL,se REAL,maf REAL,qp REAL)")
 con.execute("CREATE TABLE duplicates (trait TEXT,snp TEXT)")
 con.execute("CREATE INDEX dup_idx ON duplicates(trait,snp)")
 for t,n in zip(TRAITS,NS): scan(con,ref,t,n)
 con.execute("CREATE INDEX candidate_snp ON candidate(snp)")
 con.execute("CREATE INDEX candidate_trait_snp ON candidate(trait,snp)")
 con.commit()
 # Preserve complete harmonized trait-specific sets before LDSC-only chi-square selection.
 thresholds={}
 for t in TRAITS:
  cur=con.cursor()
  cp=OUT/("full_"+t+".canonical.tsv.gz")
  with gzip.open(cp,"wt",newline="") as cf:
   cw=csv.writer(cf,delimiter="\t",lineterminator="\n")
   cw.writerow(["SNP","CHR","BP","A1","A2","Z","N","BETA","SE","MAF","Q_P"])
   for row in cur.execute("SELECT snp,chr,bp,a1,a2,z,n,beta,se,maf,qp FROM candidate WHERE trait=? ORDER BY chr,bp,snp",(t,)):
    cw.writerow([x if x is not None else "NA" for x in row])
  maxn=cur.execute("SELECT max(n) FROM candidate WHERE trait=?",(t,)).fetchone()[0]
  if maxn is None: raise RuntimeError("No valid rows for "+t)
  threshold=max(.001*maxn,80)
  excluded=cur.execute("SELECT count(*) FROM candidate WHERE trait=? AND z*z>?",(t,threshold)).fetchone()[0]
  thresholds[t]={"max_N_full_QC":maxn,"chisq_threshold":threshold,"excluded_over_threshold":excluded}
  log("full output "+t+" chi2 threshold "+str(threshold))
 con.execute("CREATE TABLE thresholds (trait TEXT PRIMARY KEY, threshold REAL)")
 con.executemany("INSERT INTO thresholds VALUES (?,?)",[(t,thresholds[t]["chisq_threshold"]) for t in TRAITS])
 con.commit()
 passing="z*z <= (SELECT threshold FROM thresholds WHERE thresholds.trait=candidate.trait)"
 primary=emit(con,"primary",passing)
 sensitivity=emit(con,"qsnp_sensitivity",passing+" AND (trait LIKE 'MSK_%' OR (qp IS NOT NULL AND qp>=5e-8))")
 atomic(QC/"complete.json",{"traits":TRAITS,"reference_eligible_snps":len(ref),"primary_common_support":primary,"qsnp_common_support":sensitivity,"chisq_thresholds":thresholds,"qsnp_unknown_excluded":True,"pgc_N":"working scaling only, not SNP Neff or absolute h2","mhc":"GRCh37 chr6:25000000-34000000 inclusive","note":"Trait-specific chi-square filter applied before common intersection. Model uses chisq.max=Inf to avoid an unrecorded second filter."})
 con.close(); log("complete")
if __name__=="__main__": main()
