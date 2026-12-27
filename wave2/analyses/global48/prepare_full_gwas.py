# Full autosomal biallelic source-preserving adapter; one source read per endpoint.
# Run only via broker after joint and one project slot are free.
import csv,gzip,math,sys,os,json,collections,re,time
from pathlib import Path
from scipy.special import ndtri_exp
O=Path(__file__).resolve().parent;W=O.parents[1];name=sys.argv[1]
D=O/"full_gwas";D.mkdir(exist_ok=True)
d={}
with (O/"INPUT_DICTIONARY.tsv").open() as f:
 for r in csv.DictReader(f,delimiter="\t"):d[r["trait"]]=r
lookup={"MDD":"MDD_noUKBB","BIP":"BIP_noUKB","PTSD":"PTSD_casecontrol_EUR"}
if name in lookup:name=lookup[name]
assert name in d,name
x=d[name];fg=name in ["KNEE_OA","HIP_OA","DISC","SPONDYLOSIS","RA","PSA","AS","OSTEOPOROSIS"]
raw={"MDD_noUKBB":"PGC_MDD_51487022/pgc-mdd2025_no23andMe-noUKBB_eur_v3-49-24-11.tsv.gz","ADHD":"PGC_ADHD_40036684/ADHD2022_iPSYCH_deCODE_PGC.meta.gz","SCZ":"PGC_SCZ_34517828/PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz","BIP_noUKB":"PGC_BIP_49760787/bip2024_eur_noUKB_no23andMe.gz","ANX":"PGC_ANXIETY_62089324/ANX_2026_daner_fullANX_v12_woUTAH_11022026.gz","PTSD_casecontrol_EUR":"PGC_PTSD_52065146/eur_ptsdcasecontrol_pcs_v4_aug3_2021.vcf.gz"}
src=Path(x["source"]) if fg else W/"pgc/data/raw"/raw[name]
out=D/(name+".full.tsv.gz");stage=D/(name+".stage.tsv.gz");excluded=D/(name+".excluded_rsid_conflicts.tsv.gz")
if out.exists() or stage.exists() or excluded.exists():raise RuntimeError("existing output protected")
validchr={str(i) for i in range(1,23)};bins=collections.defaultdict(list);comp=str.maketrans("ACGT","TGCA")
if fg:
 chain=W/"metadata/ucsc_hg38_to_hg19_chain_pilot_20261114_v20/hg38ToHg19.over.chain.gz"
 with gzip.open(chain,"rt") as f:
  for line in f:
   a=line.split()
   if not a:continue
   if a[0]=="chain":
    _,score,tc,ts,tstrand,t0,tend,qc,qs,qstrand,q0,qend,cid=a[:13];active=tc.startswith("chr") and tc[3:] in validchr;t=int(t0);q=int(q0);qs=int(qs)
    if active:assert tstrand=="+"
    continue
   n=int(a[0])
   if active:
    e=(t,t+n,qc,q,qs,qstrand)
    for b in range(t//100000,(t+n-1)//100000+1):bins[(tc,b)].append(e)
   t+=n;q+=n
   if len(a)==3:t+=int(a[1]);q+=int(a[2])
def project(ch,p):
 p=int(p)-1;hits=set()
 for s,e,qc,q,qs,strand in bins.get(("chr"+ch,p//100000),()):
  if s<=p<e:hits.add((qc[3:],(q+p-s if strand=="+" else qs-1-(q+p-s))+1,strand))
 return hits
def number(s):
 try:
  z=float(s);return z if math.isfinite(z) else None
 except (ValueError,TypeError):return None
def val(v):return "NA" if v is None else v
fields=["SNP","CHR37","BP37","A1","A2","BETA","SE","Z_BETA_SE","Z_SIGNED_P","P","FREQ","FREQ_KIND","INFO","N_TOTAL","N_EFF","N_CASE","N_CONTROL","N_SCOPE","N_DEFINITION","SOURCE_BUILD","SOURCE_CHR","SOURCE_POS","SOURCE_A1","SOURCE_A2","SOURCE_ID","LIFT_STRAND","RSID_STATUS","PZ_REASON","NTOT_VS_CASE_CONTROL"]
stats=collections.Counter();seen=set();dups=set();t0=time.time()
with gzip.open(src,"rt") as fi,gzip.open(stage,"wt",newline="") as fo:
 writer=csv.DictWriter(fo,fieldnames=fields,delimiter="\t",lineterminator="\n");writer.writeheader();head=None
 for line in fi:
  if line.startswith("##"):continue
  if head is None:
   tabbed=chr(9) in line; head=line.rstrip(chr(10)+chr(13)).split(chr(9)) if tabbed else line.split();head[0]=head[0].lstrip("#");idx={k:i for i,k in enumerate(head)};continue
  a=line.rstrip(chr(10)+chr(13)).split(chr(9)) if tabbed else line.split();stats["source_rows"]+=1
  if len(a)!=len(head):stats["malformed"]+=1;continue
  def get(k):return a[idx[k]]
  try:
   if fg:
    ch=get("chrom");bp=get("pos");sid=get("rsids");ea=get("alt").upper();nea=get("ref").upper();beta=number(get("beta"));se=number(get("sebeta"));p=number(get("pval"));freq=number(get("af_alt"));fk="cohort_alt";info=None;nc=float(x["cases"]);nu=float(x["controls"]);nt=nc+nu;ne=4*nc*nu/nt;nscope="ENDPOINT_COHORT_CONSTANT_NOT_SNP_N";ndef="4*Ncase*Ncontrol/(Ncase+Ncontrol)_WORKING";build="GRCh38"
   elif name=="MDD_noUKBB":
    ch=get("CHROM");bp=get("POS");sid=get("ID");ea=get("EA").upper();nea=get("NEA").upper();beta=number(get("BETA"));se=number(get("SE"));p=number(get("PVAL"));freq=number(get("FCON"));fk="control_frequency_source_allele_verify";info=number(get("IMPINFO"));nc=number(get("NCAS"));nu=number(get("NCON"));nt=nc+nu if nc is not None and nu is not None else None;ne=number(get("NEFF"));nscope="PER_VARIANT";ndef="SOURCE_NEFF";build="GRCh37"
   elif name=="SCZ":
    ch=get("CHROM");bp=get("POS");sid=get("ID");ea=get("A1").upper();nea=get("A2").upper();beta=number(get("BETA"));se=number(get("SE"));p=number(get("PVAL"));freq=number(get("FCON"));fk="control_frequency_source";info=number(get("IMPINFO"));nc=number(get("NCAS"));nu=number(get("NCON"));nt=nc+nu if nc is not None and nu is not None else None;ne=number(get("NEFF"));nscope="PER_VARIANT_TRIO_EQUIVALENT";ndef="SOURCE_NEFF";build="GRCh37"
   elif name=="PTSD_casecontrol_EUR":
    ch=get("CHROM");bp=get("POS");sid=get("ID");ea=get("A1").upper();nea=get("A2").upper();beta=number(get("BETA"));se=number(get("SE"));p=number(get("P"));freq=number(get("FREQ"));fk="effect_allele";info=None;nc=number(get("NCASE"));nu=number(get("NCON"));nt=number(get("NTOT"));ne=number(get("NEFF"));nscope="PER_VARIANT";ndef="SOURCE_NEFF";build="GRCh37"
   else:
    ch=get("CHR");bp=get("BP");sid=get("SNP");ea=get("A1").upper();nea=get("A2").upper();odds=number(get("OR"));beta=math.log(odds) if odds is not None and odds>0 else None;se=number(get("SE"));p=number(get("P"));info=number(get("INFO"));nc=number(get("Nca"));nu=number(get("Nco"));nt=nc+nu if nc is not None and nu is not None else None
    if name=="ADHD":freq=number(get("FRQ_U_186843"));fk="control_A1";ne=4*nc*nu/nt if nt and nc is not None and nu is not None else None;ndef="4*Ncase*Ncontrol/(Ncase+Ncontrol)"
    elif name=="BIP_noUKB":freq=number(get("HRC_FRQ_A1"));fk="HRC_reference_A1_NOT_COHORT";half=number(get("Neff_half"));ne=2*half if half is not None else None;ndef="2*cohort_summed_Neff_half_Ricopili"
    else:freq=number(get("FRQ_U_729602"));fk="control_A1";half=number(get("Neff_half"));ne=2*half if half is not None else None;ndef="2*cohort_summed_Neff_half"
    nscope="PER_VARIANT";build="GRCh37"
   if ch not in validchr or not bp.isdigit():stats["non_autosomal_or_bad_pos"]+=1;continue
   sidstatus="UNIQUE_RSID" if re.fullmatch(r"rs[0-9]+",sid) else "NO_SINGLE_RSID"
   if sidstatus=="UNIQUE_RSID":
    if sid in seen:dups.add(sid)
    else:seen.add(sid)
   else:stats["no_single_rsid"]+=1
   if len(ea)!=1 or len(nea)!=1 or ea not in "ACGT" or nea not in "ACGT" or ea==nea:stats["non_biallelic_snp"]+=1;continue
   if beta is None or se is None or se<=0 or p is None or not 0<=p<=1:stats["invalid_effect_se_or_p"]+=1;continue
   sch,sbp,sea,snea=ch,bp,ea,nea;strand="+"
   if fg:
    hit=project(ch,bp)
    if len(hit)!=1:stats["chain_unmapped_or_multihit"]+=1;continue
    ch,bp,strand=next(iter(hit))
    if ch not in validchr:stats["chain_non_autosomal"]+=1;continue
    if strand=="-":ea=ea.translate(comp);nea=nea.translate(comp);stats["reverse_strand"]+=1
   pz=-float(ndtri_exp(math.log(p)-math.log(2))) if 0<p<=1 and beta!=0 else None
   pz=math.copysign(pz,beta) if pz is not None else None
   reason="OK" if pz is not None else ("BETA_ROUNDED_ZERO" if beta==0 else "P_NOT_REVERSIBLE")
   ntcheck="NOT_AVAILABLE" if nt is None or nc is None or nu is None else ("MATCH_WITHIN_1" if abs(nt-nc-nu)<=1 else "MISMATCH_GT_1")
   record=dict(zip(fields,[sid,ch,bp,ea,nea,beta,se,beta/se,val(pz),p,val(freq),fk,val(info),val(nt),val(ne),val(nc),val(nu),nscope,ndef,build,sch,sbp,sea,snea,sid,strand,sidstatus,reason,ntcheck]))
   writer.writerow(record);stats["staged"]+=1
  except (ValueError,KeyError,OverflowError,ZeroDivisionError):stats["invalid_record"]+=1
  if stats["source_rows"]%2000000==0:print(name,"rows",stats["source_rows"],"staged",stats["staged"],"elapsed",int(time.time()-t0),flush=True)
stats["duplicate_rsid_ids"]=len(dups)
with gzip.open(stage,"rt") as fi,gzip.open(out,"wt",newline="") as fo,gzip.open(excluded,"wt",newline="") as fx:
 reader=csv.DictReader(fi,delimiter="\t");w=csv.DictWriter(fo,fieldnames=fields,delimiter="\t",lineterminator="\n");bad=csv.DictWriter(fx,fieldnames=fields+["EXCLUSION_REASON"],delimiter="\t",lineterminator="\n");w.writeheader();bad.writeheader()
 for r in reader:
  if r["SNP"] in dups:r["EXCLUSION_REASON"]="DUPLICATE_RSID_ALL_EXCLUDED";bad.writerow(r);stats["duplicate_rsid_rows_excluded"]+=1
  else:w.writerow(r);stats["retained"]+=1
# Delete only this task-created temporary spool after verifying its partition.
assert stats["staged"]==stats["retained"]+stats["duplicate_rsid_rows_excluded"]
stage.unlink()
(D/(name+".receipt.json")).write_text(json.dumps({"source":str(src),"stats":dict(stats),"elapsed_s":time.time()-t0,"cache_status":"SOURCE_HARMONIZED_NOT_METHOD_ADMITTED","source_alleles":"preserved","reference_fasta":"not checked","exclude_ledger":str(excluded),"stage_cleanup":"own temporary spool removed after row partition verification"},indent=2)+"\n")
print("COMPLETE",name,dict(stats),flush=True)
