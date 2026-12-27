from defs import *
import sys,json,gzip,io,tarfile,math,collections,time,csv
import numpy as np
T0=json.loads((D/'T0.json').read_text())
def ensure_time():
    if time.time()>=T0['compute_deadline']:raise TimeoutError('shared deadline')
t=sys.argv[1]; kind=sys.argv[2]
assert t in ALL and kind in ('ldsc','mrlap')
P=D/'inputs';P.mkdir(exist_ok=True)
HM3={}
for c in range(1,23):
    f=Path(str(WEIGHTS)+str(c)+'.l2.ldscore.gz')
    with gzip.open(f,'rt') as h:
        header=next(h).split(); si=header.index('SNP'); bi=header.index('BP') if 'BP'in header else None
        for l in h:
            x=l.split(); HM3[x[si]]=(c,int(x[bi]) if bi is not None else None)
with HM.open() as h:
    rd=csv.DictReader(h,delimiter='\t')
    alleles={r['SNP']:(r['A1'],r['A2']) for r in rd if r['SNP'] in HM3}
comp=str.maketrans('ACGT','TGCA')
def align(a,b,c,d):
    if (a,b) in ((c,d),(c.translate(comp),d.translate(comp))):return 1
    if (a,b) in ((d,c),(d.translate(comp),c.translate(comp))):return -1
    return 0
def lines(t):
    if t=='PAIN':
        with tarfile.open(PAIN,'r|gz') as st:
            for member in st:
                if not member.isfile() or not member.name.endswith('.tbl'):continue
                h=io.TextIOWrapper(st.extractfile(member))
                header=next(h).split()
                assert header[:4]==['MarkerName','Allele1','Allele2','Freq1'] and header[7:9]==['Weight','Zscore']
                for l in h: yield l.rstrip('\n').split('\t')
                return
        raise RuntimeError('PAIN source member not found')
    else:
        with gzip.open(R/f'global48/full_gwas/{t}.full.tsv.gz','rt') as h:
            header=next(h).split()
            assert header[:10]==['SNP','CHR37','BP37','A1','A2','BETA','SE','Z_BETA_SE','Z_SIGNED_P','P']
            for l in h: yield l.rstrip('\n').split('\t')
def numeric(v):
    try:return float(v)
    except (ValueError,TypeError):return np.nan
if kind=='mrlap':
    assert t in MSK+CPSY
    tag=sys.argv[3]
    ids=set()
    for k in (PILOT if tag=='pilot' else MSK+CPSY):
        discovery=P/f'{k}.discovery_ids.txt'
        if discovery.exists():ids.update(discovery.read_text().splitlines())
    prefix=P/f'{t}.{tag}.mrlap.tsv.gz'
else:
    prefix=P/f'{t}.sldsc.sumstats.gz'
if prefix.exists():sys.exit(0)
tmp=prefix.with_suffix('.part')
qc=collections.Counter(); seen={}; duplicates=set(); discover=set()
for k,x in enumerate(lines(t),1):
    if k%2500000==0:ensure_time()
    s=x[0]; in_hm=s in alleles
    if t=='PAIN':
        if not in_hm:continue
        a,b=x[1:3]; c,p=x[17:19]; f=numeric(x[3]); n=numeric(x[7]); z=numeric(x[8])
    else:
        c,p,a,b=x[1:5]
        if not in_hm and kind=='mrlap' and s not in ids:continue
        if not in_hm and kind=='ldsc' and t not in MSK+CPSY:continue
        f,info=numeric(x[10]),numeric(x[12])
        if np.isfinite(info) and info<.8:qc['low_info']+=1;continue
        z=numeric(x[8] if t=='PTSD_casecontrol_EUR' else x[7])
        n=numeric(x[14])
        if kind=='mrlap':
            cases,controls=numeric(x[15]),numeric(x[16])
            if not (np.isfinite(cases) and np.isfinite(controls) and cases>0 and controls>0):
                qc['missing_true_total_N']+=1;continue
            n=cases+controls
            old=numeric(x[13])
            if np.isfinite(old) and abs(old-n)>1:qc['reported_total_disagreement']+=1;continue
    if np.isfinite(f) and not .01<=f<=.99:qc['maf_lt_0.01']+=1;continue
    if any(len(i)!=1 or i not in 'ACGT' for i in (a,b)) or a==b or {a,b} in ({'A','T'},{'C','G'}):qc['non_snp_or_ambiguous']+=1;continue
    if not(np.isfinite(z) and np.isfinite(n) and n>0):
        qc['invalid_Z_N']+=1;continue
    try:c,p=int(c),int(p)
    except ValueError:qc['invalid_coordinate']+=1;continue
    if not(1<=c<=22 and p>0):continue
    if kind=='ldsc' and t in MSK+CPSY and abs(z)>=5.451310437845478:discover.add(s)
    if not in_hm and kind=='ldsc':continue
    if in_hm:
        cc,pp=HM3[s]
        if c!=cc or (pp is not None and p!=pp):
            if kind=='ldsc':qc['coordinate_mismatch']+=1;continue
            in_hm=False
        else:
            sgn=align(a,b,*alleles[s])
            if not sgn:
                if kind=='ldsc':qc['allele_mismatch']+=1;continue
                in_hm=False
            elif kind=='ldsc':a,b=alleles[s];z*=sgn
    if not in_hm and s not in (ids if kind=='mrlap' else set()):continue
    if s in seen: duplicates.add(s)
    seen[s]=(s,a,b,z,n,c,p)
for s in duplicates:seen.pop(s,None)
qc['duplicate_ids_removed']=len(duplicates)
if t in ('ADHD','ANX') and kind=='ldsc':
    cap={'ADHD':128213.79504642315,'ANX':373730.06}[t] if t=='ADHD' else max((x[4] for x in seen.values()),default=0)
    before=len(seen);seen={k:v for k,v in seen.items() if v[4]>=.70*cap};qc['lt70pct_n_eff']=before-len(seen)
qc['source_rows_read']=k
qc['output_rows']=len(seen)
qc['output_hm3']=sum(1 for s in seen if s in alleles)
if qc['output_hm3']<200000:raise ValueError(f'{t}: insufficient non-MHC HM3 support')
with gzip.open(tmp,'wt',compresslevel=3) as h:
    h.write('SNP\tA1\tA2\tZ\tN'+('\tCHR\tPOS' if kind=='mrlap' else '')+'\n')
    for r in seen.values():h.write('\t'.join(map(str,r if kind=='mrlap' else r[:5]))+'\n')
tmp.replace(prefix)
if kind=='ldsc' and t in MSK+CPSY:(P/f'{t}.discovery_ids.txt').write_text('\n'.join(sorted(discover))+'\n')
(prefix.with_suffix('.json')).write_text(json.dumps(dict(qc,trait=t,kind=kind,source=str(PAIN if t=='PAIN' else R/f'global48/full_gwas/{t}.full.tsv.gz')),indent=2)+'\n')
print(t,kind,qc,flush=True)

