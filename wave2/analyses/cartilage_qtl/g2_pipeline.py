#!/usr/bin/env python3
"""Finite G2 batch: frozen nominations -> regional inputs -> pairwise ABF.

No downloads, upstream changes, scientific threshold tuning, or fit restarts.
All nominal variants/genes within the prespecified fixed windows are screened.
"""
import argparse
import bisect
import csv
import gzip
import hashlib
import io
import json
import math
import os
import signal
import subprocess
import sys
import time
import traceback
import zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

P = Path('.')
ROOT = P/'wave2/analyses'
D = Path(__file__).resolve().parent
WORK = D/'work'
FACTORS = {'MSKai':87689,'MSKbm':815643,'MSKdg':1131013,'F2':127202,'F3':84760,'F4':1637337,'F5':313395}
DIAG = ['KNEE_OA','HIP_OA','DISC','SPONDYLOSIS','RA','PSA','AS','OSTEOPOROSIS','MDD_noUKBB','ADHD','SCZ','ANX','PTSD_casecontrol_EUR']
QTL_ZIP = P/'wave2/qtl_candidates/data/raw/southam_lowgrade_2021/Southam_FunGen_eQTL_LowGradeCartilage.FastQTL_perm_nom_info.ForMSK-KP_16Jan2021.zip'
QTL_MEMBER = 'FunGen_eQTL_LowGradeCartilage.FastQTL_perm_nom_info.ForMSK-KP_16Jan2021.txt.gz'
QTL_EXPECTED_ROWS = 47513080
MISSING = {'','NA','NAN','N/A','.','NULL','NONE'}
GWAS_FIELDS = ['trait','variant','beta','se','p','maf','N','N_case','N_control']
QTL_FIELDS = ['gene','variant','beta','se','p','maf']
START = time.monotonic()
LAST_STATUS = 0.0


def now():
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path, data):
    path = Path(path)
    tmp = path.with_name(path.name+'.tmp.'+str(os.getpid()))
    with tmp.open('w') as h:
        json.dump(data,h,ensure_ascii=False,indent=2,allow_nan=False)
        h.write('\n')
        h.flush()
        os.fsync(h.fileno())
    os.replace(tmp,path)


def identity(pid=None):
    pid = pid or os.getpid()
    s = Path('/proc')/str(pid)/'stat'
    f = s.read_text().rsplit(')',1)[1].split()
    return {'pid':pid,'start_ticks':int(f[19]),'state':f[0]}


def status(stage, force=False, **kw):
    global LAST_STATUS
    t = time.monotonic()
    if not force and t-LAST_STATUS < 30:
        return
    v = {'at_utc':now(),'stage':stage,'elapsed_seconds':round(t-START,2),
         'worker':identity(),'scope':'G2_BATCH1_CARTILAGE_PAIRWISE_ABF_SCREEN',**kw}
    atomic_json(D/'status.json',v)
    print(json.dumps(v,ensure_ascii=False),flush=True)
    LAST_STATUS=t


def table(path):
    with Path(path).open(newline='') as h:
        return list(csv.DictReader(h,delimiter='\t'))


def write_table(path, fields, records):
    with Path(path).open('x',newline='') as h:
        w=csv.DictWriter(h,fieldnames=fields,delimiter='\t',lineterminator='\n',extrasaction='ignore')
        w.writeheader();w.writerows(records)


def source_identity(path):
    s=Path(path).stat()
    return {'path':str(path),'bytes':s.st_size,'mtime_ns':s.st_mtime_ns,'inode':s.st_ino,'device':s.st_dev}


def require_unchanged(before):
    if source_identity(before['path']) != before:
        raise RuntimeError('Source identity changed while streaming: '+before['path'])


def number(x):
    try:
        n=float(x)
        return n if math.isfinite(n) else None
    except (ValueError,TypeError):
        return None


def canonical(ch,pos,effect,other,beta):
    a,b=effect.upper(),other.upper()
    if len(a)!=1 or len(b)!=1 or a not in 'ACGT' or b not in 'ACGT' or a==b:
        return None
    if a+b in ('AT','TA','CG','GC'):
        return None
    low,high=sorted((a,b))
    return f'{ch}:{pos}:{low}:{high}', beta if a==low else -beta


class Regions:
    def __init__(self, rows):
        self.rows=rows; self.by_ch=defaultdict(list)
        for x in rows:
            self.by_ch[int(x['CHR37'])].append((int(x['START37']),int(x['STOP37']),x['LOC']))
        self.starts={}
        for ch, rr in self.by_ch.items():
            rr.sort()
            if any(rr[i][1]>=rr[i+1][0] for i in range(len(rr)-1)):
                raise ValueError('Overlapping fixed region boundaries')
            self.starts[ch]=[a for a,b,c in rr]
    def at(self,ch,pos):
        starts=self.starts.get(ch)
        if starts is None:
            return None
        i=bisect.bisect_right(starts,pos)-1
        if i>=0 and pos<=self.by_ch[ch][i][1]:
            return self.by_ch[ch][i][2]
        return None


def region_dir(loc):
    return WORK/'regions'/f'{int(loc):06d}'


def build_universe():
    from g2_region_inventory_helper import build
    index=D/'region_index'
    if not index.exists():
        build(ROOT,index)
    receipt=json.loads((index/'RUN_RECEIPT.json').read_text())
    if (receipt['union'],receipt['nominations'])!=(216,377):
        raise ValueError('Frozen region universe differs from reviewed inputs')
    universe=table(index/'REGION_UNIVERSE.tsv')
    noms=table(index/'REGION_NOMINATIONS.tsv')
    wanted=defaultdict(set);bynom=defaultdict(list)
    for n in noms:
        a,b=n['pair'].rsplit('_',1) if n['layer']=='factor12' else n['pair'].split('|')
        if a not in FACTORS and a not in DIAG:
            raise ValueError('Unrecognized trait: '+a)
        if b not in FACTORS and b not in DIAG:
            raise ValueError('Unrecognized trait: '+b)
        loc=n['LOC']
        wanted[a].add(loc);wanted[b].add(loc)
        bynom[loc].append({'region_id':loc,'layer':n['layer'],'trait1':a,'trait2':b,'nomination':n['nomination']})
    wanted['PAIN']={r['LOC'] for r in universe}
    WORK.mkdir(exist_ok=True)
    (WORK/'regions').mkdir(exist_ok=True)
    for x in universe:
        rd=region_dir(x['LOC']);rd.mkdir(exist_ok=True)
        nf=rd/'nominations.tsv'
        if not nf.exists():
            write_table(nf,['region_id','layer','trait1','trait2','nomination'],bynom[x['LOC']])
        atomic_json(rd/'REGION.json',dict(x,region_id=x['LOC'],coordinate_system='GRCh37_1based_inclusive'))
    meta=[]
    for t,n in FACTORS.items():
        meta.append({'trait':t,'type':'quant','working_N':n,'N_semantics':'EXPLORATORY_FACTOR_WORKING_SCALE; participant N not validated'})
    meta.append({'trait':'PAIN','type':'quant','working_N':'','N_semantics':'PER_SNP_METAL_WEIGHT_NOT_VALIDATED_PARTICIPANT_N; input cache only; no pain-conditioned SNP model in this batch'})
    for t in DIAG:
        meta.append({'trait':t,'type':'cc','working_N':'','N_semantics':'SOURCE_CANONICAL_CASE_CONTROL_COUNTS_OR_EFFECTIVE_EQUIVALENTS; preserve per-SNP N'})
    if not (WORK/'trait_metadata.tsv').exists():
        write_table(WORK/'trait_metadata.tsv',['trait','type','working_N','N_semantics'],meta)
    return Regions(universe),wanted


def region_writers(regions,name,fields):
    handles={};writers={}
    for x in regions.rows:
        loc=x['LOC']
        h=gzip.open(region_dir(loc)/(name+'.partial'),'wt',compresslevel=1,newline='')
        w=csv.writer(h,delimiter='\t',lineterminator='\n');w.writerow(fields)
        handles[loc]=h;writers[loc]=w
    return handles,writers


def close_partition(handles,regions,name,success):
    for h in handles.values():h.close()
    if success:
        for x in regions.rows:
            rd=region_dir(x['LOC']);os.replace(rd/(name+'.partial'),rd/name)


def extract_qtl(regions):
    done=D/'QTL_EXTRACTION.json'
    if done.exists():
        r=json.loads(done.read_text());require_unchanged(r['source']);return r
    src=source_identity(QTL_ZIP)
    c=Counter();counts=Counter();start=time.monotonic()
    handles,writers=region_writers(regions,'qtl.tsv.gz',QTL_FIELDS)
    success=False
    try:
        with zipfile.ZipFile(QTL_ZIP) as archive:
            with archive.open(QTL_MEMBER) as raw, gzip.GzipFile(fileobj=raw) as gz, io.TextIOWrapper(gz) as h:
                header=h.readline().rstrip('\r\n').split('\t');ix={k:header.index(k) for k in ['genotype_id','phenotype_id','pval','slope','slope_se','REF','ALT','INFO']}
                for line in h:
                    c['scanned']+=1
                    if c['scanned']%100000==0:
                        elapsed=time.monotonic()-start
                        eta=elapsed*(QTL_EXPECTED_ROWS/c['scanned']-1)
                        status('EXTRACT_QTL',scanned=c['scanned'],expected_rows=QTL_EXPECTED_ROWS,kept=c['kept'],scan_remaining_seconds=round(max(0,eta)),estimate_scope='QTL scan only; excludes GWAS and ABF')
                    a=line.rstrip('\r\n').split('\t')
                    if len(a)!=len(header):
                        raise ValueError('QTL row width differs from header at row '+str(c['scanned']))
                    try:
                        chs,poss=a[ix['genotype_id']].split(':')[:2]
                        ch=int(chs.removeprefix('chr'));pos=int(poss)
                    except (ValueError,IndexError):
                        c['invalid_coordinate']+=1;continue
                    loc=regions.at(ch,pos)
                    if loc is None:continue
                    c['in_regions']+=1
                    b,se,p=[number(a[ix[k]]) for k in ['slope','slope_se','pval']]
                    if b is None or se is None or se<=0 or p is None or not 0<=p<=1:
                        c['invalid_statistics']+=1;continue
                    key=canonical(ch,pos,a[ix['ALT']],a[ix['REF']],b)
                    if key is None:c['allele_or_palindromic_excluded']+=1;continue
                    info=dict(v.split('=',1) for v in a[ix['INFO']].split(';') if '=' in v)
                    maf=number(info.get('MAF'));quality=number(info.get('R2'))
                    if maf is None or not .01<=maf<=.5:c['MAF_excluded']+=1;continue
                    if quality is None or not .8<=quality<=1:c['R2_excluded']+=1;continue
                    writers[loc].writerow([a[ix['phenotype_id']],key[0],key[1],se,p,maf])
                    counts[loc]+=1;c['kept']+=1
        if c['scanned']!=QTL_EXPECTED_ROWS:
            raise ValueError('Unexpected complete nominal QTL row count')
        require_unchanged(src);success=True
    finally:
        close_partition(handles,regions,'qtl.tsv.gz',success)
    r={'status':'COMPLETE','at_utc':now(),'source':src,'member':QTL_MEMBER,'counters':dict(c),
       'per_region_rows':dict(counts),'seconds':time.monotonic()-start,'N':87,'effect_allele':'ALT',
       'frequency':'INFO.MAF per nominal variant; PERM_maf not used','qtl_gene_or_p_selection':False,
       'QC':'biallelic non-palindromic ACGT; MAF>=0.01; R2>=0.8; finite beta/SE/P; SE>0',
       'duplicate_policy':'drop all duplicated gene+canonical variant keys in downstream R; recorded per model'}
    atomic_json(done,r);status('QTL_EXTRACTED',force=True,counters=dict(c));return r


def extract_gwas(regions,wanted):
    done=D/'GWAS_EXTRACTION.json'
    if done.exists():
        r=json.loads(done.read_text())
        for s in r['sources']:require_unchanged(s['identity'])
        return r
    sources=[]
    for t in list(FACTORS)+['PAIN']:
        sources.append((t,ROOT/'functional_cell/whole_gwas'/f'{t}.pval','factor'))
    for t in DIAG:
        if wanted.get(t):sources.append((t,ROOT/'global48/full_gwas'/f'{t}.full.tsv.gz','diagnosis'))
    handles,writers=region_writers(regions,'gwas.tsv.gz',GWAS_FIELDS)
    records=[];success=False;start=time.monotonic()
    try:
        for source_no,(trait,path,kind) in enumerate(sources,1):
            src=source_identity(path);c=Counter();counts=Counter();beg=time.monotonic()
            opener=gzip.open if path.suffix=='.gz' else open
            with opener(path,'rt') as h:
                header=h.readline().rstrip('\r\n').split('\t');idx={x:i for i,x in enumerate(header)}
                names=(['CHR','BP','A1','A2','SOURCE_BETA','SOURCE_SE','P','SOURCE_AF','N'] if kind=='factor'
                       else ['CHR37','BP37','A1','A2','BETA','SE','P','FREQ','N_TOTAL','N_CASE','N_CONTROL','INFO'])
                col={k:idx[k] for k in names}
                chrcol,poscol=(col['CHR'],col['BP']) if kind=='factor' else (col['CHR37'],col['BP37'])
                allow=wanted[trait]
                for line in h:
                    c['scanned']+=1
                    if c['scanned']%200000==0:
                        status('EXTRACT_GWAS',trait=trait,source_no=source_no,sources_total=len(sources),scanned=c['scanned'],kept=c['kept'])
                    a=line.rstrip('\r\n').split('\t')
                    if len(a)!=len(header):
                        raise ValueError('GWAS row width differs from header: '+trait+' row '+str(c['scanned']))
                    try:ch=int(a[chrcol]);pos=int(a[poscol])
                    except (ValueError,IndexError):c['invalid_coordinate']+=1;continue
                    loc=regions.at(ch,pos)
                    if loc not in allow:continue
                    c['in_nominated_regions']+=1
                    if kind=='factor':
                        b,se,p,af=[number(a[col[k]]) for k in ['SOURCE_BETA','SOURCE_SE','P','SOURCE_AF']]
                    else:
                        b,se,p,af=[number(a[col[k]]) for k in ['BETA','SE','P','FREQ']]
                    if b is None or se is None or se<=0 or p is None or not 0<=p<=1:
                        c['invalid_statistics']+=1;continue
                    if af is None or not 0<af<1:c['invalid_frequency']+=1;continue
                    maf=min(af,1-af)
                    if maf<.01:c['MAF_excluded']+=1;continue
                    key=canonical(ch,pos,a[col['A1']],a[col['A2']],b)
                    if key is None:c['allele_or_palindromic_excluded']+=1;continue
                    if kind=='diagnosis':
                        info=a[col['INFO']].strip()
                        if info.upper() in MISSING:c['INFO_missing_accepted']+=1
                        else:
                            quality=number(info)
                            if quality is None or not 0<=quality<=1:c['INFO_invalid_excluded']+=1;continue
                            if quality<.8:c['INFO_low_excluded']+=1;continue
                        n,ncase,nctrl=[number(a[col[k]]) for k in ['N_TOTAL','N_CASE','N_CONTROL']]
                        if ncase is None or nctrl is None or ncase<=0 or nctrl<=0:
                            c['invalid_case_control_N']+=1;continue
                        if n is None or n<=0:n=ncase+nctrl;c['N_total_from_cases_controls']+=1
                    else:
                        n=number(a[col['N']]);ncase=nctrl=None
                        if n is None or n<=0:c['invalid_working_N']+=1;continue
                    writers[loc].writerow([trait,key[0],key[1],se,p,maf,n,ncase if ncase is not None else '',nctrl if nctrl is not None else ''])
                    c['kept']+=1;counts[loc]+=1
            require_unchanged(src)
            if c['kept']==0:
                raise ValueError('No qualified variants retained for nominated trait '+trait+'; inspect parsing and coverage before continuing')
            records.append({'trait':trait,'kind':kind,'identity':src,'counters':dict(c),'per_region_rows':dict(counts),'seconds':time.monotonic()-beg})
            atomic_json(D/'GWAS_EXTRACTION_PROGRESS.json',{'at_utc':now(),'completed_sources':records,'planned_sources':len(sources)})
            status('GWAS_SOURCE_EXTRACTED',force=True,trait=trait,source_no=source_no,sources_total=len(sources),counters=dict(c))
        success=True
    finally:
        close_partition(handles,regions,'gwas.tsv.gz',success)
    r={'status':'COMPLETE','at_utc':now(),'sources':records,'seconds':time.monotonic()-start,
       'QC':'MAF>=.01; diagnostic INFO>=.8 when provided, missing accepted counted; biallelic non-palindromic; finite beta/SE/P; SE>0',
       'method_admission':'beta/SE ABF uses valid source beta/SE; PTSD signed-PZ availability not required; no MiXeR N-half-median rule',
       'coordinates':'canonical GRCh37; SOURCE_BUILD not used for a second liftover',
       'pain_input_role':'regional source cache only; not a pain-conditioned SNP analysis',
       'duplicate_policy':'drop all duplicated trait+canonical variant keys in downstream R'}
    atomic_json(done,r);return r


def run_regions(regions):
    outputs=[];start=time.monotonic();failures=[]
    for i,x in enumerate(regions.rows,1):
        rd=region_dir(x['LOC']);complete=rd/'COMPLETE.json'
        if complete.exists() and (rd/'RESULTS.tsv').exists():
            outputs.append(rd/'RESULTS.tsv');continue
        status('ABF_REGION',force=True,region=x['LOC'],region_no=i,regions_total=len(regions.rows),completed_regions=len(outputs))
        with (rd/'R.log').open('ab') as log:
            child=subprocess.Popen(['Rscript',str(D/'g2_coloc_region.R'),str(rd)],stdout=log,stderr=subprocess.STDOUT)
            cid=identity(child.pid)
            atomic_json(D/'ACTIVE_R.json',{'at_utc':now(),**cid,'region_id':x['LOC'],'command':['Rscript',str(D/'g2_coloc_region.R'),str(rd)]})
            while child.poll() is None:
                try:child.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    status('ABF_REGION',region=x['LOC'],region_no=i,regions_total=len(regions.rows),R_identity=cid,completed_regions=len(outputs))
            rc=child.returncode
        atomic_json(rd/'R_EXIT.json',{'at_utc':now(),'identity':cid,'exit_code':rc,'not_scientific_success_by_exit_alone':True})
        if rc!=0 or not complete.exists() or not (rd/'RESULTS.tsv').exists():
            failures.append({'region_id':x['LOC'],'returncode':rc,'reason':'REGION_PROGRAM_OR_OUTPUT_FAILURE'})
        else:outputs.append(rd/'RESULTS.tsv')
        atomic_json(D/'REGION_PROGRESS.json',{'at_utc':now(),'finished_regions':i,'usable_region_tables':len(outputs),'failures':failures})
    header=None;rows=0
    with (D/'ALL_PAIRWISE_RESULTS.tsv.partial').open('w') as out:
        for path in outputs:
            with path.open() as h:
                line=h.readline()
                if header is None:header=line;out.write(line)
                elif line!=header:raise ValueError('Region result schema mismatch')
                for line in h:out.write(line);rows+=1
    os.replace(D/'ALL_PAIRWISE_RESULTS.tsv.partial',D/'ALL_PAIRWISE_RESULTS.tsv')
    return {'region_tables':len(outputs),'regions_requested':len(regions.rows),'result_rows':rows,'region_failures':failures,'seconds':time.monotonic()-start}


def run():
    import fcntl
    lock=(D/'pipeline.lock').open('a+')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if (D/'receipt.json').exists():
        raise FileExistsError('Terminal receipt exists; no automatic rerun')
    status('BUILD_FROZEN_REGION_INDEX',force=True)
    regions,wanted=build_universe()
    q=extract_qtl(regions)
    g=extract_gwas(regions,wanted)
    r=run_regions(regions)
    result={'status':'G2_BATCH1_CARTILAGE_SCREEN_COMPLETE' if not r['region_failures'] else 'G2_BATCH1_CARTILAGE_SCREEN_PARTIAL',
            'at_utc':now(),'worker':identity(),'elapsed_seconds':time.monotonic()-START,
            'scope':'216 prespecified windows; 377 factor/diagnosis pair-region nominations; all available qualified cartilage genes',
            'summary':r,'three_way_coloc':'NOT_ESTIMATED','pain_conditioned_SNP_model':False,
            'full_G2_project_complete':False,'brain_immune_new_batch_started':False,'MiXeR_restarted':False,
            'interpretation':'Single-causal pairwise ABF screen. Working factor N/scale, window boundaries, sample overlap and multiple causal signals require follow-up. Priors are sensitivity settings, not three independent replications.'}
    atomic_json(D/'receipt.json',result)
    status(result['status'],force=True,summary=r)


def selftest():
    rs=Regions([{'LOC':'1','CHR37':'1','START37':'10','STOP37':'20'},{'LOC':'2','CHR37':'1','START37':'30','STOP37':'40'}])
    assert [rs.at(1,p) for p in [9,10,20,21,29,30,40,41]]==[None,'1','1',None,None,'2','2',None]
    assert rs.at(2,10) is None
    assert canonical(1,12,'G','A',.2)==('1:12:A:G',-.2)
    assert canonical(1,12,'A','G',-.2)==('1:12:A:G',-.2)
    assert canonical(1,12,'A','T',.2) is None
    assert canonical(1,12,'AT','G',.2) is None
    assert number('NaN') is None and number('0.8')==.8
    print(json.dumps({'status':'PASS','checks':['inclusive fixed region boundaries and gaps','effect allele canonical orientation','palindromic/indel rejection','nonfinite numeric rejection']}))


if __name__=='__main__':
    if '--self-test' in sys.argv:selftest();sys.exit(0)
    try:run()
    except BaseException as e:
        atomic_json(D/'PIPELINE_ERROR.json',{'at_utc':now(),'error':repr(e),'traceback':traceback.format_exc(),'completed_region_artifacts_preserved':True})
        status('PIPELINE_ERROR',force=True,error=repr(e))
        raise
