import sys,os,traceback,csv,time
from pathlib import Path
V=Path('./references')
L=V/'ldsc_finish_20260912/assets';R=V/'round6_20261116'
sys.path.insert(0,str(L/'ldsc'))
import ldsc
from ldscore import sumstats
from scipy.stats import norm
folder=Path(os.environ['H'])/'mrlap/inputs'
base=R/'assets/SLDSC/baselineLD/baselineLD.'
wld=L/'weights/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.'
for trait in 'KNEE_OA HIP_OA MDD_noUKBB PAIN ANX PTSD_casecontrol_EUR DISC SPONDYLOSIS ADHD SCZ RA PSA AS OSTEOPOROSIS'.split():
 for line in Path('../cortex/tracks.ldcts').read_text().splitlines():
  a,ref=line.split(); name=trait+'_'+a;out=Path(name+'.tsv')
  if out.exists():continue
  flags=['--h2',str(folder/(trait+'.sldsc.sumstats.gz')),'--ref-ld-chr',ref+','+str(base),'--w-ld-chr',str(wld),'--n-blocks','200','--out',name]
  Path(name+'.args').write_text(' '.join(flags))
  row=dict(trait=trait,annotation=a,status='not_estimable',tau=None,se=None,lo=None,hi=None,p_positive=None,error='')
  try:
   args=ldsc.parser.parse_args(flags)
   log=ldsc.Logger(name+'.log')
   res=sumstats.estimate_h2(args,log)
   for stream in vars(log).values():
    if hasattr(stream,'flush'):stream.flush()
   cats=[x for x in Path(name+'.log').read_text().splitlines() if x.startswith('Categories: ')]
   if not cats:
    log.log('native fit returned')
    cats=[x for x in Path(name+'.log').read_text().splitlines() if x.startswith('Categories: ')]
   if not cats or not cats[0].split()[1].startswith(a+'L2'):raise ValueError('first column identity not verified')
   e=float(res.coef[0]);s=float(res.coef_se[0])
   assert s>0
   row.update(status='estimated',tau=e,se=s,lo=norm.ppf(.025,loc=e,scale=s),hi=norm.ppf(.975,loc=e,scale=s),p_positive=norm.cdf(0,loc=e,scale=s))
  except Exception as err:
   traceback.print_exc();row.update(error=str(err))
   if name=='KNEE_OA_neun__enhancers' or isinstance(err,(AttributeError,TypeError,ImportError)):raise
  with out.open('w') as f:
   wr=csv.DictWriter(f,fieldnames=row.keys(),delimiter='\t');wr.writeheader();wr.writerow(row)
  print('FINISHED',name,row['status'],time.ctime(),flush=True)

