from pathlib import Path
import json,re,hashlib,shutil,itertools
import pandas as pd
W=Path(__file__).resolve().parents[1]
O=W.parent/'instruments/SUBMISSION'
S=O/'SOURCE_DATA'
N=W/'native'
T=W/'tables'
def rd(p):
 return pd.read_csv(p,sep='\t',low_memory=False,float_precision='round_trip')
def export(x,k):
 x.to_csv(T/(k+'.tsv'),sep='\t',na_rep='NA',index=False)
def uniq(x,keys):
 assert not x.duplicated(keys).any() and x[keys].notna().all().all(),keys
def match(x,y,keys):
 for z in x,y:uniq(z,keys)
 m=x.merge(y,on=keys,validate='1:1',how='outer',indicator=True)
 assert m._merge.eq('both').all(),m[m._merge!='both'].head()
 return m.drop(columns='_merge')
def old(k):return rd(S/(k+'.tsv'))
def nat(k):return rd(N/'sem'/(k+'.tsv'))
def compare(x,y,keys,u,v,tag):
 left=x[keys+u].copy();right=y[keys+v].copy()
 left.columns=keys+['old_'+c for c in ['estimate','SE','P','adjusted'][:len(u)]]
 right.columns=keys+['native_'+c for c in ['estimate','SE','P','adjusted'][:len(v)]]
 z=match(left,right,keys);z['family']=tag
 z['absolute_difference_estimate']=(z.native_estimate-z.old_estimate).abs()
 z['absolute_difference_SE']=(z.native_SE-z.old_SE).abs()
 print(tag,len(z),z.absolute_difference_estimate.max(),z.absolute_difference_SE.max())
 return z
def sem():
 dif=[]
 gl=nat('global')
 gl['metric']=gl.lhs.map({'ai':'MSKai','bm':'MSKbm','dg':'MSKdg','aiBM':'MSKai-MSKbm','aiDG':'MSKai-MSKdg','bmDG':'MSKbm-MSKdg','total':'total','residual':'residual'})
 gl['estimand']=gl.apply(lambda z: ('marginal rg' if z.target=='path' else 'dependent difference') if z.analysis=='marginal' else ('standardized path' if z.target=='path' else ('predictor correlation' if '-' in z.metric else z.metric)),axis=1)
 gl['SNPs']=368822
 gl['trait2']=gl.outcome.str.split('_').str[1]
 gl['trait1']=gl.metric
 gl.loc[gl.estimand.eq('predictor correlation'),'metric']=gl.metric.str.replace('-',' vs ')
 gl['adjustment']=gl.estimand.map({'marginal rg':'Bonferroni12','dependent difference':'Holm12','standardized path':'Holm12'})
 assert gl[gl.adjustment.notna()].adjusted.notna().sum()==36
 export(gl[['outcome','analysis','estimand','metric','Unstand_Est','Unstand_SE','lo','hi','p_value','adjustment','adjusted','SNPs','model_id']].rename(columns={'Unstand_Est':'estimate','Unstand_SE':'SE'}),'Global_and_joint_paths')
 a=old('FACTOR_RG_ALL12');a['trait1']=a.trait_a.str[4:];a['trait2']=a.trait_b.str.split('_').str[1]
 b=old('FACTOR_DIRECT_DIFFERENCES_ALL12');b['trait1']=b.msk_a.str[4:]+'-'+b.msk_b.str[4:];b['trait2']=b.psych.str.split('_').str[1]
 keys=['trait1','trait2'];cols=['Unstand_Est','Unstand_SE','p_value']
 for z,eff,adj,k in [(a,'rg','p_bonferroni_12','marginal rg'),(b,'delta_rg','p_holm_12','dependent difference')]:
  dif.append(compare(z,gl[gl.estimand==k],keys,[eff,'SE','p',adj],cols+['adjusted'],k))
 r=old('PAIN_CONSTRUCT_SENSITIVITY_ALL12').rename(columns={'msk':'trait1','spectrum':'trait2'})
 orig=old('DIAGNOSIS_GLOBAL_ALL48')
 orig[['prefix','trait1','trait2']]=orig.id.str.split(':',expand=True)
 for f,num,expect in [('construct',368255,12),('old15',355087,48),('grid',354697,48),('sources',367030,4)]:
  z=nat(f);uniq(z,keys+['lhs'])
  assert len(z)==expect*(3 if f=='old15' else 4) and z.p_value.notna().all()
  z['SNPs']=num
  z['precision']='adequate'
  if f in ['old15','grid']:z.loc[z.trait1=='AS','precision']='low h2 Z; descriptive only'
  z['interpretation']='algebraic projection; no mediation'
  if f=='sources':
   z['source_pair']=z.trait1.map({'KNEE_OA':'FinnGen','M17':'UKB'})+' / '+z.trait2.map({'MDD_noUKBB':'PGC excluding UKB','ICD_MDD':'UKB'})
   z['overlap']=z.source_pair.map({'FinnGen / PGC excluding UKB':'FinnGen component in PGC','UKB / UKB':'shared UKB','FinnGen / UKB':'participant overlap unknown','UKB / PGC excluding UKB':'PGC excludes UKB'})+'; MCP nested in Mixed; pain cohorts overlap'
  if f=='construct':
   for m,t in [('raw','unconditioned'),('mixed','mixed'),('mcp','MCP'),('change','delta_MCP_minus_mixed')]:
    dif.append(compare(r,z[z.lhs==m],keys,[t+'_'+j for j in ['estimate','SE','P']]+(['delta_Holm12'] if m=='change' else []),cols+(['holm'] if m=='change' else []),'nine_'+m))
  if f=='old15':
   for m,t in [('raw','raw'),('mixed','conditional'),('shift','change')]:
    dif.append(compare(orig[orig.metric==t],z[z.lhs==m],keys,['estimate','SE','P','P_Holm'],cols+['holm'],'old15_'+m))
  if f=='grid':
   print('48 passing',z[z.holm<.05].groupby('trait1').size().to_dict())
   z['focus']=z.trait1.isin(['KNEE','HIP'])&z.trait2.isin(['MDD','ANX','PTSD'])
  z['estimand']=z.lhs.map({'raw':'marginal rg','mixed':'Mixed residual rg','mcp':'MCP residual rg','shift':'Mixed minus marginal','change':'MCP minus Mixed'})
  z=z.drop(columns=['STD_Genotype','STD_Genotype_SE','STD_All','op','rhs']).rename(columns={'Unstand_Est':'estimate','Unstand_SE':'SE'})
  export(z,'Pain_'+f)
  if f=='grid':export(z[z.focus],'Six_clinical_priority_pairs')
 export(pd.concat(dif,ignore_index=True),'OLD_VS_NATIVE')
 for f in ['fit_cfa4','fit_dx7','native_cfa4','diagnosis_factor']:
  x=nat(f);x['status']='fit limitation: stand-alone four-indicator SRMR >0.10; excluded from confirmatory claims';export(x,f)
 for k in ['FACTOR_DIAGNOSIS_CONTRASTS_ALL48','WITHIN_DIAGNOSIS_HETEROGENEITY']:
  x=old(k);z=x.iloc[:,:4].copy();z['historical_state']=x.status;z['native_P']=None;z['reason']='separate fits lack joint covariance' if len(z)==48 else 'no matching native omnibus test verified for dependent rg equality';export(z,'withdrawn_'+k)
def region():
 x=rd(T/'LAVA_diagnoses_tested.tsv')
 key=['LOC','trait1','trait2']
 x=x[x.q_native<.05].copy()
 match(x[key],old('LAVA_SIGNIFICANT_RECORDS')[key],key)
 y=old('PAIN_REGION_PAIR_FULL')
 d=y[y.layer=='diagnosis48'].copy()
 match(x[key],d[key],key)
 export(d,'Regional_Mixed_pairwise_diagnoses')
 print('LAVA',len(d),d.LOC.nunique(),d.status.value_counts().to_dict())
 for p,k in [(S/'GENE_PAIR_PRIOR_SENSITIVITY.tsv','Cartilage_prior'),(O/'SUPPLEMENTARY_TABLES/Supplementary_Data_1_full_pairwise_evidence.tsv','Cartilage_pairwise_ledger')]:
  a=rd(p);b=a[a.layer=='diagnosis48'].copy().rename(columns={'region_id':'LOC'})
  assert b.nomination.eq('EXISTING_LAVA_Q48_LT_0.05').all()
  assert len(b.merge(x[key],on=key,validate='m:1'))==len(b)
  print(k,len(a),len(b),b.LOC.nunique(),len(b[key].drop_duplicates()))
  if 'status' in b:print(b.status.value_counts().to_dict())
  else:print(b.groupby('p12').all_three_ge_0_8_descriptive.sum())
  export(b,k)
 z=x[x.trait1.isin(['KNEE_OA','HIP_OA'])&x.trait2.eq('MDD_noUKBB')]
 if (T/'LAVA_factor_regions.tsv').exists():
  a=rd(T/'LAVA_factor_regions.tsv');a=a[(a.q<.05)&(a.msk=='MSKdg')&(a.psych=='F4')].rename(columns={'msk':'trait1','psych':'trait2'})
  z=pd.concat([z[key],a[key]])
 h=z[key].merge(pd.DataFrame({'pain':['MCP','Mixed']}),how='cross')
 h['status']='unavailable';h['reason']='no validated trait correlation and sample overlap matrices for correlated HyPrColoc';h['posterior']=None
 export(h,'HyPrColoc_eligibility')
def other():
 for k in ['SCDRS_CELL_ASSOCIATION_ALL88','MR_DIAGNOSTIC_GRID','MRLAP_ALL80_ELIGIBILITY_AND_RESULTS','REPLICATION_RESULTS_ALL3','DISCOVERY_ANCHOR_SAME_SUPPORT','SOURCE_ENDPOINT_METADATA','SOURCE_ENDPOINT_PAIRWISE_MATRIX','SOURCE_COHORT_OVERLAP_MATRIX','ANNOTATION_COVARIANCE_ALL318']:
  shutil.copyfile(S/(k+'.tsv'),T/(k+'.tsv'))
 m=old('MR_ALIGNED_VARIANTS');e=old('MR_EXPOSURE_VARIANTS');g=old('MR_DIAGNOSTIC_GRID')
 uniq(m,['exposure','outcome','SNP']);uniq(e,['exposure','SNP'])
 assert len(m.merge(e,how='inner',validate='m:1'))==len(m)
 a=match(m.groupby(['exposure','outcome']).size().reset_index(name='observed'),g,['exposure','outcome'])
 assert (a.n==a.observed).all()
 print('MR',len(a),len(m),(g.q_BH80<.05).sum())
 sc=old('SCDRS_CELL_ASSOCIATION_ALL88');uniq(sc,['group','trait']);assert len(sc)==88
 print('scDRS',sum(sc.assoc_mcp_BH88<.05))
 for k in ['GTEX54','REACTOME']:
  for name in (N/'magma').glob(k+'*tsv'):
   z=rd(name);z=z[[v for v in z.columns if not v.endswith('_archive') and v not in ['BONF_WITHIN_TRAIT','BH_ALL_ESTIMABLE']]]
   export(z,name.stem)
   if k=='GTEX54' and 'LIMIT' not in name.stem:
    brain=z[z.FULL_NAME.str.startswith('Brain_')];export(brain,'Brain_all_GTex');print('brain',brain.groupby('trait').size().to_dict(),brain[brain.BH<.05].groupby('trait').size().to_dict())
 for k in ['N_SENSITIVITY_STABILITY_ALL8.tsv']:
  shutil.copyfile(N/'functional_cell'/k,T/k)
 v=[]
 for p in (N/'functional_cell/whole_gwas').glob('*.json'):
  if 'checkpoint' in p.name:continue
  a=json.loads(p.read_text());t=a['trait'];b=pd.read_csv(N/'functional_cell/working_N'/(t+'.genes.out'),sep=r'\s+')
  uniq(b,['GENE']);assert b.P.between(0,1).all()
  v.append(dict(trait=t,working_min=a['N_min'],working_max=a['N_max'],N_definition=a['N_semantics'],input_hash=a['sha256'],source_zero_reconstructed=a['counts'].get('normal_Z_reconstruction_source_zero',0),genes=len(b),gene_N_min=b.N.min(),gene_N_max=b.N.max(),source_rows=a['counts']['source_rows'],included=a['counts']['output_rows']))
 export(pd.DataFrame(v),'MAGMA_inputs')
 x=pd.DataFrame(list(itertools.product(['MSKdg_F4','KNEE_MDD','HIP_MDD'],['Back','Knee','Hip','Neck','CWP'])),columns=['pair','new_pain'])
 x['comparison']='MCP minus new pain';x['family']='Holm15';x['status']='unavailable';x['P']=None;export(x,'Additional_pain15')
sem();region();other()
