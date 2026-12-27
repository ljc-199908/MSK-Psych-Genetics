from pathlib import Path
D=Path(__file__).resolve().parent
R=D.parent
W=R.parent
G3=R/'g3_mainline_completion_20261202_v1'
V=Path('./references/round6_20261116')
L=V.parent/'ldsc_finish_20260912/assets'
MR=V/'staging/m7_mrlap'
RLIB=V/'software/m7_library'
BASE=V/'assets/SLDSC/baselineLD/baselineLD.'
WEIGHTS=L/'weights/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.'
FREQ=L/'frq/1000G_Phase3_frq/1000G.EUR.QC.'
ALDIR=V/'work/M5_fixed36/individual_scores'
LDSC=V/'software/ldsc_m5_output_compat/ldsc.py'
LDPY=L/'venv/bin/python'
HM=MR/'runs/run_1795262163420694503/inputs/hm3_genomicsem.tsv'
PAIN=next((R.parents[1]/'data/raw/PAIN_MULTIDIM_EUR').glob('*.tar.gz'))
MSK=['KNEE_OA','HIP_OA','DISC','SPONDYLOSIS','RA','PSA','AS','OSTEOPOROSIS']
PSY=['MDD_noUKBB','ADHD','SCZ','ANX','PTSD_casecontrol_EUR']
ALL=MSK+PSY+['PAIN']
CPSY=['MDD_noUKBB','ADHD','ANX']
ANN=['neun','rfx4','olig2','pu1','erg','notch3']
LABEL=['NeuN+ neurons','RFX4+ astrocytes','OLIG2+ oligodendrocyte lineage','PU.1+ microglia','ERG+ endothelial','NOTCH3+ mural']
ANN=[a+'__enhancers' for a in ANN]
PILOT=['KNEE_OA','MDD_noUKBB']

