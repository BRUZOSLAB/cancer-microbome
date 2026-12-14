# ------------------------------------------------------------------------------
# 01_join_published.py
# Purpose: Join Bruzos et al. 2023 Supplementary Tables 2, 5, 10 onto the 101
#          tumour/host samples.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/D_tumour_burden" && python scripts/01_join_published.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/D_tumour_burden/scripts/01_join_published.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Join Bruzos et al. 2023 Supplementary Tables 2, 5, 10 onto the 101 tumour/host samples."""
import os
import pandas as pd, re, sys
ROOT=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
D=ROOT+'/analysis_20261016/D_tumour_burden'
m=pd.read_csv(ROOT+'/results/09_tables/sample_metadata.tsv',sep='\t')
m=m[m.disease_status!='healthy'].copy()
pairs=pd.read_csv(ROOT+'/results/10_pairs/pairs.tsv',sep='\t')
t5=pd.read_csv(D+'/published/SuppTable5.tsv',sep='\t')
t5.columns=['specimen','sample_code','sample_type','paired','purity_pct','processing','depth_gb','golden_set']
t2=pd.read_csv(D+'/published/SuppTable2.tsv',sep='\t')
t2.columns=['specimen','cyto_pct','stage','histotype']
t10=pd.read_csv(D+'/published/SuppTable10.tsv',sep='\t')
t10.columns=['specimen','histo_dx','nuclear_lineage','mt_lineage','mt_lineage2']
x=m[['sample_code','run_accession','disease_status','tissue_name','dna_prep','individual','sequencing_depth_gb']].merge(t5,on='sample_code',how='left',indicator=True)
print(x._merge.value_counts()); print(x[x._merge!='both'].sample_code.tolist())
x=x.drop(columns='_merge')
x['individual2']=x.specimen.fillna(x.individual)
x=x.merge(t2,left_on='individual2',right_on='specimen',how='left',suffixes=('','_t2'))
x=x.merge(t10,left_on='individual2',right_on='specimen',how='left',suffixes=('','_t10'))
# pair id
pid={}
for _,r in pairs.iterrows():
    pid[r.tumour_code]=r.individual; pid[r.host_code]=r.individual
x['pair_id']=x.sample_code.map(pid)
x['tier']=x.sample_code.map({**dict(zip(pairs.tumour_code,pairs.tier)),**dict(zip(pairs.host_code,pairs.tier))})
x.to_csv(D+'/published/published_joined.tsv',sep='\t',index=False)
t=x[x.disease_status=='tumor']
print('tumours',len(t),'with T5 purity',t.purity_pct.notna().sum(),'with T2 cyto',t.cyto_pct.notna().sum(),'lineage',t.nuclear_lineage.notna().sum())
print('T5 vs T2 purity mismatches:',((t.purity_pct-t.cyto_pct).abs()>0.05).sum())
print(t[['sample_code','dna_prep','purity_pct','cyto_pct','stage','histotype','nuclear_lineage','mt_lineage','mt_lineage2','golden_set','pair_id','tier']].to_string())
h=x[x.disease_status!='tumor']
print(h[['sample_code','sample_type','paired','purity_pct','nuclear_lineage','stage']].to_string())
