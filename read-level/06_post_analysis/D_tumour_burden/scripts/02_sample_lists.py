# ------------------------------------------------------------------------------
# 02_sample_lists.py
# Purpose: Build sample->BAM URL tables: all 101 tumour/host samples, plus
#          healthy controls.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/D_tumour_burden" && python scripts/02_sample_lists.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/D_tumour_burden/scripts/02_sample_lists.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""Build sample->BAM URL tables: all 101 tumour/host samples, plus healthy controls."""
import os
import pandas as pd, numpy as np
ROOT=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"); D=ROOT+'/analysis_20261016/D_tumour_burden'
m=pd.read_csv(ROOT+'/results/09_tables/sample_metadata.tsv',sep='\t')
f=pd.read_csv(D+'/meta/ena_filereport.tsv',sep='\t')
f['url']='https://'+f.submitted_ftp.str.split(';').str[0]
f['bam_gb']=f.submitted_bytes.str.split(';').str[0].astype(float)/1e9
m=m.merge(f[['run_accession','url','bam_gb']],on='run_accession',how='left')
assert m.url.notna().all() and m.url.str.endswith('.bam').all()
pub=pd.read_csv(D+'/published/published_joined.tsv',sep='\t').drop_duplicates('sample_code')
golden=set(pub.loc[pub.golden_set=='yes','sample_code'])
m['role']=np.where(m.sample_code.isin(golden),'golden',np.where(m.disease_status=='healthy','healthy','case'))
cases=m[m.disease_status!='healthy']
# healthy controls: 3 native foot per country (smallest-site diversity: distinct locations), + all 6 WGA haemolymph
rng=np.random.default_rng(1)
hf=m[(m.disease_status=='healthy')&(m.tissue_name=='foot')&(m.dna_prep=='native')]
pick=[]
for c,g in hf.groupby('country_name'):
    g=g.sample(frac=1,random_state=1).drop_duplicates('location_name')
    if len(g)<3: g=pd.concat([g,hf[(hf.country_name==c)&~hf.sample_code.isin(g.sample_code)].sample(3-len(g),random_state=1)])
    pick+=g.sample_code.iloc[:3].tolist()
hw=m[(m.disease_status=='healthy')&(m.dna_prep=='wga')].sample_code.tolist()
ctrl=m[m.sample_code.isin(pick+hw)]
allx=pd.concat([cases,ctrl])
cols=['sample_code','run_accession','disease_status','tissue_name','dna_prep','country_name','location_name','role','bam_gb','url']
allx[cols].to_csv(D+'/meta/samples_all.tsv',sep='\t',index=False)
pilot_codes=list(golden)+['EICE18_889F','EUCE18_1032H','EUCE18_1032F','EOCE18_469H','EOCE18_469F','UGCE17_2333H','UGCE17_2333F']
hp=ctrl[ctrl.dna_prep=='native'].groupby('country_name').head(1).sample_code.tolist()+hw[:2]
pil=allx[allx.sample_code.isin(pilot_codes+hp)]
pil[cols].to_csv(D+'/meta/samples_pilot.tsv',sep='\t',index=False)
print(len(allx),'samples total; pilot',len(pil)); print(allx.groupby('role').bam_gb.agg(['count','sum'])); print(pil.groupby('role').bam_gb.agg(['count','sum']))
