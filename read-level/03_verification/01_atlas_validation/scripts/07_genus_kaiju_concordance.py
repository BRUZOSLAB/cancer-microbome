# ------------------------------------------------------------------------------
# 07_genus_kaiju_concordance.py
# Purpose: Compare the top-25 Bracken genera per tissue with Kaiju (rank
#          concordance).
# Inputs:  atlas/tables/{samples,atlas_genus}.tsv;
#          results/09_tables/counts_long.parquet.
# Outputs: atlas_validation/tables/genus_kaiju_concordance.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/07_genus_kaiju_concordance.py
# ------------------------------------------------------------------------------
"""Top-25 Bracken genera per tissue (atlas_genus.tsv) vs Kaiju (species rows summed to first word = genus).
Kaiju share is relative to Kaiju bacterial+archaeal species-level reads (eukaryote-looking names excluded via superkingdom not available,
so we use all kaiju species rows; interpret as rank concordance, not exact abundance)."""
import os
import pandas as pd
A=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"); V=f"{A}/atlas_validation"
s=pd.read_csv(f"{A}/atlas/tables/samples.tsv",sep="\t")
ag=pd.read_csv(f"{A}/atlas/tables/atlas_genus.tsv",sep="\t")
c=pd.read_parquet(f"{A}/results/09_tables/counts_long.parquet")
c=c[c.sample_code.isin(s.sample_code)&~c.is_host_artifact].merge(s[['sample_code','tissue']],on='sample_code')
k=c[(c.method=='kaiju')&(c['rank']=='species')].copy(); k['genus']=k.taxon_name.str.split().str[0]
k['ra']=k.reads/k.groupby('sample_code').reads.transform('sum')
kg=k.groupby(['tissue','sample_code','genus']).agg(reads=('reads','sum'),ra=('ra','sum')).reset_index()
rows=[]
for tis in ['foot','mantle']:
    n=(s.tissue==tis).sum(); kt=kg[kg.tissue==tis]
    krank=kt.groupby('genus').ra.sum().div(n).rank(ascending=False)
    for _,r in ag[ag.tissue==tis].sort_values('prevalence',ascending=False).head(25).iterrows():
        g=r.taxon_name; x=kt[kt.genus==g]
        rows.append(dict(tissue=tis,genus=g,bracken_prev=r.prevalence,bracken_mean_ra=r.mean_rel_abundance,
            kaiju_prev_ge10reads=(x.reads>=10).sum()/n,kaiju_mean_ra=x.ra.sum()/n,kaiju_rank=krank.get(g)))
o=pd.DataFrame(rows); o.to_csv(f"{V}/tables/genus_kaiju_concordance.tsv",sep='\t',index=False)
pd.set_option('display.width',200); print(o.round(4).to_string(index=False))
