# ------------------------------------------------------------------------------
# 05_bracken_added_share.py
# Purpose: For every atlas sample, split each top-30 species' Bracken count
#          into Kraken 2-direct and Bracken-added reads.
# Inputs:  atlas/tables/{samples,atlas_species}.tsv; results/05_kraken2,
#          06_bracken.
# Outputs: atlas_validation/tables/bracken_added_share_top30.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/05_bracken_added_share.py
# ------------------------------------------------------------------------------
"""Across all atlas samples: for each species, Kraken2-direct reads vs Bracken-added reads (from results/06_bracken)."""
import os
import pandas as pd
A=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"); V=f"{A}/atlas_validation"
s=pd.read_csv(f"{A}/atlas/tables/samples.tsv",sep="\t")
at=pd.read_csv(f"{A}/atlas/tables/atlas_species.tsv",sep="\t")
rows=[]
for sc,t in zip(s.sample_code,s.tissue):
    try: b=pd.read_csv(f"{A}/results/06_bracken/{sc}.bracken.species.tsv",sep="\t")
    except Exception: continue
    b['sample_code']=sc; b['tissue']=t; rows.append(b)
b=pd.concat(rows)
b=b[b.taxonomy_id!=9606]
g=b.groupby(['tissue','name']).agg(direct=('kraken_assigned_reads','sum'),added=('added_reads','sum'),final=('new_est_reads','sum')).reset_index()
g['pct_added']=100*g.added/g.final
top=[]
for tis in ['foot','mantle','haemolymph']:
    names=at[at.tissue==tis].sort_values('prevalence',ascending=False).head(30).taxon_name
    top.append(g[(g.tissue==tis)&g.name.isin(names)].merge(at[at.tissue==tis][['taxon_name','prevalence','mean_rel_abundance']],left_on='name',right_on='taxon_name').drop(columns='taxon_name').sort_values('prevalence',ascending=False))
out=pd.concat(top); out.to_csv(f"{V}/tables/bracken_added_share_top30.tsv",sep='\t',index=False)
pd.set_option('display.width',200); print(out.round(3).to_string(index=False))
