# ------------------------------------------------------------------------------
# 06_host_background_scaling.py
# Purpose: Foot samples: does each top species scale with the non-host read
#          count (a constant-rate host background) or vary independently?
# Inputs:  atlas/tables/{samples,atlas_species}.tsv;
#          results/09_tables/counts_long.parquet.
# Outputs: atlas_validation/tables/host_background_scaling.tsv.
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/06_host_background_scaling.py
# ------------------------------------------------------------------------------
"""Foot samples: does each top species scale with nonhost_pairs (≈ residual host DNA, a constant-rate background)
or vary independently (biological)? Reports Spearman rho(reads, nonhost_pairs), and CV of reads per million nonhost pairs."""
import os
import pandas as pd, numpy as np
A=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"); V=f"{A}/atlas_validation"
s=pd.read_csv(f"{A}/atlas/tables/samples.tsv",sep="\t")
at=pd.read_csv(f"{A}/atlas/tables/atlas_species.tsv",sep="\t")
c=pd.read_parquet(f"{A}/results/09_tables/counts_long.parquet")
c=c[(c.method=='bracken')&(c['rank']=='species')]
out=[]
for tis in ['foot','mantle']:
    ss=s[s.tissue==tis].set_index('sample_code')
    names=at[at.tissue==tis].sort_values('prevalence',ascending=False).head(30).taxon_name
    w=c[c.sample_code.isin(ss.index)&c.taxon_name.isin(names)].pivot_table(index='sample_code',columns='taxon_name',values='reads',fill_value=0).reindex(ss.index).fillna(0)
    for n in names:
        r=w[n]; rpm=r/ss.nonhost_pairs*1e6; pos=rpm[r>0]
        out.append(dict(tissue=tis,species=n,rho_vs_nonhost=r.corr(ss.nonhost_pairs,method='spearman'),
            rho_vs_microbial=r.corr(ss.species_microbial_reads,method='spearman'),
            median_per_M_nonhost=pos.median(),cv_per_M_nonhost=pos.std()/pos.mean(),frac_samples_gt0=(r>0).mean()))
o=pd.DataFrame(out); o.to_csv(f"{V}/tables/host_background_scaling.tsv",sep='\t',index=False)
pd.set_option('display.width',200); print(o.round(2).to_string(index=False))
