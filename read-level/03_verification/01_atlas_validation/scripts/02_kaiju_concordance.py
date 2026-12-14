# ------------------------------------------------------------------------------
# 02_kaiju_concordance.py
# Purpose: Compare Kaiju species and genus counts with Bracken for the headline
#          atlas species.
# Inputs:  atlas/tables/samples.tsv; results/09_tables/counts_long.parquet.
# Outputs: atlas_validation/tables/kaiju_concordance.{tsv,txt}.
# Run:     source read-level/config/paths.env && python read-level/03_verification/01_atlas_validation/scripts/02_kaiju_concordance.py
# ------------------------------------------------------------------------------
import os
import pandas as pd, numpy as np
pd.set_option('display.width',250); pd.set_option('display.max_rows',200)
A=os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data"); V=f"{A}/atlas_validation"
s=pd.read_csv(f"{A}/atlas/tables/samples.tsv",sep="\t")
c=pd.read_parquet(f"{A}/results/09_tables/counts_long.parquet")
c=c[c.sample_code.isin(s.sample_code)&~c.is_host_artifact]
c=c.merge(s[['sample_code','tissue']],on='sample_code')
k=c[(c.method=='kaiju')&(c['rank']=='species')].copy()
k['genus']=k.taxon_name.str.split().str[0]
kt=k.groupby('sample_code').reads.sum().rename('kaiju_tot')
k=k.join(kt,on='sample_code'); k['ra']=k.reads/k.kaiju_tot
b=c[(c.method=='bracken')&(c['rank']=='species')].copy()
bt=b.groupby('sample_code').reads.sum().rename('br_tot'); b=b.join(bt,on='sample_code'); b['ra']=b.reads/b.br_tot
out=[]
for tis in ['foot','mantle']:
    n=(s.tissue==tis).sum()
    kk=k[k.tissue==tis]
    # top kaiju species by mean RA
    top=kk.groupby('taxon_name').agg(mean_ra=('ra',lambda x:x.sum()/n),prev10=('reads',lambda x:(x>=10).sum()/n)).sort_values('mean_ra',ascending=False).head(25)
    print(f"== Kaiju top species, {tis} (share of kaiju species-level reads)"); print(top.to_string())
    kg=kk.groupby(['sample_code','genus']).ra.sum().reset_index()
    topg=kg.groupby('genus').ra.sum().div(n).sort_values(ascending=False).head(20)
    print(f"== Kaiju top genera {tis}"); print(topg.to_string())
q=['Xanthomonas euvesicatoria','Mycobacterium canetti','Bordetella sp. N','Obesumbacterium proteus','Dyella sp. BiH032','Buchnera aphidicola','Cutibacterium acnes','Chlorogloeopsis fritschii','Vibrio splendidus','Brevundimonas vesicularis','Agrobacterium pusense','Pseudoxanthomonas daejeonensis','Brucella pseudogrignonensis','Bernardetia sp. OM2101','Moraxella osloensis','Methanosarcina mazei']
rows=[]
for tis in ['foot','mantle']:
    n=(s.tissue==tis).sum()
    for sp in q:
        g=sp.split()[0]
        bb=b[(b.tissue==tis)&(b.taxon_name==sp)]; ks=k[(k.tissue==tis)&(k.taxon_name==sp)]; kg=k[(k.tissue==tis)&(k.genus==g)]
        kgs=kg.groupby('sample_code').agg(r=('reads','sum'),ra=('ra','sum'))
        # which kaiju species dominates within genus
        dom=kg.groupby('taxon_name').reads.sum().sort_values(ascending=False)
        rows.append(dict(tissue=tis,species=sp,bracken_mean_ra=bb.ra.sum()/n,bracken_median_reads=bb.reads.median(),
          kaiju_sp_prev10=(ks.reads>=10).sum()/n,kaiju_sp_mean_ra=ks.ra.sum()/n,kaiju_sp_median_reads=ks.reads.median(),
          kaiju_genus_prev10=(kgs.r>=10).sum()/n,kaiju_genus_mean_ra=kgs.ra.sum()/n,
          kaiju_top_species_in_genus='; '.join(f"{a} ({v/dom.sum():.0%})" for a,v in dom.head(3).items())))
r=pd.DataFrame(rows); r.to_csv(f"{V}/tables/kaiju_concordance.tsv",sep='\t',index=False)
print(r.to_string())
