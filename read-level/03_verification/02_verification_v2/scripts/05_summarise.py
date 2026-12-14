# ------------------------------------------------------------------------------
# 05_summarise.py
# Purpose: Summarize the noise floor, read check and batch check into REPORT.md
#          and tables/.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && python read-level/03_verification/02_verification_v2/scripts/05_summarise.py
# ------------------------------------------------------------------------------
"""Summarise the three overnight checks into verification_v2/REPORT.md + tables/.

1. noise floor   how many bacterial calls certain-host reads produce at each
                 confidence, and whether the samples' signal (and each atlas genus)
                 exceeds that even in the worst case (every refined read = host)
2. read check    for Renibacterium, Leclercia, Arcobacteraceae (+ Vibrio and
                 Endozoicomonas as positive controls): competitive mapping,
                 identity, coverage evenness, msa (Renibacterium), host, BLAST
3. batch         flowcell association (04_batch_check.py output)
"""
import glob, gzip, os, re
from collections import Counter, defaultdict
import numpy as np
import pandas as pd
from scipy.stats import poisson

A = os.environ.get("COCKLE_ROOT", "/mnt/slurm-406/ahakimzadeh/Alicia_nature_data")
V = f"{A}/verification_v2"
T = f"{V}/tables"; os.makedirs(T, exist_ok=True)
CONFS = ["0", "0.05", "0.1"]
ARCO = {"Arcobacter", "Aliarcobacter", "Halarcobacter", "Poseidonibacter", "Malaciobacter",
        "Pseudarcobacter", "Marinarcus"}  # Arcobacteraceae genera as NCBI names them
TARGET_GENERA = {"Renibacterium": {"Renibacterium"}, "Leclercia": {"Leclercia"}, "Arcobacteraceae": ARCO,
                 "Vibrio": {"Vibrio"}, "Endozoicomonas": {"Endozoicomonas"}}
POSITIVE = {"Vibrio", "Endozoicomonas"}
md = []  # report lines


def report_rows(path):
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        yield f[3], f[4], f[5].strip(), int(f[1])  # rank, taxid, name, clade reads


def bact_and_genera(path):
    bact, gen = 0, {}
    for rank, tid, name, n in report_rows(path):
        if tid == "2":
            bact = n
        if rank == "G":
            gen[name] = n
    return bact, gen


def fmt(x, d=3):
    return "–" if x is None or (isinstance(x, float) and np.isnan(x)) else (f"{x:.{d}g}" if isinstance(x, float) else str(x))


# ---------------------------------------------------------------- 1. noise floor
pairs = pd.read_csv(f"{V}/noise/pairs.tsv", sep="\t", header=None, names=["set", "pairs"]).drop_duplicates("set", keep="last").set_index("set").pairs
nf_rows, nf_gen = [], []
for s in ["escaped", "sim"]:
    for c in CONFS:
        b, g = bact_and_genera(f"{V}/noise/{s}.conf{c}.report")
        nf_rows.append(dict(set=s, conf=c, pairs=int(pairs[s]), bacterial_pairs=b, floor_frac=b / pairs[s]))
        for name, n in g.items():
            nf_gen.append(dict(set=s, conf=c, genus=name, pairs=n, per_million=n / pairs[s] * 1e6))
nf = pd.DataFrame(nf_rows); ng = pd.DataFrame(nf_gen)
recheck = open(f"{V}/noise/escaped.recheck_nonhost_mates.txt").read().strip()

meta = pd.read_csv(f"{A}/results/09_tables/sample_metadata.tsv", sep="\t").set_index("sample_code")
st = pd.concat(pd.read_csv(f, sep="\t") for f in glob.glob(f"{A}/results/04_refined/*.refine.stats.tsv")).set_index("sample")
sig_rows = []
for c in CONFS:
    for rep in glob.glob(f"{A}/results/provenance/kraken2_confidence_sweep/conf_{c}/05_kraken2/*.kraken2.report"):
        smp = os.path.basename(rep).replace(".kraken2.report", "")
        b, _ = bact_and_genera(rep)
        sig_rows.append(dict(sample=smp, conf=c, bacterial_pairs=b, refined_pairs=st.loc[smp, "pairs_after_host_v2"]))
sig = pd.DataFrame(sig_rows)
sig["frac"] = sig.bacterial_pairs / sig.refined_pairs
floor = nf[nf.set == "escaped"].set_index("conf").floor_frac
sig["signal_over_worstcase_noise"] = sig.frac / sig.conf.map(floor)
sig.to_csv(f"{T}/noise_signal_per_sample.tsv", sep="\t", index=False, float_format="%.4g")
nf.to_csv(f"{T}/noise_floor.tsv", sep="\t", index=False, float_format="%.4g")
ng.sort_values(["set", "conf", "pairs"], ascending=[True, True, False]).to_csv(f"{T}/noise_floor_genera.tsv", sep="\t", index=False, float_format="%.4g")

sn = sig.groupby("conf").agg(median_frac=("frac", "median"),
                             median_ratio=("signal_over_worstcase_noise", "median"),
                             share_ratio_gt1=("signal_over_worstcase_noise", lambda x: (x > 1).mean()),
                             share_ratio_gt5=("signal_over_worstcase_noise", lambda x: (x > 5).mean()))

# atlas genera vs the genus-specific floor (conf 0.05, escaped host, worst case)
atl = pd.read_csv(f"{A}/atlas/tables/atlas_genus.tsv", sep="\t")
atl_g = atl[atl["class"].isin(["core", "common"])].groupby("taxon_name").agg(
    max_prevalence=("prevalence", "max"), flags=("flags", lambda x: ";".join(sorted({f for v in x.dropna() for f in v.split(";")})))
).reset_index()
ra = pd.read_csv(f"{A}/atlas/tables/rel_abundance_genus_per_sample.tsv", sep="\t").set_index("sample_code")
esc005 = ng[(ng.set == "escaped") & (ng.conf == "0.05")].set_index("genus").pairs
sim005 = ng[(ng.set == "sim") & (ng.conf == "0.05")].set_index("genus").pairs
counts = {}
for smp in ra.index:
    _, g = bact_and_genera(f"{A}/results/05_kraken2/{smp}.kraken2.report")
    counts[smp] = g
gr = []
for _, r in atl_g.iterrows():
    g = r.taxon_name
    col = [c for c in ra.columns if c.split(" [")[0] == g]
    if not col:
        continue
    dets = ra.index[ra[col[0]].notna() & (ra[col[0]] > 0)]
    n_esc = int(esc005.get(g, 0)); n_sim = int(sim005.get(g, 0))
    rate = max(n_esc, 3) / pairs["escaped"]  # rule of three when unseen
    ratios = [counts[s].get(g, 0) / (rate * st.loc[s, "pairs_after_host_v2"]) for s in dets]
    gr.append(dict(genus=g, flags=r.flags, max_prevalence=r.max_prevalence, n_detected=len(dets),
                   escaped_host_pairs=n_esc, sim_host_pairs=n_sim,
                   host_rate_per_million=n_esc / pairs["escaped"] * 1e6,
                   median_obs_over_worstcase=float(np.median(ratios)) if ratios else np.nan,
                   share_detections_gt10x=float(np.mean(np.array(ratios) > 10)) if ratios else np.nan))
gn = pd.DataFrame(gr)
gn["host_noise_call"] = np.select(
    [(gn.escaped_host_pairs + gn.sim_host_pairs == 0),
     gn.share_detections_gt10x >= 0.9,
     gn.share_detections_gt10x >= 0.5],
    ["absent_from_host_noise", "far_above_host_noise", "mostly_above_host_noise"], "compatible_with_host_noise")
gn = gn.sort_values("median_obs_over_worstcase")
gn.to_csv(f"{T}/atlas_genera_vs_host_noise.tsv", sep="\t", index=False, float_format="%.4g")

# ---------------------------------------------------------------- 2. read check
gen = pd.read_csv(f"{V}/panel/genomes.tsv", sep="\t").set_index("accession")
msa = pd.read_csv(f"{V}/panel/msa.bed", sep="\t", header=None, usecols=[0, 1, 2], names=["contig", "s", "e"])
msa_len = int((msa.e - msa.s).sum())
rc_rows = []
rng = np.random.default_rng(1)
for f in sorted(glob.glob(f"{V}/readcheck/*/*.done")):
    tgt = f.split("/")[-2]; smp = os.path.basename(f)[:-5]
    base = f"{V}/readcheck/{tgt}/{smp}"
    _, _, n_all, n_used = open(f"{base}.counts.tsv").read().split()
    n_all, n_used = int(n_all), int(n_used)
    mates = 2 * n_used
    p = pd.read_csv(f"{base}.panel.tsv.gz", sep="\t", header=None,
                    names=["read", "mate", "acc", "contig", "pos", "aln", "qlen", "nm", "mapq"])
    p = p[p.qlen > 0]
    p["cov"] = p.aln / p.qlen
    p["ident"] = 1 - p.nm / p.aln.clip(lower=1)
    p = p[p["cov"] >= 0.8]
    p["genus"] = p.acc.map(gen.genus)
    tg = TARGET_GENERA[tgt]
    on = p[p.genus.isin(tg)]
    off = p[~p.genus.isin(tg)]
    row = dict(target=tgt, sample=smp, clade_pairs=n_all, pairs_checked=n_used,
               frac_aligned=len(p) / mates if mates else np.nan,
               frac_target=len(on) / mates if mates else np.nan,
               frac_target_id97=(on.ident >= 0.97).sum() / mates if mates else np.nan,
               median_ident_target=on.ident.median() if len(on) else np.nan,
               frac_other=len(off) / mates if mates else np.nan,
               top_other_genus=off.genus.value_counts().index[0] if len(off) else "",
               top_other_share=off.genus.value_counts().iloc[0] / mates if len(off) else 0.0)
    # evenness on the most-hit target genome
    if len(on):
        acc = on.acc.value_counts().index[0]
        g = on[on.acc == acc]
        G = int(gen.loc[acc, "length"])
        iv = sorted(zip(g.contig + ":", g.pos, g.pos + g.aln))
        covered, cur = 0, None
        for ctg, s0, e0 in iv:
            if cur and cur[0] == ctg and s0 <= cur[2]:
                cur = (ctg, cur[1], max(cur[2], e0))
            else:
                if cur: covered += cur[2] - cur[1]
                cur = (ctg, s0, e0)
        if cur: covered += cur[2] - cur[1]
        exp_b = 1 - np.exp(-len(g) * g.aln.mean() / G)
        bins = Counter(zip(g.contig, g.pos // 5000))
        nb = max(1, G // 5000)
        obs_c = np.array(list(bins.values()) + [0] * max(0, nb - len(bins)))
        sim_c = rng.multinomial(len(g), [1 / nb] * nb)
        def gini(x):
            x = np.sort(x); n = len(x); return (2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum()) if x.sum() else np.nan
        row.update(best_genome=acc, best_organism=gen.loc[acc, "organism"], mates_on_best=len(g),
                   breadth=covered / G, breadth_expected=exp_b, breadth_ratio=(covered / G) / exp_b if exp_b else np.nan,
                   gini_5kb=gini(obs_c), gini_5kb_uniform=gini(sim_c))
        if tgt == "Renibacterium":
            rs = on[on.acc == "GCF_000018885.1"]
            hit = 0
            for _, m in msa.iterrows():
                ctg = m.contig.split("|", 1)[1]
                hit += ((rs.contig.str.endswith(ctg)) & (rs.pos + rs.aln > m.s) & (rs.pos < m.e)).sum()
            Gr = int(gen.loc["GCF_000018885.1", "length"])
            lam = len(rs) * (msa_len + rs.aln.mean()) / Gr if len(rs) else 0.0
            # expectation if EVERY checked mate were R. salmoninarum
            lam_all = mates * (msa_len + 150) / Gr
            row.update(msa_mates=int(hit), msa_expected_if_mapped_are_real=lam,
                       msa_expected_if_all_real=lam_all, p_msa_zero_if_all_real=poisson.pmf(0, lam_all))
    # host (relaxed)
    _, _, tot, kept = open(f"{base}.host_relaxed.tsv").read().split()
    row["frac_host_relaxed"] = (int(tot) - int(kept)) / int(tot) if int(tot) else np.nan
    # BLAST best hits
    nq = int(open(f"{base}.blast.nquery").read().strip() or 0)
    try:
        b = pd.read_csv(f"{base}.blast.tsv", sep="\t", header=None,
                        names=["q", "acc", "taxid", "name", "kingdom", "pident", "len", "qlen", "evalue", "bits"])
    except (pd.errors.EmptyDataError, FileNotFoundError):
        b = pd.DataFrame(columns=["q", "name", "bits", "pident", "kingdom"])
    best = b[b.bits == b.groupby("q").bits.transform("max")] if len(b) else b
    tgt_hit, gcount, pid = 0, Counter(), []
    for q, grp in best.groupby("q"):
        genera = {re.sub(r"[\[\]]", "", str(n).split()[0]) for n in grp.name}
        if genera & tg:
            tgt_hit += 1
        gcount[sorted(genera)[0] if len(genera) == 1 else "/".join(sorted(genera)[:2])] += 1
        pid.append(grp.pident.max())
    row.update(blast_queries=nq, blast_with_hit=best.q.nunique() if len(best) else 0,
               blast_frac_target=tgt_hit / nq if nq else np.nan,
               blast_median_pident=float(np.median(pid)) if pid else np.nan,
               blast_top=", ".join(f"{k} {v}" for k, v in gcount.most_common(3)))
    rc_rows.append(row)
rc = pd.DataFrame(rc_rows)


def call(r):
    if r.frac_host_relaxed >= 0.5:
        return "host"
    if r.frac_target_id97 >= 0.5 and (r.blast_frac_target >= 0.5 or np.isnan(r.blast_frac_target)) and r.breadth_ratio >= 0.3:
        return "confirmed"
    if r.frac_target >= 0.3 and r.median_ident_target < 0.97:
        return "relative_of_target"  # same genus in the panel, but not a sequenced species
    if r.frac_other >= 0.5 and r.frac_other > r.frac_target:
        return "misassigned_neighbour"
    if r.frac_aligned < 0.3:
        return "unresolved_no_close_genome"
    return "mixed"


if len(rc):
    rc["call"] = rc.apply(call, axis=1)
    if "msa_mates" in rc:
        rc["msa_call"] = np.where(rc.target != "Renibacterium", "",
                         np.where(rc.msa_mates.fillna(0) > 0, "msa_present",
                         np.where(rc.p_msa_zero_if_all_real < 0.05, "msa_absent_decisive", "msa_absent_underpowered")))
    rc.to_csv(f"{T}/readcheck_per_sample.tsv", sep="\t", index=False, float_format="%.4g")
kchecks = {os.path.basename(f)[:-13]: open(f).read().strip() for f in glob.glob(f"{V}/readcheck/kraken/*.report_check")}

# ---------------------------------------------------------------- 3. batch
bt = pd.read_csv(f"{V}/batch/batch_check_genus.tsv", sep="\t")

# ---------------------------------------------------------------- REPORT.md
md.append("# Overnight verification: noise floor, read-level checks, batch\n")
md.append("Made by `scripts/05_summarise.py`. Every number below is in `tables/`. Raw outputs: `noise/`, `readcheck/`, `batch/`.\n")
md.append("## 1. Host noise floor at each Kraken2 confidence\n")
md.append("Certain-host reads were classified. Every bacterial call they produce is false.")
md.append("- `escaped`: real cockle reads that got past the V1.2 screen in run 1 and were removed by host_v2.")
md.append(f"- `sim`: simulated from host_v2 with 1% SNPs. Re-screening the escaped set left {recheck} mates non-host.\n")
md.append("| set | conf | pairs | bacterial pairs | floor (fraction) |\n|---|---|---|---|---|")
for _, r in nf.iterrows():
    md.append(f"| {r.set} | {r.conf} | {r.pairs:,} | {r.bacterial_pairs:,} | {r.floor_frac:.3g} |")
md.append("\nThe cleaned samples are compared with the escaped-host floor. The worst case treats every refined read as host:\n")
md.append("| conf | median bacterial fraction | median signal / worst-case noise | samples > 1× | samples > 5× |\n|---|---|---|---|---|")
for c, r in sn.iterrows():
    md.append(f"| {c} | {r.median_frac:.3g} | {r.median_ratio:.3g} | {r.share_ratio_gt1:.0%} | {r.share_ratio_gt5:.0%} |")
md.append("\n**Atlas core and common genera against the genus-specific floor** (conf 0.05, `tables/atlas_genera_vs_host_noise.tsv`):\n")
md.append("| call | genera |\n|---|---|")
for k, g in gn.groupby("host_noise_call"):
    md.append(f"| {k} | {', '.join(g.genus)} |")
top_noise = ng[(ng.set == "escaped") & (ng.conf == "0.05")].sort_values("pairs", ascending=False).head(15)
md.append("\nGenera that pure host produces most often (escaped, conf 0.05): " +
          ", ".join(f"{r.genus} ({r.pairs})" for _, r in top_noise.iterrows()) + "\n")

md.append("## 2. Read-level check\n")
bad = [s for s, v in kchecks.items() if v != "match"]
md.append(f"Kraken2 was re-run with per-read output on {len(kchecks)} samples. Reports identical to results: "
          f"{len(kchecks) - len(bad)}/{len(kchecks)}" + (f" (MISMATCH: {', '.join(bad)})" if bad else "") + ".\n")
md.append("Columns:")
md.append("- *target ≥97%*: share of checked mates that align over ≥80% of their length to a panel genome of the target, at ≥97% identity.")
md.append("- *breadth ratio*: observed genome breadth ÷ breadth expected for random reads; ≈1 means evenly spread, ≪1 means piled up.")
md.append("- *host*: share of mates that align to the cockle at ≤15% divergence.")
md.append("- *BLAST*: share of 50 reads whose best nt hit is the target.\n")
if len(rc):
    for tgt in ["Renibacterium", "Leclercia", "Arcobacteraceae", "Vibrio", "Endozoicomonas"]:
        g = rc[rc.target == tgt]
        if not len(g):
            continue
        tag = " (positive control)" if tgt in POSITIVE else ""
        md.append(f"### {tgt}{tag}\n")
        cols = "| sample | clade pairs | aligned | target ≥97% | median id | top other genus | breadth ratio | host | BLAST target | BLAST top | call |"
        extra = tgt == "Renibacterium"
        if extra:
            cols = cols[:-8] + " msa mates (exp. if all real) | call |"
        md.append(cols); md.append("|" + "---|" * (cols.count("|") - 1))
        for _, r in g.sort_values("clade_pairs", ascending=False).iterrows():
            cells = [r["sample"], f"{r.clade_pairs:,}", f"{r.frac_aligned:.0%}", f"{r.frac_target_id97:.0%}", fmt(r.get("median_ident_target")),
                     f"{r.top_other_genus} ({r.top_other_share:.0%})", fmt(r.get("breadth_ratio"), 2), f"{r.frac_host_relaxed:.0%}",
                     fmt(r.blast_frac_target, 2), r.blast_top]
            if extra:
                cells.append(f"{int(r.get('msa_mates', 0) or 0)} ({fmt(r.get('msa_expected_if_all_real'), 3)})")
            cells.append(r.call)
            md.append("| " + " | ".join(map(str, cells)) + " |")
        md.append(f"\nCalls: {dict(Counter(g.call))}\n")

md.append("## 3. Batch (flowcell) association\n")
md.append("Healthy atlas samples. Flowcell labels were shuffled within countries and within sampling locations. "
          "`batch` means detection still depends on flowcell inside the same location, or the enrichment and the "
          "within-country test agree (BH q < 0.05). Full table: `batch/batch_check_genus.tsv`.\n")
md.append("| call | genera |\n|---|---|")
for k in ["batch", "possible_batch", "no_batch_signal"]:
    g = bt[bt.batch_call == k].sort_values("n_detected", ascending=False)
    md.append(f"| {k} | {', '.join(f'{r.genus} ({r.flowcell_top})' if k != 'no_batch_signal' else r.genus for _, r in g.iterrows())} |")

md.append("\n## Combined verdict for the questioned taxa\n")
md.append("| taxon | host noise (conf 0.05) | read check | batch |\n|---|---|---|---|")
for tgt in ["Renibacterium", "Leclercia", "Arcobacteraceae", "Vibrio", "Endozoicomonas"]:
    genera = TARGET_GENERA[tgt]
    hn = "; ".join(f"{r.genus}: {r.host_noise_call}" for _, r in gn[gn.genus.isin(genera)].iterrows()) or "not core/common"
    rcv = dict(Counter(rc[rc.target == tgt].call)) if len(rc) else {}
    if tgt == "Renibacterium" and len(rc) and "msa_call" in rc:
        rcv = f"{rcv}; msa: {dict(Counter(rc[rc.target == tgt].msa_call))}"
    bb = "; ".join(f"{r.genus}: {r.batch_call}" for _, r in bt[bt.genus.isin(genera)].iterrows()) or "–"
    md.append(f"| {tgt} | {hn} | {rcv} | {bb} |")
open(f"{V}/REPORT.md", "w").write("\n".join(md) + "\n")
print("\n".join(md))
