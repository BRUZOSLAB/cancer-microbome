# ------------------------------------------------------------------------------
# audit.py
# Purpose: Independent audit of the 2026-10-13 metadata update: 18 checks
#          re-derived from the files (PASS/FAIL).
# Inputs:  Project tree under $COCKLE_ROOT (manifests, results, results_v2,
#          verification_v3, atlas).
# Outputs: PASS/FAIL lines on stdout.
# Run:     cd "$COCKLE_ROOT" && python <repo>/read-level/01_data_preparation/metadata_update_20261013/audit.py
# Note:    Written for the tree as it was on 2026-10-13, before results_v2 was merged into results.
# ------------------------------------------------------------------------------
"""Second, independent check of the 2026-10-13 metadata update. Re-derives everything
from the files themselves. Prints PASS/FAIL per check."""
import os, re, gzip, subprocess, polars as pl
from pathlib import Path
A = Path("."); ok = True
TOK = re.compile(rb"(?<![A-Za-z0-9_])BNg14(?![A-Za-z0-9])")
# historical records (what ran, under the old name) and untouched provider sources
HIST = ("logs/", "slurm_logs/", "atlas/.previous/", "manifests/.backup", "verification_v3/logs/",
        "results/pipeline_info", "verification_v3/manifests/", "work", "alicia_bundle/", "quarantine/",
        "results_v2/provenance/node_logs/", "cockle-microbiome/.nextflow.log", "sample_info .csv")
norm = lambda p: p[2:] if p.startswith("./") else p
corr = [l.split("\t") for l in Path("manifests/sample_corrections.tsv").read_text().splitlines() if l and not l.startswith("#")][1:]
FOOT = [c[1] for c in corr if c[2] == "F"]
def check(name, cond, detail=""):
    global ok; ok &= bool(cond); print(f"{'PASS' if cond else 'FAIL'}  {name}  {detail}")

# A. no live file still named BNg14
old_named = [str(p) for p in Path(".").rglob("*BNg14*") if "ENCE16_BNg14" not in p.name]
live = [p for p in old_named if not norm(p).startswith(HIST)]
check("A  no live file keeps the old name", not live, f"{len(old_named)} old-named files, all in historical dirs" if not live else live[:5])
# B. token in live text files: only run records (commands/paths), never a data key
hits = subprocess.run(["grep", "-rlIP", r"(?<![A-Za-z0-9_])BNg14(?![A-Za-z0-9])", ".", "--exclude-dir=work", "--exclude-dir=work_bamfetch",
                       "--exclude-dir=work_stats", "--exclude-dir=fastq", "--exclude-dir=kraken2_db", "--exclude-dir=reference"],
                      capture_output=True, text=True).stdout.splitlines()
live_hits = [norm(h) for h in hits if not norm(h).startswith(HIST)]
RECORD = re.compile(r"(\.log|\.fastp\.json|\.dedup\.json|\.fastp\.html|refine\.fastp\.json|kaiju\.(species|phylum)\.tsv|sample_info \.csv|"
                    r"ENA ScubaCancers|ena_metadata\.tsv|sample_corrections\.tsv|project_log\.md|CHANGELOG\.md|RENAMES\.md|"
                    r"README\.md|METHODS\.md|statistics\.md|burst_execution\.md|test_ena_metadata\.py|build_ena_metadata\.py|"
                    r"aggregate_counts\.py|STALE_.*\.md|human_removal_vs_contaminants/tables/human_removal_outliers\.tsv)$")
unexpected = [h for h in live_hits if not RECORD.search(h)]
check("B  old name left only in run records, docs and the ENA link", not unexpected,
      f"{len(live_hits)} live files mention it" if not unexpected else unexpected[:10])
# C. compressed tables regenerated today carry no old key
gzs = ["verification_v3/confirmation/blast_reads.tsv.gz", "verification_v3/confirmation_kaiju/blast_reads.tsv.gz"]
check("C  regenerated .gz tables carry no old key", all(not TOK.search(gzip.open(g).read()) for g in gzs))
# D/E. tissue and site consistent in every metadata table
tabs = {"ena_metadata": ("manifests/ena_metadata.tsv", "tissue_code", "F"),
        "results_v2 sample_metadata": ("results_v2/09_tables/sample_metadata.tsv", "tissue", "F"),
        "results sample_metadata": ("results/09_tables/sample_metadata.tsv", "tissue", "F"),
        "atlas samples": ("atlas/tables/samples.tsv", "tissue", "foot"),
        "human-removal per_sample": ("human_removal_vs_contaminants/tables/per_sample_human_removal_and_contaminants.tsv", "tissue_name", "foot")}
for n, (f, col, want) in tabs.items():
    t = pl.read_csv(f, separator="\t", infer_schema_length=0)
    got = t.filter(pl.col("sample_code").is_in(FOOT))[col].to_list()
    check(f"D  28 samples are foot in {n}", len(got) == 28 and set(got) == {want}, f"{len(got)} rows {sorted(set(got))}")
    b = t.filter(pl.col("sample_code") == "ENCE16_BNg14")
    loc = [c for c in ("location_name", "location_code") if c in t.columns]
    detail = b.select([col] + loc + [c for c in ("sampling_year",) if c in t.columns]).rows() if b.height else "MISSING"
    check(f"E  ENCE16_BNg14 present once in {n}", b.height == 1 and t.filter(pl.col("sample_code") == "BNg14").height == 0, str(detail))
# F. the same 563 codes everywhere
man = set(pl.read_csv("manifests/sample_name_map.csv")["sample_code"]) | set(pl.read_csv("manifests/skipped_bam_only.tsv", separator="\t")["sample_code"])
sets = {"manifests": man,
        "ena_metadata": set(pl.read_csv("manifests/ena_metadata.tsv", separator="\t", infer_schema_length=0)["sample_code"]),
        "results_v2 09": set(pl.read_csv("results_v2/09_tables/sample_metadata.tsv", separator="\t", infer_schema_length=0)["sample_code"]),
        "results 09": set(pl.read_csv("results/09_tables/sample_metadata.tsv", separator="\t", infer_schema_length=0)["sample_code"]),
        "v3 units/samples": set(Path("verification_v3/units/samples.txt").read_text().split()),
        "v3 confirmation": set(pl.read_csv("verification_v3/confirmation/confirmation_long.tsv", separator="\t", infer_schema_length=0)["sample"]) | {"PACE17_428F", "PACE17_458F"},
        "refined stats files": {p.name[:-len(".refine.stats.tsv")] for p in Path("results_v2/04_refined").glob("*.refine.stats.tsv")},
        "kraken2 reports v2": {p.name[:-len(".kraken2.report")] for p in Path("results_v2/05_kraken2").glob("*.kraken2.report")}}
check("F  the same 563 sample codes in every source", all(s == man for s in sets.values()) and len(man) == 563,
      {k: (len(v), sorted(v ^ man)[:3]) for k, v in sets.items() if v != man} or "all equal")
# G. every renamed file exists under its new name
ren = [l.split("\t") for l in Path("logs/metadata_update_20261013/renames.tsv").read_text().splitlines()]
# a file whose sample key was edited (original kept) or that was regenerated may differ in size
edited = {str(p.relative_to("logs/metadata_update_20261013/originals")) for p in Path("logs/metadata_update_20261013/originals").rglob("*") if p.is_file()}
bad = [b for a, b, sz in ren if not Path(b).exists() or Path(a).exists()
       or (str(Path(b).stat().st_size) != sz and b not in edited)]
check("G  97 renamed files exist; sizes unchanged except the edited/regenerated ones",
      len(ren) == 97 and not bad, bad[:5] or f"{sum(b in edited for _, b, _ in ren)} edited/regenerated")
# H. checksum manifest for the renamed sample verifies
r = subprocess.run("grep ENCE16_BNg14 MD5SUMS.slurm-105 | sed 's#  \\./#  ../#' | md5sum -c --quiet -", shell=True, cwd="results_v2/provenance", capture_output=True, text=True)
check("H  results_v2 checksums of the renamed sample verify", r.returncode == 0, r.stdout.strip()[:200])
# I. atlas healthy samples and groups
s = pl.read_csv("atlas/tables/samples.tsv", separator="\t", infer_schema_length=0)
check("I  atlas: 462 healthy samples; foot 438, mantle 17, haemolymph 6, unassigned 1",
      s.height == 462 and dict(s.group_by("tissue").len().iter_rows()) == {"foot": 438, "mantle": 17, "haemolymph": 6, "unassigned": 1})
# J. run accessions of the 28 match the provider's table (in corrections notes) and our manifests
acc = dict(pl.read_csv("manifests/sample_name_map.csv").select("sample_code", "run_accession").unique().iter_rows())
acc |= dict(pl.read_csv("manifests/skipped_bam_only.tsv", separator="\t").select("sample_code", "run_accession").iter_rows())
mism = [c[1] for c in corr if re.search(r"run (ERR\d+)", c[6]) and acc.get(c[1]) != re.search(r"run (ERR\d+)", c[6]).group(1)]
check("J  provider run accessions match our manifests (29)", not mism and len(corr) == 29, mism)
print("\nOVERALL:", "ALL PASS" if ok else "SOMETHING FAILED")
