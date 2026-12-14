#!/usr/bin/env python3
# ------------------------------------------------------------------------------
# make_fig_sample_flow.py
# Purpose: vertical sample composition for half a widescreen slide.
# Inputs:  see the description below
# Outputs: see the description below
# Run:     source read-level/config/paths.env && cd "$COCKLE_ROOT/analysis_20261016/H_talk" && python make_fig_sample_flow.py
# Note:    Deploy first: copy this file to $COCKLE_ROOT/analysis_20261016/H_talk/make_fig_sample_flow.py
# Note:    (paths are relative to that folder; see 06_post_analysis/README.md).
# ------------------------------------------------------------------------------
"""make_fig_sample_flow.py - vertical sample composition for half a widescreen slide.

Top to bottom: all libraries, animal status, sample type with handling and library prep, then what each set is used for.
Fixed size of 6.4 x 5.7 in on a transparent background, with no bbox trimming, so fonts keep their point size in PowerPoint.
Colour has one job, library prep, in the same blue and orange as tissue_vs_cancer_spain.
Input: C_contam_misassign/tables/samples_all.tsv.
"""
import sys
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "atlas"))
sys.dont_write_bytecode = True
import make_atlas as ma  # noqa: E402  (palette)

NATIVE, WGA = ma.SERIES[0], ma.SERIES[1]
DARK, PANEL, WHITE = "#1f242b", "#eeede8", "#ffffff"
W, H = 64, 57                                     # data units are 0.1 in
LINE = dict(color=ma.MUTED, lw=1.0, solid_capstyle="round", zorder=1)

s = pd.read_csv(HERE.parent / "C_contam_misassign/tables/samples_all.tsv", sep="\t", keep_default_na=False)
h, t, o = s[s.group == "healthy"], s[s.group == "tumour"], s[s.group == "host"]
tum = pd.concat([t, o])
prep = lambda d: (int((d.dna_prep == "native").sum()), int((d.dna_prep == "wga").sum()))
assert len(h) + len(tum) == len(s) == 563 and s.sample_code.is_unique
assert set(h.individual).isdisjoint(tum.individual)
paired = sorted(set(t.individual) & set(o.individual))
ts = o[o.individual.isin(paired)].groupby("pair_tier").size()
assert ts.sum() == len(paired)
countries = s.country_name.value_counts()
COUNTRY = ", ".join(f"{k.replace('United Kingdom', 'UK')} {v}" for k, v in countries.items())

LEAF = [dict(label="Foot", d=h[h.tissue == "healthy_foot"], how="dissected, frozen"),
        dict(label="Mantle", d=h[h.tissue == "healthy_mantle"], how="dissected, frozen"),
        dict(label="Hemolymph", d=h[h.tissue == "healthy_haemolymph"], how="syringe, RNAlater"),
        dict(label="Host tissue", d=o, how="dissected, frozen"),
        dict(label="Tumor\nhemolymph", d=t, how="syringe, RNAlater")]
XL = [0, 12.6, 25.2, 39.4, 52.3]
LW = 11.7
no_tissue = len(h) - sum(len(c["d"]) for c in LEAF[:3])
host_mix = o.tissue_name.str.replace(" muscle", "").value_counts()
assert dict(host_mix) == {"foot": 20, "adductor": 11, "mantle": 9}   # printed as text in the host box

fig = plt.figure(figsize=(W / 10, H / 10))
fig.patch.set_alpha(0)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W)
ax.set_ylim(0, H)
ax.axis("off")


def box(x0, y0, w, h_, fc, ec="none", z=2):
    ax.add_patch(FancyBboxPatch((x0 + .35, y0 + .35), w - .7, h_ - .7, boxstyle="round,pad=0.35,rounding_size=0.7",
                                fc=fc, ec=ec, lw=0.9, zorder=z))


def tx(x, y, text, size=10, weight="normal", color=ma.INK, ha="left", va="center", **kw):
    ax.text(x, y, text, fontsize=size, fontweight=weight, color=color, ha=ha, va=va, zorder=4, **kw)


# all libraries
box(0, 48.4, W, 8.5, DARK)
tx(1.6, 52.6, f"{len(s)}", 28, "bold", WHITE)
tx(12.4, 54.95, "libraries, one per sample", 11, "bold", WHITE)
tx(12.4, 53.05, f"{s.individual.nunique()} cockles, {s.country_name.nunique()} countries, {s.location_name.nunique()} sites, "
   f"{s.sampling_year.min()}–{s.sampling_year.max()}", 10, color=WHITE)
tx(12.4, 50.45, COUNTRY.replace("Norway", "\nNorway"), 8.3, color="#d5d4cd", linespacing=1.25)

# animal status
XG = [(0, 36.9), (39.4, W)]
GROUPS = [("Healthy cockles", h), ("Cockles with cancer (BTN)", tum)]
ax.plot([W / 2, W / 2], [48.4, 47.5], **LINE)
ax.plot([sum(XG[0]) / 2, sum(XG[1]) / 2], [47.5, 47.5], **LINE)
for (a, b), (lab, d) in zip(XG, GROUPS):
    c = (a + b) / 2
    ax.plot([c, c], [47.5, 46.6], **LINE)
    box(a, 41.4, b - a, 5.2, PANEL)
    tx(c, 45.2, lab, 10.5, "bold", ha="center")
    tx(c, 42.9, f"{len(d)} libraries, {d.individual.nunique()} animals", 9.5, color=ma.INK2, ha="center")

# sample type, handling and prep
TOP, BOT = 39.6, 22.4
for (a, b), idx in zip(XG, ([0, 1, 2], [3, 4])):
    c = (a + b) / 2
    cs = [XL[i] + LW / 2 for i in idx]
    ax.plot([c, c], [41.4, 40.5], **LINE)
    ax.plot([cs[0], cs[-1]], [40.5, 40.5], **LINE)
    for x in cs:
        ax.plot([x, x], [40.5, TOP], **LINE)
for x0, c in zip(XL, LEAF):
    n = len(c["d"])
    nat, wga = prep(c["d"])
    m = x0 + LW / 2
    box(x0, BOT, LW, TOP - BOT, WHITE, ma.AXIS)
    for i, part in enumerate(c["label"].split("\n")):
        tx(m, 37.6 - i * 1.45, part, 10, "bold", ha="center", va="baseline")
    tx(m, 32.9, f"{n}", 22, "bold", ha="center")
    if c["label"] == "Host tissue":
        tx(m, 29.4, "20 foot, 9 mantle\n11 adductor", 8, color=ma.INK2, ha="center", linespacing=1.15)
    tx(m, 26.9, c["how"], 8, color=ma.INK2, ha="center")
    bx, bw, by = x0 + 0.9, LW - 1.8, 24.8
    nw = bw * nat / n
    if nat:
        ax.add_patch(Rectangle((bx, by), nw - (0.1 if wga else 0), 0.95, fc=NATIVE, ec="none", zorder=3))
    if wga:
        ax.add_patch(Rectangle((bx + nw + (0.1 if nat else 0), by), bw - nw - (0.1 if nat else 0), 0.95, fc=WGA, ec="none", zorder=3))
    if nat and wga:
        tx(bx, 23.75, f"{nat}", 9, "bold")
        tx(bx + bw, 23.75, f"{wga}", 9, "bold", ha="right")
    else:
        tx(m, 23.75, f"all {'native' if nat else 'WGA'}", 8.6, ha="center")

# what each set is used for
Y1, Y0 = 21.0, 7.9
foot_x, haem_x = XL[0] + LW / 2, XL[2] + LW / 2
for x in (foot_x, haem_x, XL[3] + LW / 2, XL[4] + LW / 2):
    ax.plot([x, x], [BOT, Y1], **LINE)
box(0, Y0, 24.3, Y1 - Y0, PANEL)
tx(1.3, 19.6, "Healthy atlas", 10.5, "bold")
tx(1.3, 13.9, f"{len(LEAF[0]['d'])} healthy foot\nEach genus sorted by\nhow it behaves, because\nno blanks were sequenced", 9, color=ma.INK2, linespacing=1.3, va="center")
box(25.2, Y0, 11.7, Y1 - Y0, PANEL)
tx(26.1, 19.6, "Control", 10.5, "bold")
tx(26.1, 13.5, f"{len(LEAF[2]['d'])} healthy\nhemolymph,\nsame sample\ntype, no cancer\n(2 sites)", 8.6, color=ma.INK2, linespacing=1.3, va="center")
box(39.4, Y0, W - 39.4, Y1 - Y0, PANEL)
tx(40.7, 19.6, f"{len(paired)} tumor–host pairs", 10.5, "bold")
TIER = [("1", "both native, host foot"), ("2", "both native, other tissue"), ("3", "both WGA"), ("4", "native vs WGA in pair")]
for i, (k, lab) in enumerate(TIER):
    yy = 17.5 - i * 1.8
    tx(42.8, yy, f"{ts[k]}", 10, "bold", ha="right")
    tx(43.6, yy, lab, 9, color=ma.INK)
tx(40.7, 9.2, f"same animal; {len(t) - len(paired)} tumors, {len(o) - len(paired)} hosts unpaired", 8, color=ma.INK2)

# key and notes
ax.add_patch(Rectangle((0.2, 5.3), 2.1, 1.0, fc=NATIVE, ec="none"))
tx(2.8, 5.8, f"native library ({prep(s)[0]})", 9, color=ma.INK2)
ax.add_patch(Rectangle((20.2, 5.3), 2.1, 1.0, fc=WGA, ec="none"))
tx(22.8, 5.8, f"whole-genome amplified, WGA ({prep(s)[1]})", 9, color=ma.INK2)
irish = int((s.country_name == "Ireland").sum())
tx(0.2, 2.4, f"All animals held 48 h in tanks first. Irish sites ({irish} libraries) used 70% ethanol instead of frozen or RNAlater.\n"
   f"{no_tissue} healthy library has no tissue label. Data: Bruzos et al. 2023, PRJEB58149.", 7.8, color=ma.INK2, linespacing=1.3)

out = HERE / "figures"
fig.savefig(out / "sample_flow_slide.png", dpi=600, transparent=True)
fig.savefig(out / "sample_flow_slide.svg", transparent=True)
rows = [("all", "libraries", len(s)), ("all", "animals", s.individual.nunique()), ("healthy", "libraries", len(h)), ("cancer", "libraries", len(tum)),
        ("cancer", "animals", tum.individual.nunique()), ("pairs", "total", len(paired)), ("healthy", "no tissue label", no_tissue)]
rows += [(c["label"].replace("\n", " "), "native", prep(c["d"])[0]) for c in LEAF] + [(c["label"].replace("\n", " "), "WGA", prep(c["d"])[1]) for c in LEAF]
rows += [("host tissue", k, int(v)) for k, v in host_mix.items()] + [("pairs", f"tier {k}", int(ts[k])) for k, _ in TIER]
rows += [("country", k, int(v)) for k, v in countries.items()]
t_out = pd.DataFrame(rows, columns=["set", "item", "n"])
t_out.to_csv(out / "sample_flow_slide.tsv", sep="\t", index=False)
print(t_out.to_string(index=False))
