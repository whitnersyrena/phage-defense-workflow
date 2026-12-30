#!/usr/bin/env python3
"""
STEP 07 (optional check) - compare the flank bridge against simply aligning
the viral genomes to the host assembly.

WHAT QUESTION THIS ANSWERS
  The bridge in step 05 exists because the viral genomes were identified on a
  different set of assemblies from the host side, so their names do not match.
  An obvious alternative is to skip all of that: align each viral genome
  directly to the host assembly, see which contig it lands on, and read the bin
  straight off the contig-to-bin map.

  This step costs that alternative on your own data before you commit to it. It
  aligns every viral genome to the host assembly and asks, for each prophage,
  whether the direct route would place it in a bin at all, in WHICH bin, and
  how that compares to what the bridge already decided.

WHY THE ANSWER IS USUALLY "KEEP THE BRIDGE"
  Two things to look at in the output.

  First, the host calls the direct route would LOSE. Check what quality tier
  those bins are. Losses in low-quality bins do not matter, because you should
  not be making claims from those bins anyway.

  Second, and more subtly, the direct route appears to GAIN host calls for free
  viruses, because some free viruses land inside a contig that happens to be
  binned. Look at the length columns before believing it. If a viral genome and
  the contig it matched are the same length, then that contig IS the virus, and
  the binner has placed a phage contig into a bacterial genome on the basis of
  coverage alone. That is a binning artifact, not a host assignment.

  So read this as a decision aid, not as a result. It tells you what a
  methodological shortcut would cost on your specific data.

INPUTS
  <results>/07_merged_check/votu_vs_assembly.tsv   alignments of viral genomes
                                                   to the host assembly
  <results>/01_input/{contig_to_bin.tsv, bin_meta.tsv}
  <results>/05_bridge/{votu_source_map.tsv, votu_host_map.tsv}

OUTPUTS (written into <results>/07_merged_check/)
  comparison.tsv   one row per viral genome, both routes side by side
  results.txt      everything printed to screen, saved
"""
import argparse
import os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--proj", required=True, help="results directory")
ap.add_argument("--min-qcov", type=float, default=0.9,
                help="fraction of the viral genome one host contig must cover "
                     "before the direct route counts as having recovered it "
                     "(default 0.9)")
a = ap.parse_args()

P = a.proj
S = os.path.join(P, "07_merged_check")
os.makedirs(S, exist_ok=True)

log = []


def say(t=""):
    print(t)
    log.append(str(t))


def short(b):
    """Shorten a long bin name for printing."""
    b = str(b) if isinstance(b, str) else "-"
    return b.rsplit(".", 1)[-1] if "." in b else b


# ---------------------------------------------------------------- inputs ----
hits = pd.read_csv(
    f"{S}/votu_vs_assembly.tsv", sep="\t", header=None,
    names="q s pid len qlen slen qs qe ss se ev bit".split())
c2b = pd.read_csv(f"{P}/01_input/contig_to_bin.tsv",
                  sep="\t").set_index("contig")["bin_id"]
bm = pd.read_csv(f"{P}/01_input/bin_meta.tsv", sep="\t").set_index("bin_id")
src = pd.read_csv(f"{P}/05_bridge/votu_source_map.tsv",
                  sep="\t").set_index("votu")
hm = pd.read_csv(f"{P}/05_bridge/votu_host_map.tsv", sep="\t").set_index("votu")


def covered(g):
    """Fraction of the viral genome covered by one host contig.

    Alignments are merged before measuring, so a genome hit by several
    overlapping local alignments is not counted more than once.
    """
    iv = sorted(zip(g.qs, g.qe))
    total = 0
    cs, ce = iv[0]
    for lo, hi in iv[1:]:
        if lo > ce + 1:
            total += ce - cs + 1
            cs, ce = lo, hi
        else:
            ce = max(ce, hi)
    return (total + ce - cs + 1) / g.qlen.iloc[0]


# ------------------------------------------------- one row per viral genome --
rows = []
for v in src.index:
    g = hits[hits.q == v]
    if len(g) == 0:
        best, qc = None, 0.0
    else:
        cv = g.groupby("s")[["qs", "qe", "qlen"]].apply(covered)
        best, qc = cv.idxmax(), cv.max()
    mb = c2b.get(best) if best else None
    rows.append(dict(
        votu=v,
        kind=src.loc[v, "kind"],
        viral_len=src.loc[v, "viral_len"],
        direct_contig=best,
        direct_contig_len=(g[g.s == best].slen.iloc[0] if best else None),
        qcov=round(float(qc), 2),
        direct_bin=mb,
        direct_tier=bm.loc[mb, "qual_tier"] if mb in bm.index else None,
        direct_genus=bm.loc[mb, "genus"] if mb in bm.index else None,
        bridge_bin=hm.loc[v, "top_bin"] if v in hm.index else None,
        bridge_conf=hm.loc[v, "bin_confidence"] if v in hm.index else None))

d = pd.DataFrame(rows)
d["bridge_tier"] = d.bridge_bin.map(bm.qual_tier)
d["bridge_genus"] = d.bridge_bin.map(bm.genus)
d["in_direct"] = d.qcov >= a.min_qcov
d.to_csv(f"{S}/comparison.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ report --
say("Viral genomes recovered by aligning straight to the host assembly")
say(f"(at least {a.min_qcov:.0%} of the genome covered by a single contig):")
say(d.groupby("kind").in_direct.agg(["sum", "count"]).to_string())

p = d[d.kind == "provirus"].copy()
p["bridge_ok"] = p.bridge_conf.isin(["high", "medium"])
p["direct_ok"] = p.in_direct & p.direct_bin.notna()
p["same"] = p.direct_bin == p.bridge_bin

say()
say("Prophages: does each route give a host?  (rows = bridge, cols = direct)")
say(pd.crosstab(p.bridge_ok, p.direct_ok).to_string())

lost = p[p.bridge_ok & ~p.direct_ok]
say()
say(f"HOST CALLS THE DIRECT ROUTE WOULD LOSE ({len(lost)}):")
say("  Check the tier column. Losses in low-quality bins cost you nothing,")
say("  because those bins should not carry a claim either way.")
for _, r in lost.iterrows():
    say(f"  {str(r.votu)[:40]:40s} bridge bin {short(r.bridge_bin):>4} "
        f"{str(r.bridge_tier):7s} {str(r.bridge_genus):16s} | "
        f"direct: qcov {r.qcov} bin {short(r.direct_bin)}")

dis = p[p.bridge_ok & p.direct_ok & ~p.same]
say()
say(f"BOTH ROUTES GIVE A BIN BUT DISAGREE ({len(dis)}):")
for _, r in dis.iterrows():
    say(f"  {str(r.votu)[:40]:40s} bridge {short(r.bridge_bin)} "
        f"({r.bridge_tier}, {r.bridge_genus})  direct {short(r.direct_bin)} "
        f"({r.direct_tier}, {r.direct_genus})")

gain = p[~p.bridge_ok & p.direct_ok]
say()
say(f"HOST CALLS THE DIRECT ROUTE WOULD GAIN ({len(gain)}):")
for _, r in gain.iterrows():
    say(f"  {str(r.votu)[:40]:40s} direct bin {short(r.direct_bin)} "
        f"{r.direct_tier} {r.direct_genus}")

free = d[(d.kind == "free") & d.in_direct & d.direct_bin.notna()].copy()
say()
say(f"FREE VIRUSES SITTING INSIDE A BINNED CONTIG ({len(free)}):")
say("  Read this sceptically. Compare viral_len against direct_contig_len: if")
say("  they are about the same, the contig IS the virus, and the binner has put")
say("  a phage contig into a bacterial genome on coverage alone. That is a")
say("  binning artifact, not a host assignment.")
for _, r in free.iterrows():
    same_len = ""
    try:
        if r.direct_contig_len and abs(
                float(r.viral_len) - float(r.direct_contig_len)) <= 0.02 * float(r.viral_len):
            same_len = "   <- contig and virus are the same length"
    except (TypeError, ValueError):
        pass
    say(f"  {str(r.votu)[:40]:40s} bin {short(r.direct_bin)} {r.direct_tier} "
        f"{r.direct_genus}  virus {r.viral_len} bp / contig "
        f"{r.direct_contig_len} bp{same_len}")

say()
say(f"wrote {S}/comparison.tsv and {S}/results.txt")
with open(f"{S}/results.txt", "w") as fh:
    fh.write("\n".join(log) + "\n")
