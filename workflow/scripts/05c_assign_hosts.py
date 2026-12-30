#!/usr/bin/env python3
"""
STEP 05c - decide which bin (which genome) hosts each prophage.

WHAT IT DOES
  Step 05a cut the host DNA flanking each prophage. Step 05b aligned those
  flanks to the host assembly. This step turns those alignments into a host
  call, with an explicit confidence label.

HOW THE CALL IS MADE
  Support is added up PER BIN, not per contig. A draft genome is spread over
  many contigs, so two contigs of the same bin both matching one flank is
  corroboration, not a conflict. Adding up at contig level would make every
  well-recovered host look ambiguous.

  The weight is aligned base pairs. Percent identity is deliberately NOT used
  as a weight, because the alignment step already required high identity and
  the remaining spread reflects how polished the assembly is, not whether this
  is the right genome.

AMBIGUITY IS REPORTED, NOT RESOLVED
  Flanking regions can contain ribosomal RNA operons, transposases and other
  repeated sequence that matches several genomes equally well. So every virus
  gets bin_share - the fraction of its aligned bases that landed on the winning
  bin - and a label:

    high        share >= 0.80 and at least 1000 bp on the winning bin
    medium      share >= 0.50
    ambiguous   below that; the flank matches several genomes comparably, so
                this is not a host call and must not be used as one

  There is a second, separate label for taxonomy (top_genus, taxon_confidence),
  because sibling bins of the same organism often split the bin-level support
  while agreeing completely on the genus. That is why more viruses can be
  placed at taxon level than at bin level.

AN INDEPENDENT CHECK, IF YOU HAVE GROUP LABELS
  If a sample sheet with an expected_genus column is supplied, the script
  compares each host call against the genus expected for the sample the virus
  came from. The alignment never sees which sample a contig came from, so
  agreement here is genuine independent evidence that the bridge works. This is
  optional and is skipped if no sample sheet is given.

INPUTS
  <results>/05_bridge/votu_source_map.tsv
  <results>/05_bridge/flanks_vs_assembly.raw.tsv
  <results>/01_input/{contig_to_bin.tsv, bin_meta.tsv, contig_tax.tsv}

OUTPUTS (written into <results>/05_bridge/)
  votu_host_map.tsv       one row per prophage: winning bin, genus, shares,
                          confidence labels
  votu_host_support.tsv   the full per-bin evidence behind each call
  bridge_results.txt      everything printed to screen, saved

PARAMETERS
  --min-aln  shortest single alignment to count (default 300 bp). Shorter hits
             are mostly repeats.
  --min-bp   total aligned bases needed on the winning bin for a high-confidence
             call (default 1000).

REMEMBER
  Only integrated prophages get a host from this step. Free viruses have no
  flanking host DNA and are not in these tables at all, so a statement like
  "phages of genus X" based on this file alone covers prophages only.
"""
import argparse, collections, csv, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("--proj", required=True,
                help="results directory")
ap.add_argument("--samples", default=None,
                help="optional sample sheet (TSV). If it has the columns "
                     "`sample` and `expected_genus`, every host call is "
                     "checked against the genus expected for the sample the "
                     "virus came from. The alignment never sees which sample "
                     "a contig came from, so this is an independent check.")
ap.add_argument("--min-aln", type=int, default=300,
                help="ignore a flank HSP shorter than this many bp (default 300)")
ap.add_argument("--min-bp", type=int, default=1000,
                help="bp on the winning bin required for 'high' (default 1000)")
a = ap.parse_args()

P = a.proj
BR = os.path.join(P, "05_bridge")
log = []


def say(s=""):
    print(s)
    log.append(s)


def read_tsv(path, required=True):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        if required:
            sys.exit(f"missing or empty input: {path}")
        return []
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t")) if lines else []


def short_bin(b):
    """Shorten a long bin name for printing.

    Binners name bins things like <assembly>.metabat2.14, where everything
    before the last dot is identical for every bin and only costs screen width.
    """
    b = str(b or "-")
    return b.rsplit(".", 1)[-1] if "." in b else b


# ------------------------------------------------------------------- reference
src = {r["votu"]: r for r in read_tsv(f"{BR}/votu_source_map.tsv")}
contig_to_bin = {r["contig"]: r["bin_id"]
                 for r in read_tsv(f"{P}/01_input/contig_to_bin.tsv")}
bins = {r["bin_id"]: r for r in read_tsv(f"{P}/01_input/bin_meta.tsv")}
contig_tax = {r["contig"]: r for r in read_tsv(f"{P}/01_input/contig_tax.tsv",
                                               required=False)}

say(f"vOTUs in source map: {len(src)} "
    f"({sum(1 for r in src.values() if r['kind'] == 'provirus')} provirus, "
    f"{sum(1 for r in src.values() if r['kind'] == 'free')} free)")
say(f"host assembly: {len(contig_to_bin):,} binned contigs in {len(bins)} bins")

# ----------------------------------------------------------------- flank hits
cols = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"]
raw = f"{BR}/flanks_vs_assembly.raw.tsv"
if not os.path.exists(raw):
    sys.exit(f"missing {raw} -- run pipeline/05b_blast.sh")

# votu -> bin -> aligned bp ; votu -> contig -> aligned bp
genus_bp = collections.defaultdict(lambda: collections.Counter())
species_bp = collections.defaultdict(lambda: collections.Counter())
bin_bp = collections.defaultdict(lambda: collections.Counter())
contig_bp = collections.defaultdict(lambda: collections.Counter())
unbinned_bp = collections.Counter()
n_hsp = n_kept = 0
with open(raw) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) < len(cols):
            continue
        r = dict(zip(cols, p))
        n_hsp += 1
        aln = int(r["length"])
        if aln < a.min_aln:
            continue
        n_kept += 1
        votu = r["qseqid"].rsplit("|", 1)[0]
        subj = r["sseqid"]
        contig_bp[votu][subj] += aln
        b = contig_to_bin.get(subj)
        if b:
            bin_bp[votu][b] += aln
            bm = bins.get(b, {})
            if bm.get("genus"):
                genus_bp[votu][bm["genus"]] += aln
            if bm.get("species"):
                species_bp[votu][bm["species"]] += aln
        else:
            unbinned_bp[votu] += aln

say(f"flank HSPs: {n_hsp} total, {n_kept} at >= {a.min_aln} bp")

# -------------------------------------------------------------------- the call
rows, support = [], []
for votu, meta in src.items():
    if meta["kind"] != "provirus":
        continue
    if int(meta.get("flank_used_bp") or 0) == 0:
        rows.append(dict(votu=votu, source_contig=meta["source_contig"],
                         sample=meta["sample"], top_bin="", genus="", species="",
                         completeness="", top_bin_bp=0, bin_share="",
                         n_bins_hit=0, unbinned_bp=0, bin_confidence="no_flank",
                         top_genus="", genus_share="", top_species="",
                         species_share="", taxon_confidence="no_flank",
                         sibling_bins="", contig_genus=""))
        continue

    bb = bin_bp.get(votu, collections.Counter())
    ub = unbinned_bp.get(votu, 0)

    # genus from host-assembly contig taxonomy, weighted by aligned bp. Works even
    # when nothing the flank hits was binned.
    gw = collections.Counter()
    for c, bp in contig_bp.get(votu, {}).items():
        g = (contig_tax.get(c, {}) or {}).get("genus", "")
        if g:
            gw[g] += bp
    contig_genus = gw.most_common(1)[0][0] if gw else ""

    if not bb:
        rows.append(dict(votu=votu, source_contig=meta["source_contig"],
                         sample=meta["sample"], top_bin="", genus="", species="",
                         completeness="", top_bin_bp=0, bin_share="",
                         n_bins_hit=0, unbinned_bp=ub,
                         bin_confidence="unbinned_only", top_genus="",
                         genus_share="", top_species="", species_share="",
                         taxon_confidence="unbinned_only", sibling_bins="",
                         contig_genus=contig_genus))
        continue

    top_bin, top_bp = bb.most_common(1)[0]
    total_binned = sum(bb.values())
    share = top_bp / total_binned if total_binned else 0.0
    if share >= 0.80 and top_bp >= a.min_bp:
        conf = "high"
    elif share >= 0.50:
        conf = "medium"
    else:
        conf = "ambiguous"
    bm = bins.get(top_bin, {})

    # the same support, aggregated over sibling bins of one organism
    def taxon_call(counter):
        if not counter:
            return "", 0.0, 0
        name, bp = counter.most_common(1)[0]
        tot = sum(counter.values())
        return name, (bp / tot if tot else 0.0), bp

    top_genus, g_share, g_bp = taxon_call(genus_bp.get(votu))
    top_species, s_share, _ = taxon_call(species_bp.get(votu))
    if top_genus and g_share >= 0.80 and g_bp >= a.min_bp:
        tconf = "high"
    elif top_genus and g_share >= 0.50:
        tconf = "medium"
    elif top_genus:
        tconf = "ambiguous"
    else:
        tconf = "no_genus"

    # sibling bins: other bins hit that share the winning genus. Their presence
    # is why bin_share can be ~0.5 while the organism is not in doubt.
    sibs = [b for b in bb
            if b != top_bin and bins.get(b, {}).get("genus", "") == top_genus
            and top_genus]

    rows.append(dict(votu=votu, source_contig=meta["source_contig"],
                     sample=meta["sample"], top_bin=top_bin,
                     genus=bm.get("genus", ""), species=bm.get("species", ""),
                     completeness=bm.get("completeness", ""),
                     top_bin_bp=top_bp, bin_share=round(share, 3),
                     n_bins_hit=len(bb), unbinned_bp=ub, bin_confidence=conf,
                     top_genus=top_genus, genus_share=round(g_share, 3),
                     top_species=top_species, species_share=round(s_share, 3),
                     taxon_confidence=tconf,
                     sibling_bins=len(sibs), contig_genus=contig_genus))
    for b, bp in bb.most_common():
        support.append(dict(votu=votu, bin_id=b,
                            genus=bins.get(b, {}).get("genus", ""),
                            species=bins.get(b, {}).get("species", ""),
                            aligned_bp=bp,
                            share=round(bp / total_binned, 3) if total_binned else ""))

rows.sort(key=lambda r: (r["taxon_confidence"] != "high",
                         r["taxon_confidence"] != "medium",
                         -int(r["top_bin_bp"] or 0)))

with open(f"{BR}/votu_host_map.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
if support:
    with open(f"{BR}/votu_host_support.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(support[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(support)

# ---------------------------------------------------------------------- report
say()
say("== provirus host assignment, from flanking chromosome ==")
ORDER = ("high", "medium", "ambiguous", "unbinned_only", "no_flank", "no_genus")
bconf = collections.Counter(r["bin_confidence"] for r in rows)
tconf = collections.Counter(r["taxon_confidence"] for r in rows)
say(f"  {'':<16} {'bin-level':>10} {'taxon-level':>12}")
for c in ORDER:
    if bconf.get(c) or tconf.get(c):
        say(f"  {c:<16} {bconf.get(c, 0):>10} {tconf.get(c, 0):>12}")
usable = [r for r in rows if r["bin_confidence"] in ("high", "medium")]
tusable = [r for r in rows if r["taxon_confidence"] in ("high", "medium")]
say(f"  usable for a per-BIN join:   {len(usable)} of {len(rows)} proviruses")
say(f"  usable for a per-TAXON claim: {len(tusable)} of {len(rows)} proviruses")
say("  (taxon-level is higher because sibling bins of one organism split the")
say("   bin-level support; see sibling_bins in votu_host_map.tsv)")

if tusable:
    say()
    say("  vOTU                                  bin  sib  host"
        "                        bin_sh  tax_sh")
    for r in tusable:
        who = (r["top_species"] or r["top_genus"] or "(unclassified)")[:24]
        b = short_bin(r["top_bin"])
        say(f"  {r['votu'][:36]:<36} {b:>4}  {r['sibling_bins']:>3}  "
            f"{who:<24} {r['bin_share']:>6}  {r['genus_share']:>6}")

    say()
    say("  hosts carrying a prophage (taxon-level calls, high+medium):")
    byhost = collections.Counter(
        (r["top_species"] or r["top_genus"] or "(unclassified)") for r in tusable)
    for g, n in byhost.most_common():
        say(f"    {g:<28} {n} provirus vOTU(s)")

# ---- optional check: does the host call match an expected genus? ------------
# If the sample sheet supplies an expected genus for a sample, compare each
# host call against it. The alignment has no access to which sample a contig
# came from, so agreement here is independent evidence that the bridge works.
# Samples with no expected genus (deliberately diverse ones, for example) are
# simply skipped.
EXPECT = {}
if a.samples and os.path.exists(a.samples):
    for r in read_tsv(a.samples, required=False):
        g = (r.get("expected_genus") or "").strip()
        if g and g not in {"-", "NA", "none"}:
            EXPECT[(r.get("sample") or "").strip()] = g

if EXPECT:
    say()
    say("== check: host call vs the genus expected for that sample ==")
    agree = dis = 0
    dis_rows = []
    for r in tusable:
        exp = EXPECT.get(r["sample"])
        if not exp:
            continue
        if r["top_genus"] == exp:
            agree += 1
        else:
            dis += 1
            dis_rows.append((r, exp))
    checked = agree + dis
    if checked:
        say(f"  {agree} of {checked} prophages from samples with an expected "
            f"genus have a host of that genus")
        for r, exp in dis_rows:
            say(f"    mismatch: {r['votu'][:40]} from {r['sample']} -> "
                f"{r['top_genus']} (expected {exp})")
        say("  The alignment has no access to the sample of origin, so agreement")
        say("  here is independent evidence that the bridge is working.")
    else:
        say("  no prophages from samples with an expected genus; nothing to check")

# bin-confident but the bin carries no genus label: usable for the per-bin
# join, not nameable in prose. Do not let these vanish between the two tables.
nog = [r for r in rows if r["taxon_confidence"] == "no_genus"
       and r["bin_confidence"] in ("high", "medium")]
if nog:
    say()
    say(f"  {len(nog)} have a confident BIN but the bin has no genus assignment. "
        "They count")
    say("  toward the per-bin join and cannot be named in prose:")
    for r in nog:
        b = "bin " + short_bin(r["top_bin"])
        say(f"    {r['votu'][:44]:<44} {b:<8} "
            f"{r['species'] or r['contig_genus'] or '(no taxonomy)'}")

amb = [r for r in rows if r["taxon_confidence"] == "ambiguous"]
if amb:
    say()
    say(f"  {len(amb)} ambiguous: the flank matches several genomes comparably. "
        "Not a host call.")
    for r in amb[:8]:
        say(f"    {r['votu'][:48]:<48} {r['n_bins_hit']} bins, "
            f"top genus share {r['genus_share']}")

ubo = [r for r in rows if r["bin_confidence"] == "unbinned_only"]
if ubo:
    say()
    say(f"  {len(ubo)} hit only unbinned contigs -- genus from contig "
        "taxonomy, no bin, so excluded from per-bin work:")
    for r in ubo:
        say(f"    {r['votu'][:48]:<48} {r['contig_genus'] or '(no taxonomy)'}")

say()
say("NOTE: free viruses are not in these tables at all. They have no")
say("flanking chromosome, so this route gives them no host. Their host can")
say("only come from CRISPR spacer matches in step 06. A statement of the")
say("form: phages of genus X, based on this file alone, covers integrated")
say("prophages only.")
say()
say(f"wrote {BR}/votu_host_map.tsv, votu_host_support.tsv")

with open(f"{BR}/bridge_results.txt", "w") as fh:
    fh.write("\n".join(log) + "\n")
