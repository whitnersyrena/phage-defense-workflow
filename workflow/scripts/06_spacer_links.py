#!/usr/bin/env python3
"""
STEP 06 - match CRISPR spacers to viral genomes: host prediction and
within-genome arms race.

WHY THIS STEP IS THE STRONGEST EVIDENCE THE WORKFLOW PRODUCES
  A CRISPR array is a record of past infections. When a bacterium survives a
  phage attack it stores a short piece of that phage's DNA, called a spacer, in
  its own genome. So a spacer that matches a virus is direct physical evidence
  that this bacterial lineage encountered that virus.

  That makes it qualitatively better evidence than any abundance correlation.
  A correlation across samples is affected by sequencing depth, community
  composition and assembly quality. A spacer match is a single observation
  inside one genome: this array, in this bin, carries a spacer matching this
  virus. Depth affects whether you SEE it; it never affects whether it is true.

  The strongest possible result is when all of this lands in one genome:

      a CRISPR array in bin X
      + a prophage whose host step 05 independently called bin X
      (+ that prophage carrying an anti-CRISPR against that array's subtype)
      = an arms race inside a single genome

  Those two routes share no evidence - one is alignment of flanking
  chromosome, the other is spacer content - so agreement between them is
  meaningful.

IT IS ALSO THE ONLY HOST ROUTE FOR FREE VIRUSES
  Step 05 assigns hosts from flanking chromosome, which free (non-integrated)
  viruses do not have. Spacer matching is the only way they get a host here.
  Expect this to work for only a small fraction of them: it requires that
  someone's CRISPR array happens to have recorded that particular virus.

THE FILTER, AND WHY IT IS STRICT
  A real protospacer match is nearly exact across nearly the whole spacer. The
  raw alignment table is deliberately permissive (see step 05b) so that the
  threshold can be changed here without re-running the alignment. Defaults
  require high identity, near-full spacer coverage and at most one mismatch.
  Most raw hits are lost to coverage, not identity - short-word alignment will
  match 13 bases of a 35 base spacer, and that is noise.

CONFIDENCE LABELS YOU MUST KEEP WHEN REPORTING
  subtype_provenance   Where the array's CRISPR-Cas subtype came from:
                       confident (a confidently predicted operon), putative
                       (an operon the caller declined to commit to), or
                       repeat_only (inferred from repeat sequence alone).
                       A match can be perfectly clean while its subtype label
                       is the weak part of the claim. Show this column.
  host confidence      Host calls for free viruses are tiered. Never print that
                       table without the tier, or an implausible call from an
                       untrusted orphan array will sit beside solid ones
                       looking equally good.

INPUTS
  <results>/06_spacers/spacers_vs_votus.raw.tsv   spacer alignments (step 05b)
  <results>/02_cctyper/<assembly>/                arrays, operons, subtypes
  <results>/01_input/{contig_to_bin.tsv, bin_meta.tsv, contig_tax.tsv}
  <results>/05_bridge/{votu_host_map.tsv, votu_source_map.tsv}
  --ads-hmmscan   the viral anti-defense HMM table, for anti-CRISPR calls

OUTPUTS (written into <results>/06_spacers/)
  spacer_links.tsv         every spacer-to-virus match that passed the filter
  armsrace_candidates.tsv  the subset where array and prophage are in one genome
  votu_spacer_hosts.tsv    host calls for viruses, with confidence tiers
  results.txt              everything printed to screen, saved

PARAMETERS
  --min-pident / --min-cov / --max-mismatch  the protospacer filter
  --acr-max-evalue                           threshold for an anti-CRISPR call
"""
import argparse, ast, collections, csv, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_io import read_hmm_detail, acr_subtype  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--proj", required=True)
ap.add_argument("--assembly-name", required=True,
                help="name of the subfolder under <results>/02_cctyper/ "
                     "holding the CRISPR caller output")
ap.add_argument("--min-pident", type=float, default=95.0)
ap.add_argument("--min-cov", type=float, default=0.95,
                help="fraction of the spacer that must align (default 0.95)")
ap.add_argument("--max-mismatch", type=int, default=1)
ap.add_argument("--acr-max-evalue", type=float, default=1e-3,
                help="hmmscan domain c-evalue ceiling for an Acr call")
ap.add_argument("--ads-hmmscan", default=None,
                help="viral anti-defense HMM table (the *_hmmscan_ADS_parsed "
                     "file). Optional: without it the anti-CRISPR columns are "
                     "left empty and nothing else changes.")
a = ap.parse_args()

P = a.proj
CC = os.path.join(P, "02_cctyper", a.assembly_name)
OUT = os.path.join(P, "06_spacers")
os.makedirs(OUT, exist_ok=True)
log_lines = []


def say(s=""):
    print(s)
    log_lines.append(s)


def read_tsv(path, required=True):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        if required:
            sys.exit(f"missing or empty input: {path}")
        return []
    with open(path) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    if not lines:
        return []
    return list(csv.DictReader(lines, delimiter="\t"))


def fnum(v, default=0.0):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return default


def contig_of_array(array_id):
    """CRISPR array id -> contig name. my_assembly_10117_33 -> my_assembly_10117

    The trailing _<n> is cctyper's array counter, not part of the contig name.
    """
    return re.sub(r"_\d+$", "", array_id)


# ------------------------------------------------------------------ host side
contig2bin = {r["contig"]: r["bin_id"]
              for r in read_tsv(f"{P}/01_input/contig_to_bin.tsv")}
bins = {r["bin_id"]: r for r in read_tsv(f"{P}/01_input/bin_meta.tsv")}

contig_genus = {}
for r in read_tsv(f"{P}/01_input/contig_tax.tsv", required=False):
    contig_genus[r.get("contig", "")] = r.get("genus", "") or ""


def bin_label(bin_id):
    """Short readable name for a bin: genus/species if it has one."""
    if not bin_id:
        return ""
    b = bins.get(bin_id, {})
    return (b.get("species") or b.get("genus") or "").strip()


def bin_short(bin_id):
    return bin_id.split(".")[-1] if bin_id else ""


def in_primary(bin_id):
    b = bins.get(bin_id)
    if not b:
        return False
    return fnum(b.get("completeness")) >= 50 and fnum(b.get("contamination"), 99) <= 10


# --------------------------------------------------- array -> subtype, -> bin
# Preferred: CRISPR_Cas.tab, where an array is adjacent to a typed cas operon.
# That subtype is operon-derived and trustworthy. Fall back to the repeat-based
# prediction in crisprs_all.tab, which is a classifier guess and is marked as
# such -- cctyper itself flags most of those Trusted=False.
# subtype_provenance: was the adjacent operon a cctyper CONFIDENT call
# (cas_operons.tab) or a PUTATIVE one (cas_operons_putative.tab)? CRISPR_Cas.tab
# mixes both, so a "cas_operon" subtype alone does not say which. A putative
# operon is cctyper declining to commit to a subtype -- not evidence against
# the array -- so it is marked, not dropped. Arrays with no adjacent operon
# get "repeat_only".
confident_ops = {r.get("Operon", "") for r in read_tsv(f"{CC}/cas_operons.tab",
                                                       required=False)}
putative_ops = {r.get("Operon", "") for r in
                read_tsv(f"{CC}/cas_operons_putative.tab", required=False)}
array_subtype, array_subtype_src, array_subtype_prov = {}, {}, {}
for r in read_tsv(f"{CC}/CRISPR_Cas.tab", required=False):
    try:
        members = ast.literal_eval(r.get("CRISPRs") or "[]")
    except (ValueError, SyntaxError):
        members = []
    st = (r.get("Prediction") or "").strip()
    op = r.get("Operon", "")
    prov = ("confident" if op in confident_ops
            else "putative" if op in putative_ops else "unknown")
    for arr in members:
        array_subtype[arr] = st
        array_subtype_src[arr] = "cas_operon"
        array_subtype_prov[arr] = prov

array_trusted, array_contig = {}, {}
for r in read_tsv(f"{CC}/crisprs_all.tab", required=False):
    arr = r.get("CRISPR", "")
    if not arr:
        continue
    array_contig[arr] = r.get("Contig", "")
    array_trusted[arr] = (r.get("Trusted", "") or "").strip()
    if arr not in array_subtype:
        st = (r.get("Subtype") or "").strip()
        prob = fnum(r.get("Subtype_probability"))
        array_subtype[arr] = st
        array_subtype_src[arr] = f"repeat_p{prob:.2f}"
        array_subtype_prov[arr] = "repeat_only"

# ------------------------------------------------------------- viral side
votu_host = {r["votu"]: r for r in read_tsv(f"{P}/05_bridge/votu_host_map.tsv",
                                            required=False)}
votu_src = {r["votu"]: r for r in read_tsv(f"{P}/05_bridge/votu_source_map.tsv")}
n_provirus = sum(1 for r in votu_src.values() if r.get("kind") == "provirus")
n_free = sum(1 for r in votu_src.values() if r.get("kind") == "free")

# Which host contigs did each virus's flanks align to? Used only to detect
# trap 1: an array sitting on the very contig the prophage came out of.
# The flank BLAST is headerless outfmt 6, so it is read by position, and the
# query is "<votu>|L" / "<votu>|R" -- rsplit the side off to recover the vOTU.
votu_flank_contigs = collections.defaultdict(set)
flank_path = f"{P}/05_bridge/flanks_vs_assembly.raw.tsv"
if os.path.exists(flank_path):
    with open(flank_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            # query is "<votu>|<side>" or the votu itself; strip a side suffix
            q = f[0].rsplit("|", 1)[0]
            votu_flank_contigs[q].add(f[1])

# -------------------------------------------------------- Acr on the vOTUs
# The anti-defense HMM table is optional. Without it the anti-CRISPR columns
# are simply empty and every other result in this step is unaffected.
ads_path = a.ads_hmmscan

acr_by_votu = collections.defaultdict(list)
n_acr_rows = 0
if ads_path and os.path.exists(ads_path):
    for rec in read_hmm_detail(ads_path).values():
        fam = rec["family"]
        if not str(fam).lower().startswith("acr"):
            continue
        n_acr_rows += 1
        if rec["evalue"] > a.acr_max_evalue:
            continue
        votu = re.sub(r"_\d+$", "", rec["gene"])   # gene -> vOTU name
        acr_by_votu[votu].append(dict(family=fam, subtype=acr_subtype(fam),
                                      evalue=rec["evalue"],
                                      hmm_cov=rec["hmm_cov"]))
else:
    say(f"WARNING: no ADS hmmscan table at {ads_path!r} -- Acr columns will be empty")

# ------------------------------------------------------------- the filter
raw_path = f"{OUT}/spacers_vs_votus.raw.tsv"
if not os.path.exists(raw_path):
    sys.exit(f"missing {raw_path} -- run the spacer alignment (step 05b) first")

COLS = ("qseqid sseqid pident length mismatch gapopen qstart qend "
        "sstart send evalue bitscore qlen slen").split()

n_raw = 0
funnel = collections.Counter()
best = {}      # (spacer, votu) -> best row, so one spacer-target pair counts once
with open(raw_path) as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < len(COLS):
            continue
        r = dict(zip(COLS, f))
        n_raw += 1
        pid, alen = fnum(r["pident"]), fnum(r["length"])
        qlen, mm, go = fnum(r["qlen"]), fnum(r["mismatch"]), fnum(r["gapopen"])
        cov = alen / qlen if qlen else 0.0
        if pid < a.min_pident:
            funnel["identity"] += 1
            continue
        if cov < a.min_cov:
            funnel["coverage"] += 1
            continue
        if mm > a.max_mismatch:
            funnel["mismatch"] += 1
            continue
        if go > 0:
            funnel["gapped"] += 1
            continue
        spacer, votu = r["qseqid"], r["sseqid"]
        r["cov"] = cov
        k = (spacer, votu)
        if k not in best or fnum(r["bitscore"]) > fnum(best[k]["bitscore"]):
            best[k] = r

say("=" * 62)
say("protospacer filter")
say("=" * 62)
say(f"  raw hits                      {n_raw:>6,}")
say(f"  dropped, identity < {a.min_pident:g}%      {funnel['identity']:>6,}")
say(f"  dropped, coverage < {a.min_cov:.0%}      {funnel['coverage']:>6,}")
say(f"  dropped, mismatch > {a.max_mismatch}        {funnel['mismatch']:>6,}")
say(f"  dropped, gapped               {funnel['gapped']:>6,}")
say(f"  retained spacer-vOTU pairs    {len(best):>6,}")

# ------------------------------------------------------- annotate the links
links = []
for (spacer, votu), r in sorted(best.items()):
    arr = spacer.rsplit("|", 1)[0]
    acontig = array_contig.get(arr) or contig_of_array(arr)
    abin = contig2bin.get(acontig, "")
    st = array_subtype.get(arr, "")
    hostrow = votu_host.get(votu, {})
    vbin = hostrow.get("top_bin", "") or ""
    vbin_conf = hostrow.get("bin_confidence", "") or ""
    kind = (votu_src.get(votu, {}) or {}).get("kind", "")

    same_contig = acontig in votu_flank_contigs.get(votu, set())
    if same_contig:
        cls = "array_on_host_contig"
    elif not abin:
        cls = "array_unbinned"
    elif vbin and abin == vbin:
        cls = "within_bin"
    elif vbin:
        cls = "cross_bin"
    else:
        cls = "votu_no_host"

    acrs = acr_by_votu.get(votu, [])
    acr_match = [x for x in acrs if st and x["subtype"] == st]
    links.append(dict(
        spacer=spacer, array=arr, array_contig=acontig, array_bin=abin,
        array_bin_short=bin_short(abin), array_bin_taxon=bin_label(abin),
        array_bin_primary="yes" if in_primary(abin) else "no",
        array_contig_genus=contig_genus.get(acontig, ""),
        array_subtype=st, array_subtype_src=array_subtype_src.get(arr, ""),
        subtype_provenance=array_subtype_prov.get(arr, ""),
        array_trusted=array_trusted.get(arr, ""),
        votu=votu, votu_kind=kind, votu_host_bin=vbin,
        votu_host_bin_short=bin_short(vbin),
        votu_host_taxon=hostrow.get("species", "") or hostrow.get("genus", "") or "",
        votu_host_bin_confidence=vbin_conf,
        link_class=cls,
        pident=r["pident"], aln_len=r["length"], spacer_len=r["qlen"],
        cov=f"{r['cov']:.3f}", mismatch=r["mismatch"], evalue=r["evalue"],
        bitscore=r["bitscore"],
        n_acr_on_votu=len(acrs),
        acr_families=";".join(sorted({x["family"] for x in acrs})),
        acr_subtypes=";".join(sorted({x["subtype"] for x in acrs})),
        acr_matches_array_subtype="yes" if acr_match else "no",
    ))

if links:
    with open(f"{OUT}/spacer_links.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(links[0]), delimiter="\t")
        w.writeheader()
        w.writerows(links)

by_class = collections.Counter(l["link_class"] for l in links)
say()
say("=" * 62)
say("link classes")
say("=" * 62)
say(f"  {len(links)} protospacer-grade links, "
    f"{len({l['votu'] for l in links})} vOTUs, {len({l['array'] for l in links})} arrays")
for cls in ("within_bin", "cross_bin", "array_unbinned", "votu_no_host",
            "array_on_host_contig"):
    if by_class[cls]:
        say(f"    {cls:<22} {by_class[cls]:>4}")
if by_class["array_on_host_contig"]:
    say("  array_on_host_contig is QUARANTINED: the array sits on a contig the")
    say("  prophage itself aligned to, so the match may be a boundary artifact")
    say("  rather than targeting. Inspect before using any of those.")

# ----------------------------------------------- headline: within-genome pairs
head = [l for l in links if l["link_class"] == "within_bin"]
say()
say("=" * 62)
say("within-genome arms race (array and target prophage in the same bin)")
say("=" * 62)
if not head:
    say("  none. No spacer in a bin matches a prophage assigned to that same bin.")
    say("  This is a real negative but a weak one: it needs the array binned AND")
    say("  the prophage host-assigned AND the spacer retained, and each step")
    say("  loses material. Report as 'not observed', not as 'absent'.")
else:
    prov_rank = {"confident": 0, "putative": 1, "repeat_only": 2}
    head.sort(key=lambda x: (prov_rank.get(x["subtype_provenance"], 3),
                             x["array_bin_short"]))
    with open(f"{OUT}/armsrace_candidates.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(head[0]), delimiter="\t")
        w.writeheader()
        w.writerows(head)
    say(f"  {len(head)} link(s), "
        f"{len({l['votu'] for l in head})} prophage(s), "
        f"{len({l['array_bin'] for l in head})} bin(s)")
    say()
    say(f"  {'bin':<8} {'taxon':<26} {'subtype':<8} {'provenance':<12} "
        f"{'vOTU':<34} {'Acr':<6} id%")
    for l in head:
        say(f"  {l['array_bin_short']:<8} {l['array_bin_taxon'][:25]:<26} "
            f"{l['array_subtype'] or '?':<8} {l['subtype_provenance']:<12} "
            f"{l['votu'][:33]:<34} {l['acr_matches_array_subtype']:<6} {l['pident']}")
    weak = [l for l in head if l["subtype_provenance"] != "confident"]
    if weak:
        say()
        say(f"  {len(weak)} of these take the subtype from a non-confident source")
        say("  (putative operon or repeat only). The spacer match is unaffected;")
        say("  the SUBTYPE label is the weaker claim -- mark it wherever quoted.")
    with_acr = [l for l in head if l["acr_matches_array_subtype"] == "yes"]
    say()
    if with_acr:
        say(f"  {len(with_acr)} of these carry an Acr matching the array's own subtype")
        say("  -- host targets the prophage, prophage counters that exact subtype.")
    else:
        say("  None of these prophages carries an Acr of the array's subtype.")
        say("  The targeting result stands on its own; the Acr layer does not.")

# ------------------------------------------ host prediction for free viruses
# A host call is only as good as the array behind it, and the two axes that
# matter are independent:
#   is the ARRAY real?   cctyper Trusted=True, or a subtype from an adjacent
#                        cas operon, means yes. A repeat-classifier guess on an
#                        orphan array (Trusted=False) is weak -- and is exactly
#                        where the implausible calls in this dataset come from.
#   is the TAXON real?   a bin with taxonomy > a bin without (falls back to
#                        contig taxonomy) > an unbinned contig's taxonomy.
# Collapsing these into one printed column was misleading: a Chlamydia call
# off an untrusted orphan array sat next to a Sneathia call backed by two
# trusted arrays. Tier instead, and never print the table without the tier.
def taxon_source(l):
    if l["array_bin"] and l["array_bin_taxon"]:
        return "bin"
    if l["array_bin"]:
        return "contig_via_bin"
    return "contig_unbinned"


def array_is_solid(l):
    return (l["array_trusted"] == "True"
            or l["array_subtype_src"] == "cas_operon")


votes = collections.defaultdict(collections.Counter)
vote_bins = collections.defaultdict(set)
vote_links = collections.defaultdict(list)
for l in links:
    if l["link_class"] in ("array_on_host_contig",):
        continue
    taxon = l["array_bin_taxon"] or l["array_contig_genus"]
    if not taxon:
        continue
    votes[l["votu"]][taxon] += 1
    vote_links[l["votu"]].append(l)
    if l["array_bin"]:
        vote_bins[l["votu"]].add(l["array_bin"])

host_rows = []
for votu, c in votes.items():
    total = sum(c.values())
    top, n = c.most_common(1)[0]
    kind = (votu_src.get(votu, {}) or {}).get("kind", "")
    step12 = (votu_host.get(votu, {}) or {})
    mine = [l for l in vote_links[votu]
            if (l["array_bin_taxon"] or l["array_contig_genus"]) == top]
    solid = [l for l in mine if array_is_solid(l)]
    srcs = {taxon_source(l) for l in solid}
    if solid and "bin" in srcs:
        conf = "high"
    elif solid:
        conf = "medium"
    else:
        conf = "low"
    host_rows.append(dict(
        votu=votu, votu_kind=kind, n_links=total,
        n_distinct_arrays=len({l["array"] for l in vote_links[votu]}),
        n_solid_arrays=len({l["array"] for l in solid}),
        n_distinct_bins=len(vote_bins[votu]),
        spacer_host_taxon=top, spacer_host_support=f"{n/total:.3f}",
        spacer_host_confidence=conf,
        taxon_source=";".join(sorted(srcs)) or ";".join(
            sorted({taxon_source(l) for l in mine})),
        spacer_host_bins=";".join(sorted(bin_short(b) for b in vote_bins[votu])),
        all_taxa=";".join(f"{k}({v})" for k, v in c.most_common()),
        step12_host_taxon=step12.get("species", "") or step12.get("genus", "") or "",
        step12_bin_confidence=step12.get("bin_confidence", "") or "",
    ))
_CONF_ORDER = {"high": 0, "medium": 1, "low": 2}
host_rows.sort(key=lambda r: (_CONF_ORDER[r["spacer_host_confidence"]],
                              -r["n_links"], r["votu"]))
if host_rows:
    with open(f"{OUT}/votu_spacer_hosts.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(host_rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(host_rows)

free_called = [r for r in host_rows if r["votu_kind"] == "free"]
say()
say("=" * 62)
say("host prediction from spacers")
say("=" * 62)
say(f"  vOTUs with a spacer-derived host: {len(host_rows)} of {len(votu_src)}")
say(f"    free viruses:  {len(free_called):>3} of {n_free}   "
    f"(step 05 could reach none of these)")
say(f"    proviruses:    {len(host_rows) - len(free_called):>3} of {n_provirus}")
conf_counts = collections.Counter(r["spacer_host_confidence"] for r in host_rows)
say(f"  by confidence: " + ", ".join(
    f"{k} {conf_counts[k]}" for k in ("high", "medium", "low") if conf_counts[k]))
say("    high   = trusted/operon-backed array AND a taxonomically named bin")
say("    medium = trusted/operon-backed array, taxon from contig only")
say("    low    = only untrusted repeat-predicted arrays -- do not report")
if free_called:
    say()
    say(f"  {'vOTU':<34} {'host (spacer route)':<24} {'conf':<7} "
        f"{'links':>5} {'solid':>6}")
    for r in free_called[:20]:
        say(f"  {r['votu'][:33]:<34} {r['spacer_host_taxon'][:23]:<24} "
            f"{r['spacer_host_confidence']:<7} {r['n_links']:>5} "
            f"{r['n_solid_arrays']:>6}")
    if len(free_called) > 20:
        say(f"  ... {len(free_called) - 20} more in votu_spacer_hosts.tsv")
    lowc = [r for r in free_called if r["spacer_host_confidence"] == "low"]
    if lowc:
        say()
        say(f"  {len(lowc)} free-virus call(s) are 'low' and rest entirely on")
        say("  untrusted arrays. Implausible taxa will appear here; that is the")
        say("  tier doing its job, not a host:")
        for r in lowc:
            say(f"    {r['votu'][:33]:<34} {r['spacer_host_taxon']}")

# ------------------------------- independent check: spacer route vs step 05
both = [r for r in host_rows
        if r["step12_host_taxon"] and r["spacer_host_taxon"]
        and r["step12_bin_confidence"] in ("high", "medium")]
say()
say("=" * 62)
say("validation: spacer route vs the step-12 flanking-chromosome route")
say("=" * 62)
if not both:
    say("  no provirus has a confident host from both routes, so the two")
    say("  cannot be cross-checked. Not a failure: the routes are aimed at")
    say("  different vOTUs (flanks at proviruses, spacers mostly at free).")
else:
    def genus(s):
        return s.split()[0] if s else ""
    agree = [r for r in both if genus(r["spacer_host_taxon"]) == genus(r["step12_host_taxon"])]
    say(f"  {len(agree)} of {len(both)} agree at genus level")
    say("  The two routes share no evidence -- one is flanking chromosome, the")
    say("  other is a host's own spacer -- so agreement is independent support.")
    for r in both:
        if genus(r["spacer_host_taxon"]) != genus(r["step12_host_taxon"]):
            say(f"    disagree: {r['votu']}")
            say(f"              spacer -> {r['spacer_host_taxon']}")
            say(f"              flanks -> {r['step12_host_taxon']}")

# ------------------------------------------------------------------- caveats
say()
say("NOTES")
say(f"  - Acr calls use the hmmscan ADS table only, e-value <= {a.acr_max_evalue:g}"
    f" ({n_acr_rows} Acr")
say("    family hits before the ceiling). The diamond table is NOT used: 2,687")
say("    of its 2,885 rows name an Acr family and almost none are Acrs.")
say("  - A spacer match shows past acquisition, not current infectivity. The")
say("    host may have cleared the phage; the phage may have escaped.")
say("  - Arrays on unbinned contigs still give a taxon from contig taxonomy,")
say("    but no genome, so they cannot enter a per-bin claim.")

with open(f"{OUT}/results.txt", "w") as fh:
    fh.write("\n".join(log_lines) + "\n")
say()
say(f"wrote {OUT}/spacer_links.tsv, votu_spacer_hosts.tsv, "
    f"armsrace_candidates.tsv, results.txt")
