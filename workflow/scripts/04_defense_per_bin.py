#!/usr/bin/env python3
"""
STEP 04 - count the anti-phage defense repertoire of each bin (each genome).

WHAT IT DOES
  Takes the CRISPR systems found in step 02 and the defense and anti-defense
  systems found in step 03, assigns each one to the bin its contig belongs to,
  and writes per-bin and per-taxon summaries. This is the main result of the
  host side of the workflow.

WHY PER BIN
  See step 01b. In short: a bin is a genome, and gene content in a genome is
  independent of how deeply the sample was sequenced, which abundance is not.

TWO NORMALISATIONS, BOTH REPORTED, NEITHER PREFERRED SILENTLY
  Raw system counts cannot be compared between bins of different completeness,
  so two corrected rates are given and you should say which one you used.

  systems_per_Mbp         Count divided by the recovered length of the bin in
                          megabases. An honest density over the sequence you
                          actually have. Assumes nothing.

  est_systems_per_genome  Count divided by (completeness / 100), which
                          extrapolates to a complete genome. This is the more
                          standard figure, but it assumes defense systems are
                          spread evenly through the genome. They are not - they
                          cluster in "defense islands" - so treat it as an
                          estimate with real uncertainty, not a measurement.

TWO CHECKS THE SCRIPT RUNS ON ITSELF, AND PRINTS
  1. Correlation of raw system count against completeness. A strong positive
     correlation means the raw count is mostly measuring completeness and only
     the normalised columns are comparable. This is printed, not hidden.
  2. How much signal sits outside bins. Systems on unbinned contigs are real,
     but they cannot be attributed to a genome, so they are excluded from
     per-bin rates and listed separately in their own file.

ONE IMPORTANT COUNTING RULE
  CRISPR-Cas systems are counted ONCE, from the CRISPR caller (step 02) only.
  DefenseFinder also ships Cas models and would otherwise report the same
  system a second time, doubling the count. DefenseFinder's Cas calls are set
  aside here. The CRISPR caller is preferred because it additionally gives
  subtypes, array locations and spacer sequences, and step 06 cannot run
  without those spacers.

INPUTS
  <results>/01_input/{contig_to_bin.tsv, bin_meta.tsv, contig_tax.tsv}
  <results>/02_cctyper/<assembly>/{cas_operons.tab, crisprs_all.tab}
  <results>/03_defensefinder/{host,anti}/*_defense_finder_systems.tsv
  <results>/03_defensefinder/host_id_map.tsv
  the assembly contig table, for contig lengths (--contigtable)

OUTPUTS (written into <results>/04_perbin/)
  bin_summary.tsv          one row per bin: counts, rates, quality, taxonomy
  bin_defense_matrix.tsv   bin x defense system type
  bin_cas_subtypes.tsv     bin x CRISPR-Cas subtype
  taxon_summary.tsv        the same rolled up by genus
  systems_unbinned.tsv     systems that could not be assigned to a bin
  results.txt              everything printed to screen, saved

PARAMETERS
  --min-comp / --max-cont  define the primary analysis set. Defaults are the
                           standard 50 percent complete and 10 percent
                           contaminated. Bins outside it appear in the tables
                           but are left out of comparisons.
  --min-taxa-n             how many bins a genus needs before it is included in
                           the between-taxon comparison. With very few bins per
                           group the comparison has almost no statistical
                           power, so a non-significant result should be
                           reported descriptively rather than as a negative
                           finding.
"""
import argparse, collections, csv, glob, math, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("--proj", required=True,
                help="results directory holding 01_input/, 02_cctyper/, ...")
ap.add_argument("--contigtable", default=None,
                help="assembly contig table. Used only for contig lengths on "
                     "the unbinned side; without it those per-Mbp rates are "
                     "left blank.")
ap.add_argument("--min-comp", type=float, default=50.0,
                help="completeness floor for the primary set (default 50)")
ap.add_argument("--max-cont", type=float, default=10.0,
                help="contamination ceiling for the primary set (default 10)")
ap.add_argument("--min-taxa-n", type=int, default=3,
                help="minimum bins in a taxon before it is compared (default 3)")
a = ap.parse_args()

P = a.proj
OUT = os.path.join(P, "04_perbin")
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
        # skip SqueezeMeta-style leading comments
        lines = [l for l in fh if not l.startswith("#")]
    if not lines:
        return []
    rdr = csv.DictReader(lines, delimiter="\t")
    return list(rdr)


def fnum(v, default=0.0):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return default


# --------------------------------------------------------------- bin scaffolding
contig2bin = {r["contig"]: r["bin_id"] for r in read_tsv(f"{P}/01_input/contig_to_bin.tsv")}
bins = {r["bin_id"]: r for r in read_tsv(f"{P}/01_input/bin_meta.tsv")}
say(f"{len(bins)} bins, {len(contig2bin):,} binned contigs")

contig_tax = {}
for r in read_tsv(f"{P}/01_input/contig_tax.tsv", required=False):
    contig_tax[r.get("contig", "")] = r

# contig -> length, needed for per-Mbp on the unbinned side
contig_len = {}
if a.contigtable and os.path.exists(a.contigtable):
    for r in read_tsv(a.contigtable, required=False):
        contig_len[r["Contig ID"]] = fnum(r.get("Length"))
else:
    say("  note: no --contigtable given, so unbinned per-Mbp rates are blank")

# per-bin accumulators
cas_by_bin = collections.defaultdict(list)       # bin -> [subtype,...]
arrays_by_bin = collections.Counter()
spacers_by_bin = collections.Counter()
df_by_bin = collections.defaultdict(collections.Counter)   # bin -> {type: n}
adf_by_bin = collections.defaultdict(collections.Counter)
unbinned = []                                     # rows for systems_unbinned.tsv


def place(contig):
    """bin_id for a contig, or None if unbinned."""
    return contig2bin.get(contig)


# ------------------------------------------------------------------ cctyper side
cc_dirs = [d for d in glob.glob(f"{P}/02_cctyper/*") if os.path.isdir(d)]
if not cc_dirs:
    sys.exit(f"no cctyper output directory under {P}/02_cctyper/")
CC = cc_dirs[0]
say(f"cctyper output: {CC}")

cas_rows = read_tsv(f"{CC}/cas_operons.tab", required=False)
for r in cas_rows:
    contig = r.get("Contig", "")
    sub = (r.get("Prediction") or r.get("Best_type") or "unknown").strip()
    b = place(contig)
    if b:
        cas_by_bin[b].append(sub)
    else:
        unbinned.append({"kind": "cas_operon", "subtype": sub, "contig": contig,
                         "tax": (contig_tax.get(contig, {}) or {}).get("genus", "")})
say(f"cas operons: {len(cas_rows)} "
    f"({sum(len(v) for v in cas_by_bin.values())} in bins)")

arr_rows = read_tsv(f"{CC}/crisprs_all.tab", required=False)
n_arr_binned = 0
for r in arr_rows:
    contig = r.get("Contig", "")
    b = place(contig)
    if b:
        arrays_by_bin[b] += 1
        n_arr_binned += 1
        spacers_by_bin[b] += int(fnum(r.get("N_repeats"), 0))
    else:
        unbinned.append({"kind": "crispr_array",
                         "subtype": (r.get("Subtype") or "").strip(),
                         "contig": contig,
                         "tax": (contig_tax.get(contig, {}) or {}).get("genus", "")})
say(f"CRISPR arrays: {len(arr_rows)} ({n_arr_binned} in bins)")


# ------------------------------------------------------------ DefenseFinder side
# DefenseFinder ships CasFinder models, so it calls CRISPR-Cas loci too. cctyper
# is the Cas caller of record here (it subtypes, and its spacers feed phase B),
# so DF "Cas" systems are set aside rather than counted: adding them to the
# cctyper operons counted each CRISPR-Cas locus twice. They are kept only for
# a caller-agreement check.
df_cas_by_bin = collections.Counter()
df_cas_unbinned = 0


def load_df(path, dest, label):
    """DefenseFinder systems -> per-bin counts.

    sys_beg is a gembase protein id <contig>_<00001>, so the contig is
    everything before the last underscore. 03_defensefinder_prep.py built those
    ids, so this inverts exactly what it did.
    """
    rows = read_tsv(path, required=False)
    n_binned = 0
    for r in rows:
        beg = (r.get("sys_beg") or "").strip()
        if not beg:
            continue
        contig = beg.rsplit("_", 1)[0]
        typ = (r.get("type") or "unknown").strip()
        sub = (r.get("subtype") or "").strip()
        b = place(contig)
        if label == "defense_system" and typ == "Cas":
            global df_cas_unbinned
            if b:
                df_cas_by_bin[b] += 1
            else:
                df_cas_unbinned += 1
            continue
        if b:
            dest[b][typ] += 1
            n_binned += 1
        else:
            unbinned.append({"kind": label, "subtype": sub or typ,
                             "contig": contig,
                             "tax": (contig_tax.get(contig, {}) or {}).get("genus", "")})
    n_cas = sum(1 for r in rows if (r.get("type") or "").strip() == "Cas") \
        if label == "defense_system" else 0
    extra = f"; {n_cas} DF Cas systems set aside, cctyper counts Cas" if n_cas else ""
    say(f"{label}: {len(rows)} systems ({n_binned} non-Cas in bins{extra})")
    return rows


df_rows = load_df(f"{P}/03_defensefinder/host/host_defense_finder_systems.tsv",
                  df_by_bin, "defense_system")
adf_rows = load_df(f"{P}/03_defensefinder/anti/host_defense_finder_systems.tsv",
                   adf_by_bin, "antidefense_system")
_cc = sum(len(v) for v in cas_by_bin.values())
_agree = sum(min(len(cas_by_bin.get(b, [])), df_cas_by_bin.get(b, 0))
             for b in set(cas_by_bin) | set(df_cas_by_bin))
say(f"Cas caller check (binned): cctyper {_cc} operons, DefenseFinder "
    f"{sum(df_cas_by_bin.values())} Cas systems, {_agree} matched per bin")

# ------------------------------------------------------------------- per-bin out
all_types = sorted({t for c in df_by_bin.values() for t in c})
all_anti = sorted({t for c in adf_by_bin.values() for t in c})

summary = []
for bid, meta in bins.items():
    comp = fnum(meta.get("completeness"), float("nan"))
    cont = fnum(meta.get("contamination"), float("nan"))
    length = fnum(meta.get("length"))
    tier = meta.get("qual_tier", "unknown")
    primary = (not math.isnan(comp) and not math.isnan(cont)
               and comp >= a.min_comp and cont <= a.max_cont)

    n_cas = len(cas_by_bin.get(bid, []))
    subs = sorted(set(cas_by_bin.get(bid, [])))
    n_df = sum(df_by_bin.get(bid, {}).values())
    n_adf = sum(adf_by_bin.get(bid, {}).values())
    # the headline count: every host defense system, CRISPR-Cas included once
    # (cctyper operons; DF Cas calls were excluded from n_df above)
    n_total = n_df + n_cas

    mbp = length / 1e6 if length else float("nan")
    per_mbp = n_total / mbp if mbp and not math.isnan(mbp) and mbp > 0 else float("nan")
    est = n_total / (comp / 100.0) if comp and not math.isnan(comp) and comp > 0 \
        else float("nan")

    summary.append({
        "bin_id": bid,
        "genus": meta.get("genus", ""),
        "species": meta.get("species", ""),
        "completeness": comp, "contamination": cont, "qual_tier": tier,
        "primary_set": "yes" if primary else "no",
        "length_bp": int(length) if length else "",
        "n_contigs": meta.get("n_contigs", ""),
        "n_cas_operons": n_cas,
        "cas_subtypes": ";".join(subs),
        "n_crispr_arrays": arrays_by_bin.get(bid, 0),
        "n_spacers_approx": spacers_by_bin.get(bid, 0),
        "n_defense_systems": n_df,
        "n_total_defense": n_total,
        "n_antidefense": n_adf,
        "systems_per_Mbp": round(per_mbp, 3) if not math.isnan(per_mbp) else "",
        "est_systems_per_genome": round(est, 2) if not math.isnan(est) else "",
    })

summary.sort(key=lambda r: (-(r["n_total_defense"]), r["bin_id"]))
with open(f"{OUT}/bin_summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(summary)

# bin x defense-system-type matrix
with open(f"{OUT}/bin_defense_matrix.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["bin_id", "genus", "species", "completeness", "qual_tier",
                "primary_set"] + all_types + [f"anti:{t}" for t in all_anti])
    for r in summary:
        bid = r["bin_id"]
        w.writerow([bid, r["genus"], r["species"], r["completeness"],
                    r["qual_tier"], r["primary_set"]]
                   + [df_by_bin.get(bid, {}).get(t, 0) for t in all_types]
                   + [adf_by_bin.get(bid, {}).get(t, 0) for t in all_anti])

# bin x cas subtype
cas_subs = sorted({s for v in cas_by_bin.values() for s in v})
with open(f"{OUT}/bin_cas_subtypes.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["bin_id", "genus", "species", "completeness", "primary_set"] + cas_subs)
    for r in summary:
        c = collections.Counter(cas_by_bin.get(r["bin_id"], []))
        w.writerow([r["bin_id"], r["genus"], r["species"], r["completeness"],
                    r["primary_set"]] + [c.get(s, 0) for s in cas_subs])

with open(f"{OUT}/systems_unbinned.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["kind", "subtype", "contig", "tax"],
                       delimiter="\t")
    w.writeheader(); w.writerows(unbinned)

# ----------------------------------------------------------------- taxon compare
say()
say("== per-bin defense, primary set only "
    f"(comp >= {a.min_comp:g}, cont <= {a.max_cont:g}) ==")
prim = [r for r in summary if r["primary_set"] == "yes"]
say(f"  {len(prim)} of {len(summary)} bins in the primary set")

by_genus = collections.defaultdict(list)
for r in prim:
    g = r["genus"] or "(unclassified)"
    by_genus[g].append(r)

say()
say(f"  {'genus':<22} {'n':>2}  {'median comp':>11}  {'median n_sys':>12}  "
    f"{'median /Mbp':>11}  {'median est/genome':>17}")
def med(xs):
    xs = sorted(x for x in xs if isinstance(x, (int, float)) and not math.isnan(x))
    if not xs:
        return float("nan")
    n = len(xs)
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2

for g, rs in sorted(by_genus.items(), key=lambda kv: -len(kv[1])):
    say(f"  {g:<22} {len(rs):>2}  {med([r['completeness'] for r in rs]):>11.1f}  "
        f"{med([r['n_total_defense'] for r in rs]):>12.1f}  "
        f"{med([fnum(r['systems_per_Mbp'], float('nan')) for r in rs]):>11.2f}  "
        f"{med([fnum(r['est_systems_per_genome'], float('nan')) for r in rs]):>17.1f}")

with open(f"{OUT}/taxon_summary.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["genus", "n_bins", "median_completeness", "median_n_total_defense",
                "median_systems_per_Mbp", "median_est_systems_per_genome",
                "cas_subtypes_seen"])
    for g, rs in sorted(by_genus.items(), key=lambda kv: -len(kv[1])):
        subs = sorted({s for r in rs for s in (r["cas_subtypes"].split(";") if r["cas_subtypes"] else [])})
        w.writerow([g, len(rs),
                    f"{med([r['completeness'] for r in rs]):.1f}",
                    f"{med([r['n_total_defense'] for r in rs]):.1f}",
                    f"{med([fnum(r['systems_per_Mbp'], float('nan')) for r in rs]):.2f}",
                    f"{med([fnum(r['est_systems_per_genome'], float('nan')) for r in rs]):.1f}",
                    ";".join(subs)])

# --- the confound check: does raw count just track completeness? --------------
say()
say("== is the raw count just completeness? (primary set) ==")
try:
    from scipy.stats import spearmanr, kruskal
    xs = [r["completeness"] for r in prim]
    ys = [r["n_total_defense"] for r in prim]
    if len(xs) >= 4:
        rho, p = spearmanr(xs, ys)
        say(f"  Spearman n_total_defense vs completeness: rho = {rho:+.3f}  p = {p:.4g}")
        say("  A strong positive rho means the raw count is completeness-driven and")
        say("  the normalised columns are the ones to compare, not n_total_defense.")
    # "(unclassified)" pools bins from different phyla; it is not a taxon and
    # must not enter a between-genus test.
    pairs = []
    for g, rs in by_genus.items():
        if g in ("", "(unclassified)"):
            continue
        xs_g = [fnum(r["est_systems_per_genome"], float("nan")) for r in rs]
        xs_g = [x for x in xs_g if not math.isnan(x)]
        if len(xs_g) >= a.min_taxa_n:
            pairs.append((g, xs_g))
    names = [g for g, _ in pairs]
    groups = [x for _, x in pairs]
    if len(groups) >= 2:
        H, p = kruskal(*groups)
        say()
        say(f"  Kruskal-Wallis, est_systems_per_genome across {len(groups)} genera "
            f"with n >= {a.min_taxa_n} ({', '.join(names)}):")
        say(f"    H = {H:.3f}  p = {p:.4g}   (unadjusted; n per group is small)")
    else:
        say()
        say(f"  Not enough genera with n >= {a.min_taxa_n} bins to compare. "
            "Report the per-bin table descriptively.")
except ImportError:
    say("  scipy unavailable; skipped the statistics.")

# --- honesty: how much signal is outside bins --------------------------------
say()
say("== signal outside bins ==")
kinds = collections.Counter(u["kind"] for u in unbinned)
tot_binned = sum(r["n_total_defense"] for r in summary)
say(f"  {sum(kinds.values())} systems/arrays on unbinned contigs, "
    f"vs {tot_binned} host defense systems placed in bins")
for k, n in kinds.most_common():
    say(f"    {k:<24} {n}")
say("  Unbinned systems are real but cannot be assigned to a genome, so they")
say("  are excluded from every per-bin rate. 04_perbin/systems_unbinned.tsv")
say("  lists them with their contig taxonomy for a sanity check.")

say()
say("NOTE: completeness is not depth-free -- the Lactobacillus bins are less")
say("complete because their samples were shallower. Normalising by completeness")
say("removes the first-order effect, not the possibility that defense islands")
say("were preferentially lost. Any null result for a low-completeness taxon is")
say("weak evidence, and should be reported as such.")

with open(f"{OUT}/results.txt", "w") as fh:
    fh.write("\n".join(log_lines) + "\n")
say()
say(f"wrote {OUT}/{{bin_summary,bin_defense_matrix,bin_cas_subtypes,"
    f"taxon_summary,systems_unbinned}}.tsv and results.txt")
