#!/usr/bin/env python3
"""
STEP 01b - turn the bin table into a contig-to-bin map and bin metadata.

WHAT IT DOES
  Reads the binning results and writes two tables: which contig belongs to
  which bin, and what is known about each bin (taxonomy, size, completeness,
  contamination, quality tier).

WHY IT EXISTS - THIS IS THE CENTRAL CHOICE IN THE WHOLE WORKFLOW
  There are two ways to count defense systems in a metagenome, and they answer
  different questions.

  PER SAMPLE, by abundance. This measures how much defense capability is
  present in a community. The problem is that it is heavily influenced by
  sequencing depth: a deeply sequenced sample yields more of everything, so a
  per-sample count can end up largely restating how much that sample was
  sequenced.

  PER BIN, by gene content. A bin is a draft genome. "Is this organism
  equipped to defend itself?" is a question about what genes are in a genome,
  not about how abundant that genome is, so counting per bin is independent of
  depth. That is the unit this workflow uses.

  Per-bin counting is NOT independent of completeness. You cannot see a defense
  system in the half of a genome that was never recovered. So completeness is
  carried along in this table and every rate computed later is reported both
  raw and completeness-corrected.

INPUTS (from the assembly results folder, found by filename pattern)
  19.*.contigtable    has a Bin ID column
  18.*.bintable       per-bin taxonomy, size, completeness, contamination

OUTPUTS (written into <results>/01_input/)
  contig_to_bin.tsv   contig, bin_id  (binned contigs only)
  bin_meta.tsv        bin_id, taxonomy, genus, species, length, contig and gene
                      counts, completeness, contamination, quality tier, and
                      one abundance column per sample

QUALITY TIERS
  Standard MIMAG-style cutoffs are applied and stored as qual_tier:
    high    completeness >= 90 and contamination <= 5
    medium  completeness >= 50 and contamination <= 10
    low     anything else
  Low bins are reported in every table but should not be used for a claim that
  something is ABSENT - a missing system in a 30 percent complete genome tells
  you nothing.
"""
import argparse, csv, glob, os, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("--sqm-res", required=True, help="SqueezeMeta results/ dir")
ap.add_argument("--proj", required=True)
a = ap.parse_args()

OUT = os.path.join(a.proj, "01_input")
os.makedirs(OUT, exist_ok=True)


def find_one(pat, what):
    hits = sorted(glob.glob(os.path.join(a.sqm_res, pat)))
    if len(hits) != 1:
        sys.exit(f"expected exactly one {what} matching {pat}, found {len(hits)}")
    print(f"{what}: {hits[0]}")
    return hits[0]


def rows(path):
    """SqueezeMeta tables carry one or more leading '#' comment lines."""
    with open(path) as fh:
        hdr = None
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if hdr is None:
                hdr = f
                continue
            yield dict(zip(hdr, f))


def rank(tax, letter):
    """Pull one rank out of SqueezeMeta's 'k_..;p_..;..;s_..;' string."""
    if not tax:
        return ""
    m = re.search(rf"(?:^|;){letter}_([^;]+)", tax)
    return m.group(1).strip() if m else ""


# ---------------------------------------------------------------- contig -> bin
CT = find_one("19.*.contigtable", "contig table")
n_binned = 0
with open(os.path.join(OUT, "contig_to_bin.tsv"), "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["contig", "bin_id"])
    for r in rows(CT):
        b = (r.get("Bin ID") or "").strip()
        # SqueezeMeta writes an empty field, '-' or 'No bin' for unbinned
        if b and b not in {"-", "No bin", "NA", "Unbinned"}:
            w.writerow([r["Contig ID"], b])
            n_binned += 1
print(f"wrote contig_to_bin.tsv: {n_binned:,} binned contigs")

# --------------------------------------------------------------------- bin meta
BT = find_one("18.*.bintable", "bin table")
samples, out, tiers = None, [], {}
for r in rows(BT):
    if samples is None:
        samples = sorted(k[4:] for k in r if k.startswith("TPM "))
        print(f"  {len(samples)} samples: {', '.join(samples)}")

    def num(key):
        v = (r.get(key) or "").strip()
        try:
            return float(v)
        except ValueError:
            return ""

    comp, cont = num("Completeness"), num("Contamination")
    # MIMAG-style tiers. The primary analysis set is high+medium; 'low' bins are
    # reported but never used for a presence/absence claim, because an absent
    # system in a 30%-complete bin is uninformative.
    if comp == "" or cont == "":
        tier = "unknown"
    elif comp >= 90 and cont <= 5:
        tier = "high"
    elif comp >= 50 and cont <= 10:
        tier = "medium"
    else:
        tier = "low"
    tiers[tier] = tiers.get(tier, 0) + 1

    tax = r.get("Tax", "")
    rec = {
        "bin_id": r["Bin ID"],
        "method": r.get("Method", ""),
        "tax": tax,
        "genus": rank(tax, "g"),
        "species": rank(tax, "s"),
        "length": r.get("Length", ""),
        "n_contigs": r.get("Num contigs", ""),
        "n_genes": r.get("Num genes", ""),
        "completeness": comp,
        "contamination": cont,
        "strain_het": num("Strain het"),
        "qual_tier": tier,
    }
    for s in samples:
        rec[f"TPM_{s}"] = r.get(f"TPM {s}", "")
    out.append(rec)

cols = ["bin_id", "method", "tax", "genus", "species", "length", "n_contigs",
        "n_genes", "completeness", "contamination", "strain_het", "qual_tier"] \
       + [f"TPM_{s}" for s in samples]
with open(os.path.join(OUT, "bin_meta.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader()
    w.writerows(out)

print(f"wrote bin_meta.tsv: {len(out)} bins")
print("  quality tiers: " + ", ".join(f"{k}={v}" for k, v in sorted(tiers.items())))
print("\nDone. Next: step 02 (CRISPR caller) and step 03 (DefenseFinder).")
