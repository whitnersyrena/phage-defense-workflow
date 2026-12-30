#!/usr/bin/env python3
"""
STEP 03 (preparation) - rename proteins so DefenseFinder groups them correctly.

WHAT IT DOES
  Rewrites a protein FASTA file with new identifiers of the form
  <contig>_<00001, 00002, ...>, numbered in gene order along each contig, and
  writes a map back to the original names.

WHY IT EXISTS - THIS PREVENTS A SERIOUS FALSE POSITIVE
  DefenseFinder needs to know which proteins sit next to each other on the same
  piece of DNA, because a defense system is a set of neighbouring genes.

  Given a plain protein file, DefenseFinder defaults to treating the WHOLE file
  as a single genome in gene order. On a metagenome with tens of thousands of
  contigs from many different organisms, that is wrong in a dangerous way: it
  will happily assemble a "system" out of genes that sit on unrelated contigs
  in completely different organisms.

  The fix is to run DefenseFinder with --db-type gembase, which splits the file
  into separate replicons by taking everything before the LAST underscore in
  each protein name, and requires a gene index after it. This script produces
  exactly that naming, so a reported system is always genes co-located on one
  contig.

TWO MODES
  With --gff    Gene order and coordinates are read from the GFF file. Use this
                for the host proteins, whose names usually encode coordinates
                rather than a gene index.
  Without --gff Names are assumed to already end in _<number>; only the
                description is stripped and records are re-sorted by that
                number within each contig. Use this for viral proteins.

INPUTS
  --faa   protein FASTA to rewrite
  --gff   optional GFF giving CDS order and coordinates

OUTPUTS
  --out-faa  the renamed protein FASTA
  --out-map  df_id, orig_id, contig, start, end

SAFETY CHECK
  The script exits with an error if any protein cannot be placed on a contig,
  because that means the GFF and the protein file disagree and every downstream
  result would be silently wrong.
"""
import argparse, collections, csv, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("--faa", required=True)
ap.add_argument("--gff", default=None,
                help="host mode: CDS order and coordinates from this GFF")
ap.add_argument("--out-faa", required=True)
ap.add_argument("--out-map", required=True)
a = ap.parse_args()

seqs, name = {}, None
for line in open(a.faa):
    if line.startswith(">"):
        name = line[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(line.strip())
print(f"{len(seqs):,} proteins in {a.faa}", file=sys.stderr)

genes = collections.defaultdict(list)       # contig -> [(start, end, orig)]
if a.gff:
    for line in open(a.gff):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        m = re.search(r"ID=([^;]+)", f[8])
        if m and m.group(1) in seqs:
            genes[f[0]].append((int(f[3]), int(f[4]), m.group(1)))
else:
    for n in seqs:
        c, i = n.rsplit("_", 1)
        if not i.isdigit():
            sys.exit(f"viral ID {n} does not end in _<int>")
        genes[c].append((int(i), int(i), n))

placed = sum(len(v) for v in genes.values())
if placed != len(seqs):
    sys.exit(f"only {placed:,} of {len(seqs):,} proteins placed on a contig "
             f"-- GFF IDs and FAA headers disagree")

with open(a.out_faa, "w") as fa, open(a.out_map, "w", newline="") as mp:
    w = csv.writer(mp, delimiter="\t")
    w.writerow(["df_id", "orig_id", "contig", "start", "end"])
    for c in genes:
        for k, (s, e, orig) in enumerate(sorted(genes[c]), start=1):
            did = f"{c}_{k:05d}" if a.gff else orig
            fa.write(f">{did}\n")
            seq = "".join(seqs[orig])
            for j in range(0, len(seq), 60):
                fa.write(seq[j:j + 60] + "\n")
            w.writerow([did, orig, c, s if a.gff else "", e if a.gff else ""])
print(f"wrote {placed:,} proteins on {len(genes):,} contigs -> {a.out_faa}",
      file=sys.stderr)
