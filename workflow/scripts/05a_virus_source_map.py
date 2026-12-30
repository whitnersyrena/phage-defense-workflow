#!/usr/bin/env python3
"""
STEP 05a - find where each viral genome came from, and cut out the host DNA
that flanks each integrated prophage.

THE PROBLEM THIS SOLVES
  You have two sets of contigs with unrelated names. The host side comes from
  one assembly; the viral genomes were identified on a different set of
  assemblies. Nothing in the viral names matches the host assembly, so there is
  no way to say which bin (which genome) a given virus belongs to. Steps 05a to
  05c build that link. This is called the bridge.

WHY THIS IS A NAME LOOKUP AND NOT AN ALIGNMENT
  Each viral genome name IS the name of the contig it was found on, sometimes
  with a prophage index and coordinates added:

      SampleA_k141_820_SampleA                  whole contig, free virus
      SampleB_k141_2144_SampleB_7217_40527      prophage, bases 7217-40527
      SampleC_k141_7179_SampleC_1_1_4156        prophage index 1, bases 1-4156

  So resolving a virus to its source contig is an exact name match. Aligning
  instead would introduce identity thresholds and ambiguity where there is
  none.

WHY THE FLANKS, AND NOT THE VIRUS ITSELF
  This is the single most important idea in the bridge.

  To find a prophage's host you need the HOST's own DNA, not the phage's.
  Phage sequence is routinely shared between different host genomes - that is
  what makes a phage a phage - so aligning a viral region to the host assembly
  tells you very little about who the host is.

  A prophage is a viral region embedded in a bacterial chromosome. The contig
  it was found on still carries bacterial DNA on either side of it. That
  flanking DNA is not shared between genomes: it is the host chromosome, and it
  carries the marker genes that put a contig into a bin. So this step cuts out
  the flanks and discards the viral region, and step 05b aligns the flanks.

  Free viruses (not integrated) have no flanks, so they get no host from this
  route at all. They are handled by CRISPR spacer matching in step 06.

INPUTS
  --votu-reps  FASTA of the representative viral genomes
  --asm-dir    folder of the per-sample assemblies the viruses were found on

OUTPUTS (written into <results>/05_bridge/)
  votu_source_map.tsv   virus, source contig, kind (free or provirus),
                        coordinates, viral length
  provirus_flanks.fna   the flanking host DNA, one or two records per prophage,
                        named <virus>|L and <virus>|R

PARAMETERS
  --max-flank  how much flanking DNA to take from each side (default 20000).
               More gives stronger host evidence; too much is pointless because
               the contig usually ends first.
  --min-flank  how short a flank may be and still be used (default 500).
               Very short flanks match too many genomes to be informative.
"""
import argparse, os, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("--proj", required=True)
ap.add_argument("--votu-reps", required=True)
ap.add_argument("--asm-dir", required=True,
                help="MVP 00_MODIFIED_ASSEMBLY_FILES directory")
ap.add_argument("--max-flank", type=int, default=20000,
                help="bp of flank to keep on each side (default 20000). Capped "
                     "because a 400 kb flank is a whole genome's worth of "
                     "sequence and makes the BLAST slow without adding "
                     "confidence.")
ap.add_argument("--min-flank", type=int, default=500,
                help="skip a flank shorter than this (default 500)")
a = ap.parse_args()

OUT = os.path.join(a.proj, "05_bridge")
os.makedirs(OUT, exist_ok=True)


def read_fasta(path):
    """Minimal FASTA reader. Yields (name, seq). Name is the first token."""
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


# ---------------------------------------------------------------- source contigs
seqs = {}
n_files = 0
for fn in sorted(os.listdir(a.asm_dir)):
    if not fn.endswith("_modified.fna"):
        continue
    n_files += 1
    for nm, sq in read_fasta(os.path.join(a.asm_dir, fn)):
        seqs[nm] = sq
if not seqs:
    sys.exit(f"no *_modified.fna sequences found in {a.asm_dir}")
print(f"per-sample assemblies: {n_files} files, {len(seqs):,} contigs")

votus = [nm for nm, _ in read_fasta(a.votu_reps)]
print(f"vOTU representatives: {len(votus)}")


def resolve(v):
    """vOTU name -> (source_contig, (start, end) or None).

    Tries, in order: the name as-is; name minus trailing _<start>_<end>; the
    same minus a geNomad provirus index. Coordinates are 1-based inclusive,
    as geNomad writes them.
    """
    if v in seqs:
        return v, None
    m = re.match(r"^(.*?)_(\d+)_(\d+)$", v)
    if not m:
        return None, None
    stem, s, e = m.group(1), int(m.group(2)), int(m.group(3))
    if stem in seqs:
        return stem, (s, e)
    m2 = re.match(r"^(.*?)_\d+$", stem)          # strip provirus index
    if m2 and m2.group(1) in seqs:
        return m2.group(1), (s, e)
    return None, None


rows, unresolved = [], []
flank_recs = []
for v in votus:
    contig, coords = resolve(v)
    if contig is None:
        unresolved.append(v)
        continue
    clen = len(seqs[contig])
    sample = contig.split("_")[0]
    if coords is None:
        rows.append(dict(votu=v, source_contig=contig, sample=sample,
                         kind="free", contig_len=clen, vstart="", vend="",
                         viral_len=clen, flank_left_bp=0, flank_right_bp=0,
                         flank_total_bp=0, flank_used_bp=0))
        continue

    s, e = coords
    # clamp to the contig; geNomad coords should fit, but a bad row must not
    # silently produce a negative slice
    s, e = max(1, s), min(clen, e)
    left_bp, right_bp = s - 1, max(0, clen - e)
    used = 0
    for side, seq in (("L", seqs[contig][max(0, s - 1 - a.max_flank):s - 1]),
                      ("R", seqs[contig][e:e + a.max_flank])):
        if len(seq) >= a.min_flank:
            flank_recs.append((f"{v}|{side}", seq))
            used += len(seq)
    rows.append(dict(votu=v, source_contig=contig, sample=sample,
                     kind="provirus", contig_len=clen, vstart=s, vend=e,
                     viral_len=e - s + 1, flank_left_bp=left_bp,
                     flank_right_bp=right_bp,
                     flank_total_bp=left_bp + right_bp, flank_used_bp=used))

if unresolved:
    sys.exit("vOTUs that do not match any per-sample contig "
             f"({len(unresolved)}): {unresolved[:5]}\n"
             "The vOTU FASTA and the modified assemblies are out of sync.")

import csv
with open(f"{OUT}/votu_source_map.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

with open(f"{OUT}/provirus_flanks.fna", "w") as fh:
    for nm, sq in flank_recs:
        fh.write(f">{nm}\n")
        for i in range(0, len(sq), 80):
            fh.write(sq[i:i + 80] + "\n")

n_pro = sum(1 for r in rows if r["kind"] == "provirus")
n_free = sum(1 for r in rows if r["kind"] == "free")
tot = sum(r["flank_used_bp"] for r in rows)
no_flank = [r["votu"] for r in rows
            if r["kind"] == "provirus" and r["flank_used_bp"] == 0]
print(f"resolved all {len(rows)} vOTUs by exact name: "
      f"{n_free} free (no flank, spacer route only), {n_pro} provirus")
print(f"flank sequences written: {len(flank_recs)} "
      f"({tot:,} bp total, cap {a.max_flank:,} bp/side, floor {a.min_flank} bp)")
if no_flank:
    print(f"provirus vOTUs with no usable flank ({len(no_flank)}): {no_flank}")
print(f"wrote {OUT}/votu_source_map.tsv and {OUT}/provirus_flanks.fna")
