#!/usr/bin/env python3
"""
STEP 01a - turn the assembly's contig table into simple per-contig tables.

WHAT IT DOES
  Reads two files your metagenome assembly and annotation run already wrote,
  and splits them into four small, plain tables the later steps use. Nothing
  is computed or filtered here; this is a reformatting step.

WHY IT EXISTS
  Later steps need to ask simple questions - how abundant is this contig, what
  organism is it, how big was the library - without re-parsing a very wide
  table every time. Doing it once here keeps every later step small.

INPUTS (from the assembly results folder, found by filename pattern)
  19.*.contigtable    per-contig taxonomy, length, and per-sample abundance
  10.*.mappingstat    per-sample library sizes (how many reads each sample had)

OUTPUTS (written into <results>/01_input/)
  contig_abund.tsv    contig x sample abundance (TPM)
  contig_counts.tsv   contig x sample raw read counts
  contig_libsize.tsv  sample, total_reads, mapped_reads
  contig_tax.tsv      contig, length, and one column per taxonomic rank

WHY TWO ABUNDANCE UNITS ARE KEPT
  They answer different questions, and different later steps want different
  ones, so both are written.

  TPM         Length-normalised, so it is proportional to copy number. This is
              the right unit when adding up across contigs of different
              lengths. It matters here because contigs carrying a complete
              defense operon are long (an operon is 5-15 kb and has to fit on
              one contig), so a unit that is not length-normalised would
              systematically inflate exactly the contigs being counted.

  RAW READS   Raw count divided by library size, times a million, gives
              "per million reads". This is the unit most published surveys
              report, so it is kept for comparing against them.

NOTE ON MISSING COLUMNS
  If there are no TPM columns the script falls back to Coverage, which is also
  length-normalised and works for the same purposes. If there is no raw count
  column, the per-million-reads unit is simply unavailable and the script says
  so rather than guessing.
"""
import argparse, csv, glob, os, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("--sqm-res", required=True, help="SqueezeMeta results/ dir")
ap.add_argument("--proj", required=True)
ap.add_argument("--project-name", default=None,
                help="default: inferred from the contigtable filename")
a = ap.parse_args()

OUT = os.path.join(a.proj, "01_input")
os.makedirs(OUT, exist_ok=True)


def find_one(pattern, what):
    hits = sorted(glob.glob(os.path.join(a.sqm_res, pattern)))
    if not hits:
        sys.exit(f"Could not find {what} ({pattern}) in {a.sqm_res}")
    if len(hits) > 1:
        print(f"  note: {len(hits)} matches for {pattern}, using {hits[0]}")
    return hits[0]


CT = find_one("19.*.contigtable", "contig table")
print(f"contig table: {CT}")

# ---------------------------------------------------------------------------
# 1. contigtable
# ---------------------------------------------------------------------------
# Header looks like:
#   Contig ID  Tax  Disparity  GC perc  Length  Num genes  Bin ID
#   Coverage <S1>  TPM <S1>  Raw read count <S1>  Raw base count <S1>
#   Coverage <S2>  ...
# Column order and the exact set of per-sample fields vary between SqueezeMeta
# versions, so detect by prefix rather than position.
with open(CT) as fh:
    # skip any leading comment lines
    pos = fh.tell()
    line = fh.readline()
    while line.startswith("#") and "Contig" not in line:
        pos = fh.tell(); line = fh.readline()
    fh.seek(pos)
    rdr = csv.reader(fh, delimiter="\t")
    hdr = next(rdr)
    hdr = [h.lstrip("#").strip() for h in hdr]

    def cols_with(prefix):
        out = {}
        for i, h in enumerate(hdr):
            if h.lower().startswith(prefix.lower()):
                out[h[len(prefix):].strip()] = i
        return out

    tpm_cols = cols_with("TPM ")
    cov_cols = cols_with("Coverage ")
    cnt_cols = cols_with("Raw read count ")

    try:
        i_contig = next(i for i, h in enumerate(hdr)
                        if h.lower() in ("contig id", "contig", "contigid"))
    except StopIteration:
        sys.exit(f"No contig-ID column in header: {hdr[:8]}")
    i_tax = next((i for i, h in enumerate(hdr) if h.lower() == "tax"), None)
    i_len = next((i for i, h in enumerate(hdr) if h.lower() == "length"), None)

    samples = sorted(tpm_cols) or sorted(cov_cols)
    if not samples:
        sys.exit(f"No per-sample TPM or Coverage columns found.\n"
                 f"Header was:\n  " + "\n  ".join(hdr[:30]))
    print(f"  {len(samples)} samples: {', '.join(samples)}")
    if not tpm_cols:
        print("  WARNING no TPM columns; falling back to Coverage "
              "(also length-normalised, so still fine for the arms-race test)")
    if not cnt_cols:
        print("  WARNING no 'Raw read count' columns; the per-million-reads "
              "metric will be unavailable")

    rows_tpm, rows_cnt, rows_tax = [], [], []
    n = 0
    for row in rdr:
        if not row or len(row) <= i_contig:
            continue
        cid = row[i_contig]
        n += 1
        src = tpm_cols or cov_cols
        rows_tpm.append([cid] + [row[src[s]] if src[s] < len(row) else "0"
                                 for s in samples])
        if cnt_cols:
            rows_cnt.append([cid] + [row[cnt_cols[s]]
                                     if s in cnt_cols and cnt_cols[s] < len(row)
                                     else "0" for s in samples])
        if i_tax is not None and i_tax < len(row):
            rows_tax.append((cid, row[i_tax],
                             row[i_len] if i_len is not None
                             and i_len < len(row) else ""))

print(f"  {n} contigs")


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header); w.writerows(rows)
    print(f"wrote {os.path.basename(path)}: {len(rows)} rows")


write_tsv(os.path.join(OUT, "contig_abund.tsv"), ["contig"] + samples, rows_tpm)
if rows_cnt:
    write_tsv(os.path.join(OUT, "contig_counts.tsv"),
              ["contig"] + samples, rows_cnt)

# ---------------------------------------------------------------------------
# 2. taxonomy — SqueezeMeta tax strings look like
#    k_Bacteria;p_Bacillota;c_Bacilli;...;g_Genus;s_Genus species
# ---------------------------------------------------------------------------
RANKS = [("k", "superkingdom"), ("p", "phylum"), ("c", "class"),
         ("o", "order"), ("f", "family"), ("g", "genus"), ("s", "species")]
if rows_tax:
    out = []
    for cid, tx, ln in rows_tax:
        vals = {}
        for part in (tx or "").split(";"):
            part = part.strip()
            m = re.match(r"^([kpcofgs])_(.+)$", part)
            if m:
                vals[m.group(1)] = m.group(2).strip()
        out.append([cid, ln] + [vals.get(k, "") for k, _ in RANKS] + [tx])
    write_tsv(os.path.join(OUT, "contig_tax.tsv"),
              ["contig", "length"] + [r for _, r in RANKS] + ["tax_full"], out)
    named = sum(1 for r in out if r[7])          # genus column
    print(f"  genus assigned for {named}/{len(out)} contigs")
else:
    print("  no Tax column found — downstream steps will run without taxonomy")

# ---------------------------------------------------------------------------
# 3. library sizes from 10.*.mappingstat
# ---------------------------------------------------------------------------
MS = sorted(glob.glob(os.path.join(a.sqm_res, "10.*.mappingstat")))
if MS:
    print(f"\nmapping stats: {MS[0]}")
    lib = {}
    with open(MS[0]) as fh:
        hdr = None
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            p = [x.strip() for x in line.lstrip("#").split("\t")]
            if hdr is None and any("read" in x.lower() for x in p):
                hdr = [x.lower() for x in p]
                continue
            if hdr is None or len(p) < 2:
                continue
            d = dict(zip(hdr, p))
            s = p[0]

            def num(*keys):
                for k in keys:
                    for h in hdr:
                        if all(t in h for t in k.split()):
                            v = d.get(h, "").replace(",", "")
                            try:
                                return int(float(v))
                            except ValueError:
                                pass
                return 0
            lib[s] = (num("total reads", "total read"), num("mapped read"))
    if lib:
        write_tsv(os.path.join(OUT, "contig_libsize.tsv"),
                  ["sample", "total_reads", "mapped_reads"],
                  [[s, t, m] for s, (t, m) in sorted(lib.items())])
        unknown = [s for s in samples if s not in lib]
        if unknown:
            print(f"  WARNING no library size for: {unknown}")
    else:
        print("  could not parse mappingstat — see fallback note below")
else:
    print("\nNo 10.*.mappingstat found.")

if not os.path.exists(os.path.join(OUT, "contig_libsize.tsv")) and rows_cnt:
    # Fallback: total MAPPED reads = column sums of the raw-count matrix.
    # Published surveys normally normalise to TOTAL reads, so a mapped-read
    # denominator gives a slightly larger per-million value. That is fine for
    # comparing groups within your own data; say which denominator you used if
    # you quote the numbers alongside someone else's.
    tot = {s: 0 for s in samples}
    for r in rows_cnt:
        for s, v in zip(samples, r[1:]):
            try:
                tot[s] += int(float(v))
            except ValueError:
                pass
    write_tsv(os.path.join(OUT, "contig_libsize.tsv"),
              ["sample", "total_reads", "mapped_reads"],
              [[s, tot[s], tot[s]] for s in samples])
    print("  (fell back to column sums = total MAPPED reads)")

# ---------------------------------------------------------------------------
# 4. cross-check against samples.tsv
# ---------------------------------------------------------------------------
sheet = os.path.join(OUT, "samples.tsv")
if os.path.isfile(sheet):
    want = [r["sample"] for r in csv.DictReader(open(sheet), delimiter="\t")]
    miss = [s for s in want if s not in samples]
    extra = [s for s in samples if s not in want]
    print()
    if miss:
        print(f"  WARNING in samples.tsv but not in contigtable: {miss}")
    if extra:
        print(f"  WARNING in contigtable but not in samples.tsv: {extra}")
    if not miss and not extra:
        print("  sample names match samples.tsv. good.")

print("\nDone. Next: step 01b (bin tables), then step 02 (CRISPR caller).")
