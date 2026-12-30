#!/usr/bin/env python3
# =============================================================================
# common_io.py - shared readers for the viral annotation tables.
#
# WHAT THIS IS
#   Helper functions used by more than one step. It is not a step itself and
#   is never run on its own.
#
# WHY IT EXISTS
#   The viral annotation pipeline (MVP) writes the same information in more
#   than one file layout, and the steps here have to cope with all of them.
#
#   1. DELIMITER. The same table is written as .tsv in the module folders and
#      as .csv in the summary folder. So the delimiter is detected from the
#      header line rather than assumed.
#
#   2. TWO ANTI-DEFENSE TABLE LAYOUTS, with different column names:
#
#        ..._hmmscan_ADS_parsed.tsv   raw HMM search results, parsed
#            Query | Hit family | Hit CLAN | Defense type | Domain c-evalue
#
#        ..._Parsed_ADS.tsv           HMM search and DIAMOND results merged
#            Viral_gene_ID | ADS_Hit_family | ADS_Defense_type | ADS_evalue
#
#      read_ads() reads either one and returns the same shape:
#            gene, contig, family, defense_type, clan, evalue, score
#
# ONE IMPORTANT WARNING
#   Do not substitute the big merged gene annotation file for the anti-defense
#   file. The merged file (..._GENOMAD_PHROGS_PFAM_ADS_Filtered.*) does have
#   ADS_* columns, but they are filled in for only a tiny fraction of genes.
#   It is fine for general gene annotation; it is not usable for anti-defense
#   or anti-CRISPR work. Use the standalone ADS file.
# =============================================================================
import csv
import os
import re

__all__ = ["sniff_delim", "read_rows", "read_ads", "best_per_pair",
           "acr_subtype", "adf_acr_family", "ADF_COUNTERS", "contig_of", "read_hmm_detail", "read_diamond_ads"]


def sniff_delim(path):
    """Tab or comma, decided from the header line."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        head = fh.readline()
    return "\t" if head.count("\t") >= head.count(",") else ","


def read_rows(path, skip_embedded_headers=True):
    """Read any MVP table as a list of dicts.

    Some MVP files concatenate two sections, each carrying its own header row
    mid-file. Those rows are dropped when skip_embedded_headers is set: a data
    row whose first field equals the first column's name is a header.
    """
    d = sniff_delim(path)
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rdr = csv.DictReader(fh, delimiter=d)
        first_col = rdr.fieldnames[0] if rdr.fieldnames else None
        known_headers = {"Query", "qseqid", "Viral_gene_ID", first_col}
        out = []
        for r in rdr:
            if skip_embedded_headers and r.get(first_col) in known_headers:
                continue
            out.append(r)
    return out


def contig_of(gene_id):
    """Strip the trailing _<gene number> to recover the contig name.

    SampleA_contig_288_1_34918_17  ->  SampleA_contig_288_1_34918
    """
    return re.sub(r"_\d+$", "", str(gene_id))


# which column holds what, per schema
# (gene, family, defense_type, clan, clan_defense_type, evalue, score)
_SCHEMAS = [
    ("Viral_gene_ID", "ADS_Hit_family", "ADS_Defense_type", "ADS_Hit_CLAN",
     "ADS_Hit_CLAN_Defense_type", "ADS_evalue", "ADS_score"),
    ("Query", "Hit family", "Defense type", "Hit CLAN",
     "Hit CLAN defense type", "Domain c-evalue", "Domain score"),
]


def read_ads(path, max_evalue=None):
    """Read either ADS layout and return normalised dicts.

    Keys: gene, contig, family, defense_type, clan, clan_defense_type,
          system, evalue, score

    `system` is defense_type when present, else clan_defense_type, else
    "unspecified" — the ADS tables frequently leave the per-family field blank
    while filling the CLAN-level one, so neither alone is sufficient.

    NOTE on semantics: `defense_type` names the host system a phage protein
    COUNTERS, not one the phage carries. "CRISPR-Cas" there means ANTI-CRISPR.
    dbAPIS proper excludes anti-CRISPRs, so MVP merges a separate Acr HMM set —
    which is why anti-CRISPR detection keys on families starting "Acr".
    """
    rows = read_rows(path)
    if not rows:
        return []
    cols = set(rows[0])

    schema = next((s for s in _SCHEMAS if s[0] in cols and s[1] in cols), None)
    if schema is None:
        raise SystemExit(
            f"{os.path.basename(path)}: unrecognised ADS layout.\n"
            f"  columns found: {sorted(cols)}\n"
            f"  expected either 'Viral_gene_ID'+'ADS_Hit_family' "
            f"(Parsed_ADS) or 'Query'+'Hit family' (hmmscan_ADS_parsed).")
    g, f, d, c, cd, e, s = schema

    out = []
    for r in rows:
        try:
            ev = float(r.get(e))
        except (TypeError, ValueError):
            continue
        if max_evalue is not None and ev > max_evalue:
            continue
        gene = r.get(g, "")
        if not gene:
            continue
        # `defense_type` is often blank while the CLAN-level one is filled;
        # `system` is the best readable name available for either.
        dt = (r.get(d) or "").strip()
        cdt = (r.get(cd) or "").strip()
        out.append(dict(gene=gene, contig=contig_of(gene),
                        family=(r.get(f) or ""), defense_type=dt,
                        clan=(r.get(c) or ""), clan_defense_type=cdt,
                        system=(dt or cdt or "unspecified"),
                        evalue=ev, score=r.get(s, "")))
    return out


def best_per_pair(ads_rows):
    """Collapse to the best (lowest) e-value per (gene, family).

    Required: the ADS tables list EVERY domain hit, so a single long protein can
    contribute seven rows for one family with e-values spanning orders of
    magnitude. That is a repeat artifact, not seven domains, and counting rows
    inflates the result several-fold.
    """
    best = {}
    for r in ads_rows:
        k = (r["gene"], r["family"])
        if k not in best or r["evalue"] < best[k]["evalue"]:
            best[k] = r
    return list(best.values())


_ACR_PATTERNS = (
    (r"^AcrIIA", "II-A"), (r"^AcrIIC", "II-C"), (r"^AcrIF", "I-F"),
    (r"^AcrIE", "I-E"),   (r"^AcrIC", "I-C"),  (r"^AcrID", "I-D"),
    (r"^AcrVIA", "VI-A"), (r"^AcrVA", "V-A"),  (r"^AcrIII", "III"),
)


def acr_subtype(family):
    """Anti-CRISPR family name -> the CRISPR-Cas subtype it counters.

    Longer prefixes are tested first (AcrVIA before AcrVA, AcrIIA before AcrIC)
    so the mapping is not order-dependent on the caller.
    """
    fam = str(family)
    for pat, st in sorted(_ACR_PATTERNS, key=lambda x: -len(x[0])):
        if re.match(pat, fam):
            return st
    return "other"


def adf_acr_family(name):
    """AntiDefenseFinder Acr model name -> the casing acr_subtype() expects.

    ADF names its models in lower case (acriia1, acrvia1lse); MVP's Acr HMMs
    use AcrIIA1. Only the part after "acr" is upper-cased.
    """
    n = str(name)
    return "Acr" + n[3:].upper() if n.lower().startswith("acr") else n


# which host system each AntiDefenseFinder type counters (DefenseFinder names).
# DefenseFinder splits RM by type; phage methyltransferases (the anti-RM calls)
# protect against Types I-III, which cut UNmodified DNA. Type IV systems
# (McrBC, GmrSD) cut MODIFIED DNA, so they are deliberately not counted.
# Anti_RecBCD has no entry: RecBCD is housekeeping, not a DefenseFinder system.
RM_COUNTERED = ("RM_Type_I", "RM_Type_II", "RM_Type_IIG", "RM_Type_III")
ADF_COUNTERS = {"Anti_RM": RM_COUNTERED, "Anti_CRISPR": "Cas",
                "Anti_Thoeris": "Thoeris", "Anti_CBASS": "CBASS",
                "Anti_Pycsar": "Pycsar", "Anti_BREX": "BREX",
                "Anti_Gabija": "Gabija", "Anti_Hachiman": "Hachiman",
                "Anti_Retron": "Retron", "Anti_DSR": "DSR", "Anti_Dnd": "Dnd",
                "Anti_DarTG": "DarTG"}


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def read_hmm_detail(path):
    """..._hmmscan_ADS_parsed.tsv with alignment geometry, best domain per
    (gene, family).

    Keys: gene, family, system, evalue (domain c-evalue), bits, hmm_cov
    (fraction of the family HMM the best domain spans).

    The Parsed_ADS file drops this geometry, which is why it cannot tell a
    full-length hit from a 22%-of-the-model fragment at the same e-value.
    """
    best = {}
    for r in read_rows(path):
        e, fl = _num(r.get("Domain c-evalue")), _num(r.get("Family len"))
        hf, ht = _num(r.get("HMM from")), _num(r.get("HMM to"))
        if e is None or not fl or hf is None or ht is None:
            continue
        k = (r["Query"], r["Hit family"])
        if k in best and best[k]["evalue"] <= e:
            continue
        best[k] = dict(gene=r["Query"], family=r["Hit family"],
                       system=((r.get("Defense type") or "").strip()
                               or (r.get("Hit CLAN defense type") or "").strip()
                               or "unspecified"),
                       evalue=e, bits=_num(r.get("Domain score")),
                       hmm_cov=(ht - hf + 1) / fl)
    return best


def read_diamond_ads(path):
    """..._diamond_ADS_parsed.tsv, best hit per (gene, family).

    Keys: gene, family, system, evalue, pident, qcov (fraction of the phage
    protein aligned). Subjects are dbAPIS/Acr family members, including
    IMG/VR homologs -- similarity to a family member, not necessarily to an
    experimentally validated protein.
    """
    best = {}
    for r in read_rows(path):
        e = _num(r.get("evalue"))
        if e is None:
            continue
        k = (r["qseqid"], r["famid"])
        if k in best and best[k]["evalue"] <= e:
            continue
        best[k] = dict(gene=r["qseqid"], family=r["famid"],
                       system=((r.get("Defense type") or "").strip()
                               or (r.get("Hit CLAN defense type") or "").strip()
                               or "unspecified"),
                       evalue=e, pident=_num(r.get("pident")),
                       qcov=_num(r.get("qcov")))
    return best
