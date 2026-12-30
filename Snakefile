# =============================================================================
#  Anti-phage defense and virus-host linking, as a Snakemake workflow.
#
#  WHAT THIS WORKFLOW DOES, IN ONE PARAGRAPH
#    You give it an assembled, binned metagenome and a set of viral genomes
#    found in the same data. It finds the anti-phage defense systems carried by
#    each bacterial genome, works out which bacterial genome each virus came
#    from, and finds the cases where a bacterium's CRISPR memory matches a virus
#    living in that same genome.
#
#  HOW TO RUN IT
#    Edit config/config.yaml so it points at your files, then:
#
#      snakemake -n                                  # dry run: shows the plan
#      snakemake --cores 16 --use-conda              # run on this machine
#      snakemake --profile workflow/profiles/slurm   # run on a SLURM cluster
#
#    Every rule below states what it does and why. Read the rule, not just the
#    command.
#
#  THE SHAPE OF THE WORKFLOW
#
#    01a contig tables  ─┐
#    01b bin tables     ─┼─> 04 defense per bin          (the host result)
#    02 CRISPR caller   ─┤
#    03 DefenseFinder   ─┘
#
#    05a flanks -> 05b align -> 05c host calls   (which genome hosts each virus)
#    02 spacers -> 05b align -> 06 spacer links  (CRISPR memory vs. viruses)
#
#    07 is an optional check you run once, to confirm the 05 route is earning
#    its keep on your data.
# =============================================================================

import os

configfile: "config/config.yaml"

RESULTS = config["results"]
ASM     = config["assembly_name"]
SCRIPTS = "workflow/scripts"

HOST   = config["host"]
VIRUS  = config["virus"]
PARAMS = config["params"]

# The CRISPR caller writes into its own folder named after the assembly.
CC = f"{RESULTS}/02_cctyper/{ASM}"


def res(rule_name, field, default):
    """Look up threads/memory/runtime for a rule, falling back to a default."""
    return config.get("resources", {}).get(rule_name, {}).get(field, default)


# -----------------------------------------------------------------------------
#  The default target: everything the workflow produces, except the optional
#  check in step 07. Ask for that one by name when you want it:
#      snakemake compare_direct_mapping
# -----------------------------------------------------------------------------
rule all:
    input:
        f"{RESULTS}/04_perbin/bin_summary.tsv",
        f"{RESULTS}/05_bridge/votu_host_map.tsv",
        f"{RESULTS}/06_spacers/spacer_links.tsv",


# =============================================================================
#  STEP 01 - reformat what the assembly already gave you
# =============================================================================

# WHAT: splits the wide contig table into four small, plain tables.
# WHY:  every later step needs contig abundance, length and taxonomy. Parsing
#       the wide table once here keeps all the later steps small and fast.
# IN:   the assembly results folder (contig table + mapping stats)
# OUT:  contig_abund.tsv, contig_counts.tsv, contig_libsize.tsv, contig_tax.tsv
rule contig_tables:
    input:
        contigtable = HOST["contigtable"],
        mappingstat = HOST["mappingstat"],
    output:
        abund = f"{RESULTS}/01_input/contig_abund.tsv",
        tax   = f"{RESULTS}/01_input/contig_tax.tsv",
    params:
        sqm_res = HOST["results_dir"],
        proj    = RESULTS,
    log:
        f"{RESULTS}/logs/01a_contig_tables.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/01a_contig_tables.py "
        "--sqm-res {params.sqm_res} --proj {params.proj} > {log} 2>&1"


# WHAT: writes which contig is in which bin, and what is known about each bin.
# WHY:  a bin is a draft genome, and this workflow counts defense systems per
#       genome rather than per sample. Counting per genome is independent of
#       how deeply each sample was sequenced; counting per sample is not.
# IN:   the assembly results folder (contig table + bin table)
# OUT:  contig_to_bin.tsv, bin_meta.tsv (with completeness and a quality tier)
rule bin_tables:
    input:
        contigtable = HOST["contigtable"],
        bintable    = HOST["bintable"],
    output:
        c2b  = f"{RESULTS}/01_input/contig_to_bin.tsv",
        meta = f"{RESULTS}/01_input/bin_meta.tsv",
    params:
        sqm_res = HOST["results_dir"],
        proj    = RESULTS,
    log:
        f"{RESULTS}/logs/01b_bin_tables.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/01b_bin_tables.py "
        "--sqm-res {params.sqm_res} --proj {params.proj} > {log} 2>&1"


# =============================================================================
#  STEP 02 - find CRISPR-Cas systems, arrays and spacers
# =============================================================================

# WHAT: runs CRISPRCasTyper over the whole assembly in one go.
# WHY:  this gives three things nothing else here provides: the CRISPR-Cas
#       subtype of each operon, the location of each CRISPR array, and the
#       actual spacer sequences. Step 06 cannot exist without those spacers.
# WHY --gff AND --prot: these hand the caller the gene predictions your
#       annotation already made, instead of letting it predict genes again.
#       A Cas gene it reports is then literally the same open reading frame
#       your annotation describes, which keeps every table consistent. Array
#       detection still reads the nucleotide assembly, so that is needed too.
# IN:   assembly FASTA, proteins, GFF
# OUT:  a folder of tables, plus one spacer FASTA per array
rule crispr_caller:
    input:
        assembly = HOST["assembly"],
        proteins = HOST["proteins"],
        gff      = HOST["gff"],
    output:
        done = touch(f"{RESULTS}/02_cctyper/{ASM}.done"),
    params:
        out = CC,
    log:
        f"{RESULTS}/logs/02_crispr_caller.log",
    threads:
        res("crispr_caller", "threads", 24)
    resources:
        mem_mb  = res("crispr_caller", "mem_mb", 64000),
        runtime = res("crispr_caller", "runtime", 480),
    conda:
        "workflow/envs/main.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail

        # The packaged database location differs between installs, so ask the
        # installed package where its own data lives unless told otherwise.
        DB=${{CCTYPER_DB_DIR:-$(python -c 'import cctyper, os; print(os.path.join(os.path.dirname(cctyper.__file__), "data"))')}}
        ls "$DB"/cctyper_profiles.hmm* >/dev/null 2>&1 || {{
          echo "No cctyper_profiles.hmm in $DB. Set CCTYPER_DB_DIR." >&2; exit 1; }}

        rm -rf {params.out}
        cctyper {input.assembly} {params.out} \
            --db "$DB" --gff {input.gff} --prot {input.proteins} \
            --threads {threads} --no_plot

        # The caller can exit 0 having produced nothing usable, so check that a
        # table actually exists before letting the workflow continue.
        [[ -s {params.out}/cas_operons.tab || -s {params.out}/crisprs_all.tab ]] || {{
          echo "cctyper produced no operon or array tables" >&2; exit 1; }}
        """


# =============================================================================
#  STEP 03 - find defense and anti-defense systems in the host proteins
# =============================================================================

# WHAT: renames every protein to <contig>_<00001, 00002, ...> in gene order.
# WHY:  this is not cosmetic, it prevents a serious false positive. Given a
#       plain protein file, DefenseFinder treats the WHOLE file as one genome
#       in gene order, and on a metagenome it will assemble a "system" out of
#       genes sitting on unrelated contigs in different organisms. Running it
#       with --db-type gembase stops that, but gembase requires exactly this
#       naming to tell the contigs apart.
# IN:   host proteins + GFF
# OUT:  renamed FASTA and a map back to the original names
rule defensefinder_prep:
    input:
        faa = HOST["proteins"],
        gff = HOST["gff"],
    output:
        faa = f"{RESULTS}/03_defensefinder/host.faa",
        map = f"{RESULTS}/03_defensefinder/host_id_map.tsv",
    log:
        f"{RESULTS}/logs/03_defensefinder_prep.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/03_defensefinder_prep.py --faa {input.faa} "
        "--gff {input.gff} --out-faa {output.faa} --out-map {output.map} "
        "> {log} 2>&1"


# WHAT: runs DefenseFinder twice over the renamed proteins.
# WHY TWICE: the first pass finds the host's own defense systems (restriction
#       modification, Thoeris, CBASS and so on). The -A pass finds anti-defense
#       systems: proteins that disable those defenses. You need both sides to
#       talk about an arms race at all.
# IN:   the renamed protein FASTA from the previous rule
# OUT:  two systems tables, one per pass
rule defensefinder:
    input:
        faa = f"{RESULTS}/03_defensefinder/host.faa",
    output:
        host = f"{RESULTS}/03_defensefinder/host/host_defense_finder_systems.tsv",
        anti = f"{RESULTS}/03_defensefinder/anti/host_defense_finder_systems.tsv",
    params:
        models = config["databases"]["defensefinder_models"],
        outdir = f"{RESULTS}/03_defensefinder",
    log:
        f"{RESULTS}/logs/03_defensefinder.log",
    threads:
        res("defensefinder", "threads", 16)
    resources:
        mem_mb  = res("defensefinder", "mem_mb", 32000),
        runtime = res("defensefinder", "runtime", 480),
    conda:
        "workflow/envs/defensefinder.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail
        [[ -d {params.models} ]] || {{
          echo "DefenseFinder models not found at {params.models}." >&2
          echo "Install them once with: defense-finder update --models-dir <dir>" >&2
          exit 1; }}

        mkdir -p {params.outdir}/host {params.outdir}/anti

        # Host defense systems.
        defense-finder run --db-type gembase --models-dir {params.models} \
            --skip-model-version-check -w {threads} \
            --index-dir {params.outdir}/host/idx \
            -o {params.outdir}/host {input.faa}

        # Anti-defense systems (-A).
        defense-finder run -A --db-type gembase --models-dir {params.models} \
            --skip-model-version-check -w {threads} \
            --index-dir {params.outdir}/anti/idx \
            -o {params.outdir}/anti {input.faa}

        # It can exit 0 having written nothing useful, so check.
        for f in {output.host} {output.anti}; do
          [[ -s $f ]] || {{ echo "No systems table written: $f" >&2; exit 1; }}
        done
        """


# =============================================================================
#  STEP 04 - the host result: defense repertoire of each genome
# =============================================================================

# WHAT: assigns every system found above to the bin its contig belongs to, and
#       summarises per bin and per genus.
# WHY:  this is the answer to "are some of these organisms better equipped to
#       defend themselves than others?", asked in a way that depth cannot fake.
# WATCH OUT: raw counts are not comparable between bins of different
#       completeness. The script reports that correlation itself, and gives two
#       corrected rates. Use a corrected one and say which.
# IN:   steps 01, 02 and 03
# OUT:  bin_summary.tsv and four companion tables, plus a readable results.txt
rule defense_per_bin:
    input:
        c2b     = f"{RESULTS}/01_input/contig_to_bin.tsv",
        meta    = f"{RESULTS}/01_input/bin_meta.tsv",
        tax     = f"{RESULTS}/01_input/contig_tax.tsv",
        cc      = f"{RESULTS}/02_cctyper/{ASM}.done",
        df_host = f"{RESULTS}/03_defensefinder/host/host_defense_finder_systems.tsv",
        df_anti = f"{RESULTS}/03_defensefinder/anti/host_defense_finder_systems.tsv",
        id_map  = f"{RESULTS}/03_defensefinder/host_id_map.tsv",
    output:
        summary = f"{RESULTS}/04_perbin/bin_summary.tsv",
        results = f"{RESULTS}/04_perbin/results.txt",
    params:
        proj        = RESULTS,
        contigtable = HOST["contigtable"],
        min_comp    = PARAMS["bin_quality"]["min_completeness"],
        max_cont    = PARAMS["bin_quality"]["max_contamination"],
        min_n       = PARAMS["bin_quality"]["min_bins_per_taxon"],
    log:
        f"{RESULTS}/logs/04_defense_per_bin.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/04_defense_per_bin.py --proj {params.proj} "
        "--contigtable {params.contigtable} --min-comp {params.min_comp} "
        "--max-cont {params.max_cont} --min-taxa-n {params.min_n} > {log} 2>&1"


# =============================================================================
#  STEP 05 - which genome does each virus belong to?
# =============================================================================

# WHAT: resolves each viral genome to the contig it was found on, and cuts out
#       the host DNA flanking each integrated prophage.
# WHY FLANKS, NOT THE VIRUS: phage sequence is shared between different host
#       genomes, so aligning a virus to the assembly says little about who its
#       host is. The bacterial DNA either side of an integrated prophage is not
#       shared: it is the host chromosome, and it is what puts a contig in a
#       bin. So the flanks are the evidence, and the virus itself is discarded.
# NOTE: free (non-integrated) viruses have no flanks and get no host here. They
#       are handled, partially, by CRISPR spacers in step 06.
# IN:   viral genomes + the assemblies they were found on
# OUT:  votu_source_map.tsv, provirus_flanks.fna
rule virus_source_map:
    input:
        reps = VIRUS["genomes"],
    output:
        map    = f"{RESULTS}/05_bridge/votu_source_map.tsv",
        flanks = f"{RESULTS}/05_bridge/provirus_flanks.fna",
    params:
        proj      = RESULTS,
        asm_dir   = VIRUS["assemblies_dir"],
        max_flank = PARAMS["flank"]["max"],
        min_flank = PARAMS["flank"]["min"],
    log:
        f"{RESULTS}/logs/05a_virus_source_map.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/05a_virus_source_map.py --proj {params.proj} "
        "--votu-reps {input.reps} --asm-dir {params.asm_dir} "
        "--max-flank {params.max_flank} --min-flank {params.min_flank} "
        "> {log} 2>&1"


# WHAT: aligns the prophage flanks to the host assembly.
# WHY megablast: the flank and the host contig are two assemblies of the same
#       reads, so a true match is near-identical. megablast's longer seed is
#       both the correct choice and much faster than a sensitive search.
# WHY the output is raw: no filtering happens here. Every threshold lives in
#       the next rule, so changing your mind about a cutoff never means
#       re-running the alignment.
# IN:   provirus_flanks.fna, host assembly
# OUT:  flanks_vs_assembly.raw.tsv
rule align_flanks:
    input:
        flanks   = f"{RESULTS}/05_bridge/provirus_flanks.fna",
        assembly = HOST["assembly"],
    output:
        raw = f"{RESULTS}/05_bridge/flanks_vs_assembly.raw.tsv",
    params:
        db = f"{RESULTS}/05_bridge/assembly_db",
    log:
        f"{RESULTS}/logs/05b_align_flanks.log",
    threads:
        res("align_flanks", "threads", 16)
    resources:
        mem_mb  = res("align_flanks", "mem_mb", 32000),
        runtime = res("align_flanks", "runtime", 240),
    conda:
        "workflow/envs/main.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail
        makeblastdb -in {input.assembly} -dbtype nucl -out {params.db} > /dev/null
        blastn -task megablast \
            -query {input.flanks} -db {params.db} \
            -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen' \
            -evalue 1e-20 -perc_identity 95 -max_target_seqs 50 \
            -num_threads {threads} -out {output.raw}
        echo "raw flank hits: $(wc -l < {output.raw})"
        """


# WHAT: aligns every CRISPR spacer against every viral genome.
# WHY blastn-short: a spacer is only about 30 to 45 bases. Default settings
#       will not reliably find a match that short, so the short-sequence task
#       is required, not optional.
# WHY the loose e-value: a 35-base exact match scores around 1e-4 against a
#       small database, but a 30-base match with one mismatch can sit near 0.1.
#       Filtering on e-value here would throw away real matches. The real
#       filter is identity, coverage and mismatch count, and it lives in step
#       06. Do not tighten this.
# IN:   spacer FASTAs from step 02, viral genomes
# OUT:  spacers_all.fna, spacers_vs_votus.raw.tsv
rule align_spacers:
    input:
        cc   = f"{RESULTS}/02_cctyper/{ASM}.done",
        reps = VIRUS["genomes"],
    output:
        spacers = f"{RESULTS}/06_spacers/spacers_all.fna",
        raw     = f"{RESULTS}/06_spacers/spacers_vs_votus.raw.tsv",
    params:
        cc_dir = CC,
        db     = f"{RESULTS}/06_spacers/votu_db",
    log:
        f"{RESULTS}/logs/05b_align_spacers.log",
    threads:
        res("align_spacers", "threads", 16)
    resources:
        mem_mb  = res("align_spacers", "mem_mb", 32000),
        runtime = res("align_spacers", "runtime", 240),
    conda:
        "workflow/envs/main.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail
        [[ -d {params.cc_dir}/spacers ]] || {{
          echo "No spacers folder in {params.cc_dir}" >&2; exit 1; }}

        # Pool the one-FASTA-per-array spacer files. The caller names spacers
        # <array>:<n>; rewrite that to <array>|sp<n>, because contig names
        # contain underscores and colons do not survive every tool downstream,
        # so a pipe is the only separator that can be split back off reliably.
        awk '/^>/ {{ n=index($0,":"); print substr($0,1,n-1) "|sp" substr($0,n+1); next }} {{ print }}' \
            {params.cc_dir}/spacers/*.fa > {output.spacers}
        echo "spacers: $(grep -c '^>' {output.spacers})"

        makeblastdb -in {input.reps} -dbtype nucl -out {params.db} > /dev/null
        blastn -task blastn-short \
            -query {output.spacers} -db {params.db} \
            -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen' \
            -evalue 1 -max_target_seqs 100 \
            -num_threads {threads} -out {output.raw}
        echo "raw spacer hits: $(wc -l < {output.raw})"
        """


# WHAT: turns the flank alignments into a host call per prophage.
# WHY support is summed per bin, not per contig: a genome is spread over many
#       contigs, so two contigs of one bin both matching is corroboration, not
#       a conflict. Summing per contig would make every well-recovered host
#       look ambiguous.
# WATCH OUT: flanks can contain repeated sequence that matches many genomes.
#       Every call therefore carries a confidence label, and "ambiguous" means
#       there is no host call, not a weak one.
# IN:   flank alignments, bin tables
# OUT:  votu_host_map.tsv, votu_host_support.tsv, bridge_results.txt
rule assign_hosts:
    input:
        raw  = f"{RESULTS}/05_bridge/flanks_vs_assembly.raw.tsv",
        map  = f"{RESULTS}/05_bridge/votu_source_map.tsv",
        c2b  = f"{RESULTS}/01_input/contig_to_bin.tsv",
        meta = f"{RESULTS}/01_input/bin_meta.tsv",
    output:
        hosts   = f"{RESULTS}/05_bridge/votu_host_map.tsv",
        results = f"{RESULTS}/05_bridge/bridge_results.txt",
    params:
        proj    = RESULTS,
        samples = ("--samples " + config["samples"]
                   if config.get("samples") else ""),
        min_aln = PARAMS["host_call"]["min_alignment"],
        min_bp  = PARAMS["host_call"]["min_bases"],
    log:
        f"{RESULTS}/logs/05c_assign_hosts.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/05c_assign_hosts.py --proj {params.proj} "
        "--min-aln {params.min_aln} --min-bp {params.min_bp} "
        "{params.samples} > {log} 2>&1"


# =============================================================================
#  STEP 06 - CRISPR memory against the viruses
# =============================================================================

# WHAT: filters the spacer alignments down to real protospacer matches, then
#       asks whose array it was and which virus it hit.
# WHY THIS IS THE STRONGEST EVIDENCE HERE: a spacer is a physical record that
#       this bacterial lineage survived an encounter with that virus. Unlike
#       any abundance correlation, it is a single observation inside one
#       genome, so sequencing depth affects whether you see it but never
#       whether it is true.
# THE RESULT TO LOOK FOR: an array in bin X matching a prophage that step 05
#       independently placed in bin X. Those two routes share no evidence, so
#       agreement between them means something.
# WATCH OUT: keep the subtype_provenance column when you report a match. The
#       match itself can be perfect while the subtype label on it is the weak
#       part of the claim.
# IN:   spacer alignments, CRISPR tables, bin tables, host calls from step 05
# OUT:  spacer_links.tsv, armsrace_candidates.tsv, votu_spacer_hosts.tsv
rule spacer_links:
    input:
        raw   = f"{RESULTS}/06_spacers/spacers_vs_votus.raw.tsv",
        cc    = f"{RESULTS}/02_cctyper/{ASM}.done",
        hosts = f"{RESULTS}/05_bridge/votu_host_map.tsv",
        src   = f"{RESULTS}/05_bridge/votu_source_map.tsv",
        c2b   = f"{RESULTS}/01_input/contig_to_bin.tsv",
    output:
        links    = f"{RESULTS}/06_spacers/spacer_links.tsv",
        armsrace = f"{RESULTS}/06_spacers/armsrace_candidates.tsv",
        results  = f"{RESULTS}/06_spacers/results.txt",
    params:
        proj      = RESULTS,
        asm       = ASM,
        ads       = ("--ads-hmmscan " + VIRUS["anti_defense_hmm"]
                     if VIRUS.get("anti_defense_hmm") else ""),
        pident    = PARAMS["spacer"]["min_identity"],
        cov       = PARAMS["spacer"]["min_coverage"],
        mismatch  = PARAMS["spacer"]["max_mismatch"],
        acr_e     = PARAMS["spacer"]["acr_max_evalue"],
    log:
        f"{RESULTS}/logs/06_spacer_links.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/06_spacer_links.py --proj {params.proj} "
        "--assembly-name {params.asm} --min-pident {params.pident} "
        "--min-cov {params.cov} --max-mismatch {params.mismatch} "
        "--acr-max-evalue {params.acr_e} {params.ads} > {log} 2>&1"


# =============================================================================
#  STEP 07 - optional: is the step 05 bridge worth it on your data?
# =============================================================================
#  Not part of `rule all`. Run it once, by name, if you want to know what a
#  simpler shortcut would cost you:  snakemake compare_direct_mapping
# =============================================================================

# WHAT: aligns the viral genomes straight to the host assembly, as an
#       alternative to the flank bridge.
# WHY:  so the next rule can compare the two routes on real numbers.
rule align_virus_to_assembly:
    input:
        reps = VIRUS["genomes"],
        db   = f"{RESULTS}/05_bridge/flanks_vs_assembly.raw.tsv",
    output:
        raw = f"{RESULTS}/07_merged_check/votu_vs_assembly.tsv",
    params:
        db = f"{RESULTS}/05_bridge/assembly_db",
    log:
        f"{RESULTS}/logs/07_align_virus.log",
    threads:
        res("align_virus_to_assembly", "threads", 8)
    resources:
        mem_mb  = res("align_virus_to_assembly", "mem_mb", 16000),
        runtime = res("align_virus_to_assembly", "runtime", 120),
    conda:
        "workflow/envs/main.yaml"
    shell:
        r"""
        exec > {log} 2>&1
        set -euo pipefail
        blastn -query {input.reps} -db {params.db} \
            -outfmt '6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore' \
            -evalue 1e-20 -perc_identity 95 -max_target_seqs 50 \
            -num_threads {threads} -out {output.raw}
        """


# WHAT: puts the two routes side by side, prophage by prophage.
# HOW TO READ IT: look at the quality tier of any host call the shortcut would
#       lose, and compare virus length against contig length for any it appears
#       to gain. A "gain" where the two lengths match is the binner putting a
#       phage contig inside a bacterial genome, which is an artifact and not a
#       host assignment.
rule compare_direct_mapping:
    input:
        raw   = f"{RESULTS}/07_merged_check/votu_vs_assembly.tsv",
        hosts = f"{RESULTS}/05_bridge/votu_host_map.tsv",
        src   = f"{RESULTS}/05_bridge/votu_source_map.tsv",
        meta  = f"{RESULTS}/01_input/bin_meta.tsv",
    output:
        table   = f"{RESULTS}/07_merged_check/comparison.tsv",
        results = f"{RESULTS}/07_merged_check/results.txt",
    params:
        proj  = RESULTS,
        qcov  = PARAMS["direct_check"]["min_qcov"],
    log:
        f"{RESULTS}/logs/07_compare_direct_mapping.log",
    conda:
        "workflow/envs/main.yaml"
    shell:
        "python {SCRIPTS}/07_compare_direct_mapping.py --proj {params.proj} "
        "--min-qcov {params.qcov} > {log} 2>&1"
