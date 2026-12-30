# Anti-phage defense and virus-host linking in metagenomes.
# Detect defense systems per bin and infer virus-host associations.
# Configure input paths in config/config.yaml.
#
# Dry run: snakemake -n
# Local:   snakemake --cores 16 --use-conda
# SLURM:   snakemake --profile workflow/profiles/slurm

import os

configfile: "config/config.yaml"

RESULTS = config["results"]
ASM     = config["assembly_name"]
SCRIPTS = "workflow/scripts"

HOST   = config["host"]
VIRUS  = config["virus"]
PARAMS = config["params"]

# CRISPRCasTyper output directory.
CC = f"{RESULTS}/02_cctyper/{ASM}"


def res(rule_name, field, default):
    """Look up threads/memory/runtime for a rule, falling back to a default."""
    return config.get("resources", {}).get(rule_name, {}).get(field, default)


# Default targets (excludes optional step 07).
rule all:
    input:
        f"{RESULTS}/04_perbin/bin_summary.tsv",
        f"{RESULTS}/05_bridge/votu_host_map.tsv",
        f"{RESULTS}/06_spacers/spacer_links.tsv",


# STEP 01 - Input tables

# Extract contig abundance, counts, library sizes, and taxonomy.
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


# Extract contig-to-bin assignments, bin metadata, and quality tiers.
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


# STEP 02 - CRISPR-Cas detection

# Detect CRISPR-Cas operons, subtypes, arrays, and spacers.
# Reuse existing gene predictions via --gff and --prot.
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

        # Resolve database path from CCTYPER_DB_DIR or the installed package.
        DB=${{CCTYPER_DB_DIR:-$(python -c 'import cctyper, os; print(os.path.join(os.path.dirname(cctyper.__file__), "data"))')}}
        ls "$DB"/cctyper_profiles.hmm* >/dev/null 2>&1 || {{
          echo "No cctyper_profiles.hmm in $DB. Set CCTYPER_DB_DIR." >&2; exit 1; }}

        rm -rf {params.out}
        cctyper {input.assembly} {params.out} \
            --db "$DB" --gff {input.gff} --prot {input.proteins} \
            --threads {threads} --no_plot

        # Validate operon or array output.
        [[ -s {params.out}/cas_operons.tab || -s {params.out}/crisprs_all.tab ]] || {{
          echo "cctyper produced no operon or array tables" >&2; exit 1; }}
        """


# STEP 03 - Defense and anti-defense detection

# Rename proteins to <contig>_<number> in gene order for gembase mode.
# Contig-specific identifiers prevent cross-contig system calls.
# Retain original protein IDs in a mapping table.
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


# Run DefenseFinder for defense and anti-defense (-A) system detection.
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

        # Validate systems tables.
        for f in {output.host} {output.anti}; do
          [[ -s $f ]] || {{ echo "No systems table written: $f" >&2; exit 1; }}
        done
        """


# STEP 04 - Defense systems per bin

# Assign systems to bins and summarize by bin and genus.
# Report normalized rates and the association between counts and completeness.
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


# STEP 05 - Virus-host assignment

# Resolve viral genomes to source contigs and extract prophage flanks.
# Exclude viral sequence from flank-based host assignment.
# Non-integrated viruses are evaluated using spacer matches (step 06).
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


# Align prophage flanks to the host assembly using megablast.
# Apply host-assignment thresholds in step 05c.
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


# Align CRISPR spacers to viral genomes using blastn-short.
# Use a permissive E-value threshold for short alignments.
# Apply identity, coverage, and mismatch thresholds in step 06.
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

        # Pool spacer FASTAs and convert IDs from <array>:<n> to <array>|sp<n>.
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


# Aggregate flank alignment support by bin and assign host confidence.
# Ambiguous matches remain unassigned.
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


# STEP 06 - CRISPR spacer-based virus-host linking

# Filter spacer alignments and assign matches to source arrays and bins.
# Compare spacer-based associations with flank-based host assignments.
# Retain CRISPR-Cas subtype provenance and optional anti-defense annotations.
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


# STEP 07 - Direct mapping comparison (optional)
# Run: snakemake compare_direct_mapping

# Align viral genomes directly to the host assembly.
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


# Compare direct and flank-based host assignments by viral genome.
# Evaluate bin quality and potential viral-contig misbinning.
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
