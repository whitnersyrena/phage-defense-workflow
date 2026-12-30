# Anti-phage defense and virus-host linking in metagenomes

## Objective

Snakemake workflow for identifying defense and anti-defense systems in assembled metagenomes and linking viral genomes to host metagenome-assembled genomes (MAGs).

- Identify and quantify defense systems per MAG.
- Assign prophages to host MAGs using flanking sequences.
- Identify virus-host associations using CRISPR spacer matches.
- Identify candidate defense-anti-defense interactions.

## Dependencies

- [Conda](https://docs.conda.io) or Mamba
- [Snakemake](https://snakemake.readthedocs.io) >=8

Additional dependencies are installed through `workflow/envs/`.

## Inputs

The workflow requires assembly, annotation, binning, and viral identification outputs generated from the same sequencing data.

| Input | Required content |
|---|---|
| Assembly FASTA | Assembled contigs |
| Protein FASTA | Predicted proteins |
| GFF | Gene coordinates and matching protein IDs |
| Contig table | Taxonomy, length, bin assignment, per-sample abundance |
| Bin table | Taxonomy, genome size, completeness, contamination |
| Viral FASTA | Viral genome sequences |
| Per-sample assemblies | Assemblies used for viral identification |

Default input paths in `config/config.yaml` correspond to [SqueezeMeta](https://github.com/jtamames/SqueezeMeta) and [MVP](https://gitlab.com/ccoclet/mvp) outputs. Equivalent inputs from other pipelines can be specified in the configuration file.

### Viral sequence IDs

Viral sequence IDs must retain their source contig IDs. Prophage IDs include integration coordinates.

```text
SampleA_k141_820_SampleA                # Whole-contig virus
SampleB_k141_2144_SampleB_7217_40527    # Prophage
```

Steps 05-07 require source contig IDs. Steps 01-04 do not.

## Usage

```bash
git clone https://github.com/whitnersyrena/phage-defense-workflow.git
cd phage-defense-workflow

# Install DefenseFinder models
mamba env create -f workflow/envs/defensefinder.yaml
conda activate defensefinder
defense-finder update --models-dir /somewhere/defensefinder_models
conda deactivate
```

Specify input paths in `config/config.yaml`.

```bash
# Dry run
snakemake -n

# Local execution
snakemake --cores 16 --use-conda

# SLURM execution
snakemake --profile workflow/profiles/slurm
```

For SLURM execution, specify the partition and account in `workflow/profiles/slurm/config.yaml`.

## Workflow

| Step | Description |
|---|---|
| 01a-b | Reformat contig and bin metadata |
| 02 | Identify CRISPR-Cas systems, arrays, and spacers using CRISPRCasTyper |
| 03 | Identify defense and anti-defense systems using DefenseFinder |
| 04 | Summarize defense systems per MAG and genus |
| 05a | Extract prophage flanking sequences |
| 05b | Align flanking sequences to the host assembly and CRISPR spacers to viral genomes |
| 05c | Assign prophages to host MAGs |
| 06 | Filter spacer matches and infer virus–host associations |
| 07 | Compare flank-based and direct viral sequence mapping (optional) |

### 01 Input processing

Generate contig abundance, taxonomy, contig-to-bin, and bin metadata tables. No input records are filtered.

Bin quality tiers:

| Tier | Completeness | Contamination |
|---|---:|---:|
| High | >=90% | <=5% |
| Medium | >=50% | <=10% |
| Low | All remaining bins | |

All bins are retained, regardless of above classification.

### 02 CRISPR-Cas identification

Run CRISPRCasTyper using existing gene predictions. Retain CRISPR arrays, Cas operons, subtypes, and spacer sequences.

### 03 Defense and anti-defense identification

Run DefenseFinder in defense and anti-defense (`-A`) modes. Rename proteins to `<contig>_<number>` and use `--db-type gembase` to restrict system identification to individual contigs.

### 04 Per-MAG defense profiles

Assign systems to MAGs using contig-to-bin mappings. Summarize system counts per MAG and genus. Count CRISPR-Cas systems from CRISPRCasTyper only.

Reported metrics:

- Raw system counts.
- `systems_per_Mbp`: systems per Mbp of recovered sequence.
- `est_systems_per_genome`: completeness-adjusted system counts.
- Correlation between raw system counts and MAG completeness.
- Systems identified on unbinned contigs.

### 05 Prophage-host linking

- Extract host flanking sequences from prophage-containing contigs.
- Align flanking sequences to the host assembly using BLAST+.
- Aggregate alignment support by MAG and assign host confidence tiers.
- Retain unfiltered flank and spacer alignments.

Ambiguous matches are not assigned a host. Flank-based assignments are restricted to integrated prophages.

### 06 CRISPR spacer-virus linking

- Filter spacer-to-virus alignments.
- Assign spacer matches to source MAGs and viral genomes.
- Compare spacer-based and flank-based host assignments.
- Identify candidate defense-anti-defense interactions.

Spacer-based host assignments include free viruses. Retain host confidence tiers and `subtype_provenance` (confident operon, putative operon, or repeat-based classification) when reporting results.

### 07 Direct mapping comparison (optional)

```bash
snakemake compare_direct_mapping
```

Compare host assignments obtained from direct viral genome alignments with flank-based assignments. Evaluate differences by MAG quality tier and compare viral genome lengths with matched contig lengths to identify potential binning artifacts.

## Outputs

```text
results/
├── 01_input/         # Reformatted input tables
├── 02_cctyper/       # CRISPR-Cas systems, arrays, and spacers
├── 03_defensefinder/ # Defense and anti-defense systems
├── 04_perbin/       # Per-MAG and per-genus defense profiles
├── 05_bridge/       # Flank-based host assignments
├── 06_spacers/      # Spacer-based host assignments and interaction candidates
├── 07_merged_check/ # Direct mapping comparison (optional)
└── logs/            # Workflow logs
```

### Primary output files

| File | Content |
|---|---|
| `04_perbin/bin_summary.tsv` | Per-MAG defense system summary |
| `05_bridge/votu_host_map.tsv` | Flank-based host assignments |
| `05_bridge/votu_host_support.tsv` | Flank alignment support |
| `06_spacers/spacer_links.tsv` | CRISPR spacer-virus matches |
| `06_spacers/armsrace_candidates.tsv` | Candidate defense-anti-defense interactions |
| `06_spacers/votu_spacer_hosts.tsv` | Spacer-based host assignments |
| `07_merged_check/comparison.tsv` | Direct versus flank-based mapping comparison |

Steps 04, 05c, 06, and 07 also generate `results.txt` files containing summary statistics and diagnostics.

## Limitations

- System detection depends on MAG completeness and assembly quality. Absence from an incomplete MAG does not establish biological absence.
- Completeness-adjusted counts assume uniform distribution of defense systems across the genome.
- Unbinned systems cannot be assigned to MAGs.
- Flank-based host assignments require host and viral sequences on the same contig.
- Spacer-based host assignments require detectable spacer-virus matches and do not establish current infection.
- Direct viral mapping to binned contigs does not independently establish host identity.
- Between-group comparisons may have limited statistical power when MAG counts are low.

## Software and references

| Tool | Application | Reference |
|---|---|---|
| CRISPRCasTyper | CRISPR-Cas identification | Russel et al. 2020, *CRISPR J* |
| DefenseFinder | Defense and anti-defense identification | Tesson et al. 2022, *Nat Commun* |
| BLAST+ | Sequence alignment | Camacho et al. 2009, *BMC Bioinformatics* |
| Snakemake | Workflow management | Mölder et al. 2021, *F1000Research* |

Report the DefenseFinder model version used.
