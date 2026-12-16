# GBS-AMR-MGE-Pipeline

**A reproducible Nextflow workflow for identifying antimicrobial resistance-associated mobile genetic elements in *Streptococcus agalactiae*.**

## Overview

GBS-AMR-MGE-Pipeline is a Nextflow DSL2 workflow that identifies antimicrobial resistance (AMR) genes in *Streptococcus agalactiae* genome assemblies and investigates their association with previously described mobile genetic elements (MGEs).

The pipeline combines AMRFinderPlus and BLASTn searches against a curated collection of 22 streptococcal MGE references and a non-redundant collection of sequences from ICEberg 3.0. Reference alignments are evaluated for nucleotide identity, coverage, collinearity and compactness. AMR genes are then associated with MGE-homologous regions based on genomic coordinates.

The workflow supports independent isolate-level screening followed by consolidated subclade-level reporting.

**Important:** MGE assignments indicate sequence homology to published elements, not experimentally confirmed ICE boundaries, structural intactness or transfer capability.

## 1. Repository structure

```text
GBS-AMR-MGE-Pipeline/
├── README.md
├── LICENSE
├── CITATION.cff
├── .gitignore
├── examples/
│   └── samples.example.csv
├── workflows/
│   ├── mge_screening/
│   │   ├── main.nf
│   │   ├── nextflow.config
│   │   ├── bin/
│   │   │   └── summarise.py
│   │   └── input_files/
│   │       ├── samples.csv
│   │       ├── curated_gbs_mges.fna
│   │       ├── iceberg3_unique.fna
│   │       ├── iceberg3_manifest.tsv
│   │       └── fasta/
│   │           ├── SRR6050855_contigs.fa
│   │           └── SRR6050856_contigs.fa
│   └── mge_structure/              # Planned extension
└── tests/
    └── expected_example_summary.json
```

The screening workflow is implemented and has been tested on two PP3-B9 isolates. The separate structural-assessment workflow is under development and is not required to run the screening analysis.

## 2. Software requirements

| Software | Version used |
|---|---|
| Nextflow | 24.10.6 |
| Java | 17 |
| BLASTn / makeblastdb | 2.14.1 |
| AMRFinderPlus | 4.0.23 |
| AMRFinderPlus database | 2025-07-16.1 |
| Python | 3.x |
| LSF | Optional; for cluster execution |

The workflow requires `nextflow`, `blastn`, `makeblastdb`, `amrfinder` and `python3` to be available in the execution environment.

AMRFinderPlus and its database must be installed separately. The database can be specified using `--amrfinder_db`; otherwise, the AMRFinderPlus default database location is used.

## 3. Required input files

The following inputs are expected within `workflows/mge_screening/input_files/`:

```text
input_files/
├── samples.csv
├── curated_gbs_mges.fna
├── iceberg3_unique.fna
├── iceberg3_manifest.tsv
└── fasta/
    ├── SRR6050855_contigs.fa
    └── SRR6050856_contigs.fa
```

**Input descriptions**

| File | Description |
|---|---|
| `samples.csv` | Isolate metadata and assembly FASTA paths |
| `curated_gbs_mges.fna` | 22 curated streptococcal MGE reference sequences |
| `iceberg3_unique.fna` | Non-redundant ICEberg 3.0 MGE reference collection |
| `iceberg3_manifest.tsv` | ICEberg reference names, accessions and metadata |
| `fasta/*.fa` | Assembled bacterial genomes |

### Sample sheet format

```csv
isolate_id,subclade,assembly_path
SRR6050855,PP3-B9,input_files/fasta/SRR6050855_contigs.fa
SRR6050856,PP3-B9,input_files/fasta/SRR6050856_contigs.fa
```

Assembly paths must be accessible from the directory where Nextflow is launched.

### Reference databases

The curated MGE reference collection contains 22 streptococcal sequences, including GBS-associated ICE-like elements. Additional MGE references were obtained from [ICEberg 3.0](https://tool2-mml.sjtu.edu.cn/ICEberg3/Download.html).

For reproducibility, use the same reference FASTA files and manifest across subclades. If these files are not distributed with the repository, obtain the corresponding reference data and provide their paths using `--curated_fasta`, `--iceberg_fasta` and `--iceberg_manifest`.

## 4. Running the pipeline

Clone the repository:

```bash
git clone https://github.com/UzmaBasit/GBS-AMR-MGE-Pipeline.git
cd GBS-AMR-MGE-Pipeline/workflows/mge_screening
```

### Local execution

With all required software installed and available in `PATH`:

```bash
nextflow run main.nf \
  --samplesheet input_files/samples.csv \
  --outdir results/example_run
```

### LSF cluster execution

On a cluster with an LSF scheduler:

```bash
nextflow run main.nf \
  -profile farm \
  --samplesheet input_files/samples.csv \
  --amrfinder_db /path/to/amrfinderplus/data/VERSION \
  --outdir results/example_run \
  -resume
```

The `farm` profile uses the LSF executor with a default allocation of one CPU and 2 GB memory per task. Queue names and resource settings may require modification for other clusters.

The workflow can be resumed using `-resume`, provided the Nextflow cache and work directories are retained.

## 5. Analysis workflow

The pipeline consists of three processes:

1. **PREP_REFS:** Builds nucleotide BLAST databases from the curated and ICEberg reference FASTA files.
2. **SCREEN_ISOLATE:** Identifies AMR genes using AMRFinderPlus and screens each genome assembly against both MGE databases using BLASTn.
3. **REPORT:** Consolidates BLAST alignments, evaluates reference similarity and AMR–MGE coordinate associations, and generates summary tables.

### Alignment and classification criteria

Individual BLASTn alignments are retained using:

- Minimum nucleotide identity: 70%
- Minimum alignment length: 100 bp
- Maximum E-value: 1 × 10⁻⁵

Reference coverage is calculated from the union of aligned reference intervals to avoid double-counting overlapping alignments. Nucleotide identity is calculated as an alignment-length-weighted average.

| Classification | Criteria |
|---|---|
| Strong published MGE-like | ≥95% identity, ≥90% reference coverage, collinear alignment and maximum span ratio of 1.5 |
| Partial/divergent MGE-like | ≥90% identity, ≥20% reference coverage and ≥5,000 aligned bp, without meeting all strong-match criteria |
| No convincing published-MGE association | No qualifying strong or partial association |

AMR genes are associated with strong MGE-like matches when their genomic coordinates are fully contained within homologous alignment blocks. Overlapping alternative reference matches are evaluated to avoid counting homologous assignments as independent MGEs.

These are reference-homology classifications, not evidence of experimentally demonstrated MGE mobility.

## 6. Output files

Final consolidated outputs are generated in:

```text
results/<run_name>/final/
├── 01_isolate_summary.tsv
├── 02_published_mge_matches.tsv
├── 03_amr_mge_coordinates.tsv
├── 04_unresolved_amr.tsv
├── 05_mge_prevalence.tsv
├── 06_reference_match_audit.tsv
├── 07_final_amr_classification.tsv
└── summary.json
```

| Output | Description |
|---|---|
| `01_isolate_summary.tsv` | Per-isolate AMR genes, selected MGE matches and unresolved genes |
| `02_published_mge_matches.tsv` | Selected strong published MGE-like matches, coordinates, coverage and identity |
| `03_amr_mge_coordinates.tsv` | AMR genes located within selected MGE-homologous regions |
| `04_unresolved_amr.tsv` | AMR hits not assigned to strong published MGE-like matches |
| `05_mge_prevalence.tsv` | Number of isolates carrying each selected strong MGE-like reference match |
| `06_reference_match_audit.tsv` | Partial, divergent and alternative reference matches retained for auditing |
| `07_final_amr_classification.tsv` | Final gene-level classification into strong, partial/divergent or no convincing published association |
| `summary.json` | Run statistics, thresholds and classification counts |

Raw per-isolate screening outputs are also available in `results/<run_name>/screening/`.

## 7. Validation

The screening workflow was successfully tested on two PP3-B9 *S. agalactiae* genome assemblies (`SRR6050855` and `SRR6050856`) using Nextflow 24.10.6, AMRFinderPlus 4.0.23 (database version 2025-07-16.1) and BLASTn 2.14.1 on an LSF cluster.

The test completed all four Nextflow tasks and produced:

| Metric | Result |
|---|---:|
| Isolates | 2 |
| AMR hits | 2 |
| Selected strong MGE-like matches | 2 |
| AMR hits associated with strong matches | 2 |
| Unresolved AMR hits | 0 |

These results provide a small operational test; they do not constitute independent biological validation of MGE integrity or mobility.

## 8. Limitations

The pipeline focuses on AMR-associated published MGE-like regions and does not provide a comprehensive inventory of AMR-negative MGEs.

Reference sequence similarity alone cannot establish complete ICE boundaries, intact mobility machinery or conjugative transfer capability. Structural completeness and integration-site validation require additional analysis.

## 9. Citation

If using this pipeline, please cite the associated publication and archived software release when available.

**Repository:** https://github.com/UzmaBasit/GBS-AMR-MGE-Pipeline

**Software DOI:** To be added following an archived release.

## 10. Licence

The software licence will be specified in the repository's `LICENSE` file. Redistribution of third-party reference sequences and example assemblies is subject to their original terms and provenance.

## 11. Citation

If you use GBS-AMR-MGE-Pipeline in your research, please cite the archived software release:

Basit, U. (2026). *GBS-AMR-MGE-Pipeline: Nextflow workflows for antimicrobial resistance-associated mobile genetic element analysis in Streptococcus agalactiae* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25296190

Source code: https://github.com/UzmaBasit/GBS-AMR-MGE-Pipeline
