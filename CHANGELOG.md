# artic-network/amplicon-nf: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.12.0 - [date]

### `Added`

- Host reads are now removed with [Deacon](https://github.com/bede/deacon) by default, before read QC (`artic guppyplex` for Nanopore, `fastp` for Illumina). The dehosted reads are written to each sample's output directory.
  - The new `--dehosting_index` parameter takes the name of a prebuilt Deacon index (default `panhuman-1`) or a path to a local index file. Prebuilt indexes are downloaded once into `<store_dir>/amplicon-nf/deacon/` and reused by later runs. `panhuman-1` is ~3.3 GB and needs ~5 GB of RAM per sample.
  - Turn off with the new `--skip_dehosting` parameter.
- A Pathoplexus submission folder is now prepared per primer scheme by default (turn off with the new `--skip_pathoplexus_template` parameter).
  - Each folder contains a virus-agnostic metadata template (XLSX and TSV), a FASTA with matching IDs, and the dehosted reads with FASTQ headers stripped to the read ID.
  - Everything that can be derived from the run is filled in automatically, including sequencing date and flow cell type from Nanopore read headers, QC results and dropout amplicons.
  - Not designed for primer panels or multi-pathogen schemes, where the reference contains several sequences that are not segments of one genome (segmented genomes and reference-selecting schemes are supported).
- The pipeline version recorded in the Pathoplexus template includes the exact commit, e.g. `0.12.0-g44f4001`. `-dirty` is appended when tracked files have uncommitted changes, and `-commit-unknown` is used (with a warning) when the commit can't be determined, e.g. for a copy of the pipeline without its `.git` directory.
- The Pathoplexus template `comment` field is filled in with the pipeline parameters that differ from their defaults, e.g. `amplicon-nf non-default parameters: --min_coverage_depth 30`. Only the pipeline settings are listed (no input / output paths, emails or Nextflow options), and absolute paths are reduced to their file name.
- The per-sample QC TSV (`<SAMPLE>_amplicon-nf_qc-report.tsv`) has a new `amplicon_dropouts` column listing the amplicons below `--min_coverage_depth`.

### `Fixed`

- Illumina samples now use their own reference when a primer scheme picks a reference variant per sample (refselect schemes such as `artic-pan-ebola`). Previously the reference, BWA index and FASTA index were deduplicated per scheme, so every Illumina sample of the scheme was aligned, variant called and given a consensus against the first sample's variant. These are now deduplicated per distinct reference.

### `Dependencies`

| Dependency                 | Old version | New version |
| -------------------------- | ----------- | ----------- |
| `deacon`                   |             | 0.20.0      |
| `openpyxl`                 |             | 3.1.5       |
| `python` (`PATHOPLEXUS_*`) |             | 3.12        |

### `Deprecated`
