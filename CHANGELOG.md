# artic-network/amplicon-nf: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.12.0 - 2026-12-01

### `Added`

- Host reads are now removed with [Deacon](https://github.com/bede/deacon) by default, before read QC (`artic guppyplex` for Nanopore, `fastp` for Illumina). The dehosted reads are written to each sample's output directory.
  - The new `--dehosting_index` parameter takes the name of a prebuilt Deacon index (default `panhuman-1`) or a path to a local index file. Prebuilt indexes are downloaded once into `<store_dir>/amplicon-nf/deacon/` and reused by later runs. `panhuman-1` is ~3.3 GB and needs ~5 GB of RAM per sample.
  - Reads are filtered with `deacon filter -r 0.05`: a read is only removed as host when at least 5% of its minimizers match the index (the Deacon default is 1%).
  - Turn off with the new `--skip_dehosting` parameter.
- A Pathoplexus submission folder is now prepared per primer scheme by default (turn off with the new `--skip_pathoplexus_template` parameter).
  - Each folder contains a virus-agnostic metadata template (XLSX and TSV), a FASTA with matching IDs, and the dehosted reads with FASTQ headers stripped to the read ID.
  - Everything that can be derived from the run is filled in automatically, including sequencing date and flow cell type from Nanopore read headers, QC results and dropout amplicons.
  - Not designed for primer panels or multi-pathogen schemes, where the reference contains several sequences that are not segments of one genome (segmented genomes and reference-selecting schemes are supported).
  - Read file names are made Pathoplexus-compatible by replacing characters other than letters, digits, `_`, `.` and `-` with `_`, with a warning in the pipeline log. The sample `id` is left unchanged, as Pathoplexus accepts these characters there.
  - Raw read files that would be larger than Pathoplexus's 2 GiB per-file upload limit are randomly subsampled to fit (Illumina pairs are kept together and reruns give identical files), with a warning in the pipeline log and a note in `rawSequenceDataProcessingMethod`. The consensus, QC and the dehosted reads in each sample's output directory are unaffected. Turn off with the new `--skip_pathoplexus_read_subsampling` parameter.
- The pipeline version recorded in the Pathoplexus template includes the exact commit, e.g. `0.12.0-g44f4001`. `-dirty` is appended when tracked files have uncommitted changes, and `-commit-unknown` is used (with a warning) when the commit can't be determined, e.g. for a copy of the pipeline without its `.git` directory.
- The Pathoplexus template `comment` field is filled in with the pipeline parameters that differ from their defaults, e.g. `amplicon-nf non-default parameters: --min_coverage_depth 30`. Only the pipeline settings are listed (no input / output paths, emails or Nextflow options), and absolute paths are reduced to their file name.
- The per-sample QC TSV (`<SAMPLE>_amplicon-nf_qc-report.tsv`) has a new `amplicon_dropouts` column listing the amplicons below `--min_coverage_depth`.
- `align_trim` QC reports are now published per sample for both Nanopore and Illumina samples: `<SAMPLE>.summary.tsv`, `<SAMPLE>.amplicons.tsv`, `<SAMPLE>.primer_pairs.tsv`, `<SAMPLE>.split_reads.tsv` and `<SAMPLE>.overlaps.tsv`. They show how many reads were kept or removed and why, per-amplicon read fates, the primer pairs observed, split (chimeric) alignments and the concordance between overlapping amplicons.

### `Fixed`

- The run and sample reports now read the `mean_fragment_depth` column written by `align_trim` 2.0, which replaces `mean_depth`. Previously both reports would fail.
- Illumina samples now use their own reference when a primer scheme picks a reference variant per sample (refselect schemes such as `artic-pan-ebola`). Previously the reference, BWA index and FASTA index were deduplicated per scheme, so every Illumina sample of the scheme was aligned, variant called and given a consensus against the first sample's variant. These are now deduplicated per distinct reference.

### `Dependencies`

| Dependency                     | Old version | New version |
| ------------------------------ | ----------- | ----------- |
| `artic`                        | 1.11.2      | 1.12.1      |
| `align_trim`                   | 1.2.0       | 2.0.0       |
| `samtools` (`ARTIC_ALIGNTRIM`) | 1.23.1      | 1.25        |
| `deacon`                       |             | 0.20.0      |
| `openpyxl`                     |             | 3.1.5       |
| `python` (`PATHOPLEXUS_*`)     |             | 3.12        |

### `Deprecated`
