# Long-read analysis of Gfap target-site outcomes

## Overview

This repository contains an R workflow for classifying long-read sequencing alignments from amplicons generated around the mouse *Gfap* target locus. The analysis uses alignment segments mapped to a mixed mouse genome plus vector reference and identifies putative target-site repair outcomes, including simple cutsite indels, candidate vector-integration events, candidate translocations, and complex events.

The theoretical cutsite is `chr11:102893097`. The workflow analyzes two amplicon orientations: downstream amplicons anchored at `chr11:102893194` and upstream amplicons anchored at `chr11:102892959`. For each orientation, the target interval is defined as the inclusive genomic interval between the cutsite and the corresponding anchor, expanded by 5 bp on both sides. Candidate breakpoint support at the cutsite is also assessed within `chr11:102893097 +/- 5 bp`.

## Repository structure

``` text
repository/
├── README.md
├── data/
│   ├── sequences.tsv.gz
│   └── af.tsv
└── code/
    └── analyze_all_samples_window5_biologically_relevant_indels_github.R
```

Output files are written to:

``` text
results/window5_biologically_relevant_indels/
```

If this output directory already exists, the script creates a new suffixed directory, such as `window5_biologically_relevant_indels_v2`, to avoid overwriting previous results.

## Input files

The workflow requires two tab-delimited files. The alignment table is stored as a gzip-compressed TSV file to keep the repository below common GitHub file-size limits.

`data/sequences.tsv.gz` contains read-alignment segments. Required columns are:

``` text
sample
name
chr
start
end
query_start
query_end
cigar
read_alm_type
```

The script is also compatible with a fuller alignment table containing these optional annotation columns:

``` text
strand
read_len
alm_size
score
integration_locus
vector_junction_locus
```

These optional columns are not used to define target-overlap reads, biologically relevant reads, cutsite indels, candidate vector events, candidate translocations, or read classifications. If they are absent, the script fills them with `NA` in downstream output tables to preserve the output schema.

`data/af.tsv` contains sample metadata. Required columns are:

``` text
sample
sample_name
sample_source
```

The `sample_source` field is used to classify samples as upstream or downstream amplicons. Each metadata row is analyzed independently after filtering the alignment table by `sample`. The script creates a read-level identifier as `sample__name` to avoid collisions between reads with identical names in different samples.

## Analysis workflow

The script reads the alignment and metadata tables, validates required columns, and analyzes each sample separately. Chromosome labels are normalized so that equivalent labels such as `chr11` and `11`, or `chrV` and `V`, are handled consistently.

A read is first considered a target-overlap read if at least one chromosome 11 alignment segment overlaps the orientation-specific target interval. The main biological denominator is not simply all target-overlap reads. Instead, the script defines `n_biologically_relevant_reads` as the set of target-overlap reads that satisfy one of two criteria:

1.  the read is chr11-only; or
2.  the read contains vector evidence and/or another chromosome and has a chr11 alignment endpoint within `CUTSITE +/- 5 bp`.

Reads with vector or other-chromosome segments but no cutsite-proximal chr11 breakpoint are retained as quality-control events and excluded from the main biological denominator.

Cutsite deletions and insertions are identified by parsing CIGAR strings from chr11 alignment segments. CIGAR operations `M`, `=`, `X`, `D`, and `N` consume reference sequence, whereas `I`, `S`, `H`, and `P` do not. Deletions are stored as inclusive reference intervals, and insertions are stored as point events at the current reference position. Deletions or insertions are considered cutsite-associated if they overlap or occur within `chr11:102893097 +/- 5 bp`.

## Key parameters

``` r
TARGET_CHR <- "11"
CUTSITE <- 102893097
AMPLICON_ANCHOR_DOWNSTREAM <- 102893194
AMPLICON_ANCHOR_UPSTREAM <- 102892959
TARGET_WINDOW <- 5
CUTSITE_TOLERANCE <- 5
QUERY_JUNCTION_GAP_TOLERANCE <- 30
VECTOR_LENGTH <- 7551
MIN_VECTOR_FEATURE_OVERLAP_BP <- 20
MIN_VECTOR_FEATURE_OVERLAP_FRACTION_OF_SEGMENT <- 0.05
```

The primary target-interval and cutsite-support analyses use a +/- 5 bp window.

## Read classifications

The script assigns one read-level classification to each target-overlap read:

- `target_interval_chr11_only_no_detected_cutsite_indel`: chr11-only target-overlap read with no detected cutsite deletion or insertion.
- `target_interval_simple_cutsite_deletion`: chr11-only read with a deletion at the cutsite window.
- `target_interval_simple_cutsite_insertion`: chr11-only read with an insertion at the cutsite window.
- `target_interval_simple_cutsite_mixed_indel`: chr11-only read with both deletion and insertion evidence at the cutsite window.
- `target_interval_vector_integration`: read with vector evidence and a supported chr11 breakpoint near the cutsite.
- `target_interval_translocation_other_chr`: read with another chromosome and a supported chr11 breakpoint near the cutsite.
- `target_interval_complex_vector_plus_other_chr`: read containing both vector and other-chromosome segments with cutsite-breakpoint support.
- `target_interval_complex_with_cutsite_indel`: read containing vector and/or other-chromosome segments, cutsite-breakpoint support, and a cutsite indel.
- `target_interval_event_without_cutsite_breakpoint`: target-overlap read with vector and/or other-chromosome segments but no cutsite-proximal chr11 breakpoint. This is a QC category and is not included in the main biologically relevant denominator.

## Vector annotation

Vector-containing biologically relevant reads are annotated against a manual 7,551 bp vector map:

``` text
ITR: 1-130
GFAP: 155-846
saCas9-HA: 865-4209
bGHpA: 4216-4447
U6: 4455-4703
ITR: 4814-4954
Amp: 5871-6728
pUCori: 6879-7546
```

Intervals not covered by these annotations are added automatically as `unannotated_vector_region`. Vector segments are overlapped with the feature map, and a dominant feature is assigned to each vector segment based on the largest overlap. Feature summaries are generated for any overlap and for significant overlaps, defined as at least 20 bp overlap or at least 5% of the vector segment.

## Output

For each sample, the script generates a dedicated output folder containing:

- `summary_counts.tsv`: per-sample metrics and classification counts.
- `read_classification.tsv`: read-level classification and flags.
- `segment_level.tsv`: segment-level table for biologically relevant reads.
- `target_interval_reads.tsv`: biologically relevant target-interval reads.
- `target_interval_reads_raw.tsv`: all target-overlap reads before biological-denominator filtering.
- `target_interval_cutsite_deletion_reads.tsv` and `target_interval_cutsite_insertion_reads.tsv`: reads with cutsite-associated deletions or insertions.
- `target_interval_simple_cutsite_deletion_size_summary.tsv`, `target_interval_simple_cutsite_insertion_size_summary.tsv`, and `target_interval_simple_cutsite_indel_size_summary.tsv`: indel-size summaries.
- `target_interval_vector_reads.tsv`, `target_interval_translocation_reads.tsv`, and `target_interval_complex_reads.tsv`: candidate vector, translocation, and complex events with cutsite-breakpoint support.
- `target_interval_event_reads_without_cutsite_breakpoint.tsv`: QC reads with partner segments but no cutsite-proximal chr11 breakpoint.
- vector-feature overlap, dominant-feature, and vector-QC tables.

The top-level results directory also includes:

- `all_samples_summary_counts.tsv`
- `all_samples_metadata_check.tsv`
- `all_samples_run_manifest.tsv`

## How to run

From the repository root, run:

``` bash
Rscript code/analyze_all_samples_window5_biologically_relevant_indels_github.R
```

The script derives the repository root from its own location in `code/`, then reads:

``` text
data/sequences.tsv.gz
data/af.tsv
```

No manual path editing is required.

## Requirements

The workflow is written in R and requires:

``` r
data.table
```

A recent `data.table` version with `fread()` support for gzip-compressed input is recommended, because the alignment table is stored as `data/sequences.tsv.gz`.

If needed, install the dependency with:

``` r
install.packages("data.table")
```

## Notes and interpretation

The main denominator for biological summaries is `n_biologically_relevant_reads`. This excludes target-overlap reads with vector or other-chromosome segments when they lack a chr11 breakpoint endpoint within the cutsite window. These excluded reads are still reported in QC tables to support inspection of target-overlap-only events.

## Citation / reuse note

If reusing or adapting this workflow, cite the associated study or repository and describe any changes to input processing, alignment parameters, target coordinates, cutsite windows, or read-classification criteria.
