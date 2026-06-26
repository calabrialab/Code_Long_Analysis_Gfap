#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install it with install.packages('data.table').")
  }
  library(data.table)
})

# -----------------------------
# Configurable parameters
# -----------------------------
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

# Explicit choices:
# - Each metadata row is analyzed independently after filtering by sample.
# - read_id = sample__name is the read-level key to avoid cross-sample collisions.
# - Target interval and vector-feature overlaps use inclusive coordinate logic.
# - CIGAR deletions consume reference and are reported with inclusive
#   indel_start/indel_end coordinates. Retrocompatible del_start/del_end/del_size
#   columns are also retained for deletion-only outputs.
# - CIGAR insertions do not consume reference. They are represented at the
#   current parser reference position as ins_ref_pos, with an explicit
#   between-base interval ins_between_ref_left = ins_ref_pos - 1 and
#   ins_between_ref_right = ins_ref_pos.
# - For deletion-size summaries, if a read has multiple candidate cutsite
#   deletions, choose the deletion closest to CUTSITE; ties use larger
#   deletion size, then smaller del_start.
# - Vector/translocation calls require a chr11 alignment endpoint within
#   CUTSITE +/- CUTSITE_TOLERANCE. Reads with partner segments but no such
#   endpoint are retained as target-overlap-only control categories.
# - Query adjacency is added as a supporting flag, not as a hard filter:
#   the required minimum criterion is the chr11 breakpoint endpoint.
# - Existing output folders are not overwritten; a _v2/_v3... suffix is added.

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
source_file_arg <- NULL
for (frame in rev(sys.frames())) {
  if (!is.null(frame$ofile)) {
    source_file_arg <- frame$ofile
    break
  }
}
SCRIPT_DIR <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg), mustWork = FALSE))
} else if (!is.null(source_file_arg)) {
  dirname(normalizePath(source_file_arg, mustWork = FALSE))
} else {
  getwd()
}
REPO_ROOT <- normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = FALSE)

DATA_FILE <- file.path(REPO_ROOT, "data", "sequences.tsv.gz")
METADATA_FILE <- file.path(REPO_ROOT, "data", "af.tsv")
GLOBAL_OUTPUT_BASE <- file.path(REPO_ROOT, "results", "window5_biologically_relevant_indels")

required_data_cols <- c(
  "sample", "name", "chr", "start", "end", "query_start", "query_end",
  "cigar", "read_alm_type"
)
optional_data_cols <- c(
  "strand", "read_len", "alm_size", "score", "integration_locus",
  "vector_junction_locus"
)
output_data_cols <- c(
  "sample", "name", "chr", "start", "end", "strand", "query_start",
  "query_end", "read_len", "alm_size", "cigar", "read_alm_type", "score",
  "integration_locus", "vector_junction_locus"
)
required_metadata_cols <- c("sample", "sample_name", "sample_source")

normalize_chr <- function(x) {
  y <- trimws(as.character(x))
  y <- gsub('^"|"$', "", y)
  y <- sub("^chr", "", y, ignore.case = TRUE)
  toupper(y)
}

sanitize_path_part <- function(x) {
  y <- gsub("[^A-Za-z0-9._-]+", "_", trimws(as.character(x)))
  y <- gsub("_+", "_", y)
  y <- gsub("^_|_$", "", y)
  ifelse(nchar(y) == 0, "unnamed", y)
}

make_unique_dir <- function(base_dir) {
  if (!dir.exists(base_dir)) {
    dir.create(base_dir, recursive = TRUE, showWarnings = FALSE)
    return(base_dir)
  }
  i <- 2L
  repeat {
    candidate <- paste0(base_dir, "_v", i)
    if (!dir.exists(candidate)) {
      dir.create(candidate, recursive = TRUE, showWarnings = FALSE)
      return(candidate)
    }
    i <- i + 1L
  }
}

to_numeric_quiet <- function(x) suppressWarnings(as.numeric(x))

has_vector_token <- function(x) grepl("(^|-)V(-|$)", as.character(x))

overlaps_interval <- function(start, end, qstart, qend) {
  !is.na(start) & !is.na(end) & start <= qend & end >= qstart
}

chr_label <- function(chr_normalized) {
  fifelse(chr_normalized == "V", "V", paste0("chr", chr_normalized))
}

collapse_unique <- function(x) {
  y <- sort(unique(x[!is.na(x) & x != ""]))
  if (!length(y)) return(NA_character_)
  paste(y, collapse = ";")
}

collapse_range_min <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  min(x, na.rm = TRUE)
}

collapse_range_max <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  max(x, na.rm = TRUE)
}

is_cigar_parseable <- function(cigar) {
  if (is.na(cigar) || cigar == "" || cigar == "NA") return(FALSE)
  tokens <- regmatches(cigar, gregexpr("[0-9]+[MIDNSHP=X]", cigar, perl = TRUE))[[1]]
  length(tokens) > 0 && paste0(tokens, collapse = "") == cigar
}

parse_cigar_indels <- function(cigar, ref_start) {
  empty <- data.table(
    indel_type = character(), indel_start = numeric(), indel_end = numeric(),
    indel_size = numeric(), ins_ref_pos = numeric(),
    ins_between_ref_left = numeric(), ins_between_ref_right = numeric(),
    del_start = numeric(), del_end = numeric(), del_size = numeric()
  )
  if (is.na(cigar) || cigar == "" || cigar == "NA" || is.na(ref_start)) return(empty)

  tokens <- regmatches(cigar, gregexpr("[0-9]+[MIDNSHP=X]", cigar, perl = TRUE))[[1]]
  if (!length(tokens) || paste0(tokens, collapse = "") != cigar) return(empty)

  lens <- as.numeric(sub("([0-9]+).*", "\\1", tokens))
  ops <- sub("[0-9]+", "", tokens)
  ref_pos <- as.numeric(ref_start)
  out <- vector("list", length(tokens))
  n_out <- 0L

  for (i in seq_along(tokens)) {
    op <- ops[i]
    len <- lens[i]
    if (op == "D") {
      n_out <- n_out + 1L
      out[[n_out]] <- data.table(
        indel_type = "D",
        indel_start = ref_pos,
        indel_end = ref_pos + len - 1,
        indel_size = len,
        ins_ref_pos = NA_real_,
        ins_between_ref_left = NA_real_,
        ins_between_ref_right = NA_real_,
        del_start = ref_pos,
        del_end = ref_pos + len - 1,
        del_size = len
      )
    } else if (op == "I") {
      n_out <- n_out + 1L
      out[[n_out]] <- data.table(
        indel_type = "I",
        indel_start = ref_pos,
        indel_end = ref_pos,
        indel_size = len,
        ins_ref_pos = ref_pos,
        ins_between_ref_left = ref_pos - 1,
        ins_between_ref_right = ref_pos,
        del_start = NA_real_,
        del_end = NA_real_,
        del_size = NA_real_
      )
    }
    if (op %chin% c("M", "=", "X", "D", "N")) {
      ref_pos <- ref_pos + len
    }
  }

  if (n_out == 0L) return(empty)
  rbindlist(out[seq_len(n_out)])
}

make_segment_summary <- function(chr_normalized, start, end, query_start, query_end) {
  ord <- order(query_start, query_end, na.last = TRUE)
  paste0(
    chr_label(chr_normalized[ord]), ":",
    start[ord], "-", end[ord],
    "(q:", query_start[ord], "-", query_end[ord], ")",
    collapse = "; "
  )
}

make_unannotated_regions <- function(features, vector_length) {
  setorder(features, feature_start, feature_end)
  out <- list()
  cursor <- 1L
  idx <- 0L

  for (i in seq_len(nrow(features))) {
    if (cursor < features$feature_start[i]) {
      idx <- idx + 1L
      out[[idx]] <- data.table(
        feature_id = paste0("unannotated_", idx),
        feature_name = "unannotated_vector_region",
        feature_type = "unannotated",
        feature_start = cursor,
        feature_end = features$feature_start[i] - 1L,
        feature_strand = NA_character_
      )
    }
    cursor <- max(cursor, features$feature_end[i] + 1L)
  }

  if (cursor <= vector_length) {
    idx <- idx + 1L
    out[[idx]] <- data.table(
      feature_id = paste0("unannotated_", idx),
      feature_name = "unannotated_vector_region",
      feature_type = "unannotated",
      feature_start = cursor,
      feature_end = vector_length,
      feature_strand = NA_character_
    )
  }

  if (!length(out)) return(features[0])
  rbindlist(out)
}

manual_vector_features_with_unannotated <- function(vector_length) {
  vector_features <- data.table(
    feature_id = c("ITR_1", "GFAP", "saCas9_HA", "bGHpA", "U6", "ITR_2", "Amp", "pUCori"),
    feature_name = c("ITR", "GFAP", "saCas9-HA", "bGHpA", "U6", "ITR", "Amp", "pUCori"),
    feature_type = c(
      "ITR", "promoter", "coding_sequence", "polyA_signal", "promoter", "ITR",
      "antibiotic_resistance", "origin_of_replication"
    ),
    feature_start = c(1, 155, 865, 4216, 4455, 4814, 5871, 6879),
    feature_end = c(130, 846, 4209, 4447, 4703, 4954, 6728, 7546),
    feature_strand = NA_character_
  )
  out <- rbindlist(
    list(vector_features, make_unannotated_regions(copy(vector_features), vector_length)),
    use.names = TRUE
  )
  setorder(out, feature_start, feature_end)
  out
}

derive_amplicon_direction <- function(sample_source) {
  has_downstream <- grepl("downstream", sample_source, ignore.case = TRUE)
  has_upstream <- grepl("upstream", sample_source, ignore.case = TRUE)
  ifelse(
    has_downstream & !has_upstream, "downstream",
    ifelse(has_upstream & !has_downstream, "upstream", NA_character_)
  )
}

empty_indel_table <- function() {
  data.table(
    row_id = numeric(), read_id = character(), sample = character(),
    sample_name = character(), sample_source = character(), amplicon_direction = character(),
    name = character(), read_len = numeric(), chr = character(), chr_normalized = character(),
    start = numeric(), end = numeric(), strand = character(), score = numeric(),
    query_start = numeric(), query_end = numeric(), alm_size = numeric(),
    cigar = character(), read_alm_type = character(), indel_type = character(),
    indel_start = numeric(), indel_end = numeric(), indel_size = numeric(),
    ins_ref_pos = numeric(), ins_between_ref_left = numeric(),
    ins_between_ref_right = numeric(), del_start = numeric(), del_end = numeric(),
    del_size = numeric()
  )
}

run_one_sample <- function(sample_meta, data_dt, vector_features_all, global_output_root) {
  sample_value <- sample_meta$sample
  sample_name_value <- sample_meta$sample_name
  sample_source_value <- sample_meta$sample_source
  direction <- sample_meta$amplicon_direction

  amplicon_anchor <- if (direction == "downstream") {
    AMPLICON_ANCHOR_DOWNSTREAM
  } else {
    AMPLICON_ANCHOR_UPSTREAM
  }
  target_interval_start <- min(CUTSITE, amplicon_anchor) - TARGET_WINDOW
  target_interval_end <- max(CUTSITE, amplicon_anchor) + TARGET_WINDOW
  cutsite_indel_start <- CUTSITE - CUTSITE_TOLERANCE
  cutsite_indel_end <- CUTSITE + CUTSITE_TOLERANCE
  cutsite_deletion_start <- cutsite_indel_start
  cutsite_deletion_end <- cutsite_indel_end
  target_chr_normalized <- normalize_chr(TARGET_CHR)

  folder_name <- paste(
    sanitize_path_part(sample_name_value),
    sanitize_path_part(direction),
    sep = "_"
  )
  output_dir <- make_unique_dir(file.path(global_output_root, folder_name))

  sample_dt <- copy(data_dt[sample == sample_value])
  if (!nrow(sample_dt)) {
    stop("No data rows found for metadata sample: ", sample_value)
  }

  sample_dt[, `:=`(
    sample_name = sample_name_value,
    sample_source = sample_source_value,
    amplicon_direction = direction,
    read_id = paste(sample, name, sep = "__"),
    row_id = seq_len(.N)
  )]

  sample_dt[, chr_normalized := normalize_chr(chr)]
  sample_dt[, `:=`(
    is_target_chr_segment = chr_normalized == target_chr_normalized,
    is_vector_chr_segment = chr_normalized == "V",
    is_vector_evidence_segment = chr_normalized == "V" | has_vector_token(read_alm_type),
    cigar_parseable = vapply(cigar, is_cigar_parseable, logical(1))
  )]
  sample_dt[, is_other_chr_segment := !(chr_normalized %chin% c(target_chr_normalized, "V", "", "NA")) &
              !is.na(chr_normalized)]
  sample_dt[, is_target_interval_segment := is_target_chr_segment &
              overlaps_interval(start, end, target_interval_start, target_interval_end)]
  sample_dt[, `:=`(
    segment_start_distance_to_cutsite = fifelse(is_target_chr_segment, abs(start - CUTSITE), NA_real_),
    segment_end_distance_to_cutsite = fifelse(is_target_chr_segment, abs(end - CUTSITE), NA_real_)
  )]
  sample_dt[, is_chr11_breakpoint_candidate := is_target_chr_segment &
              (segment_start_distance_to_cutsite <= CUTSITE_TOLERANCE |
                 segment_end_distance_to_cutsite <= CUTSITE_TOLERANCE)]
  sample_dt[, chr11_segment_spans_cutsite_without_break := is_target_chr_segment &
              start < (CUTSITE - CUTSITE_TOLERANCE) &
              end > (CUTSITE + CUTSITE_TOLERANCE) &
              segment_start_distance_to_cutsite > CUTSITE_TOLERANCE &
              segment_end_distance_to_cutsite > CUTSITE_TOLERANCE]

  read_target_flag <- sample_dt[, .(
    is_target_interval_read = any(is_target_interval_segment, na.rm = TRUE)
  ), by = read_id]
  target_read_ids <- read_target_flag[is_target_interval_read == TRUE, read_id]
  target_dt <- copy(sample_dt[read_id %chin% target_read_ids])
  target_dt[, is_target_interval_read := TRUE]
  setorder(target_dt, read_id, query_start, query_end, chr_normalized, start)
  target_dt[, segment_order := seq_len(.N), by = read_id]
  target_dt[, `:=`(
    next_query_start = shift(query_start, type = "lead"),
    next_chr_normalized = shift(chr_normalized, type = "lead"),
    next_is_chr11_breakpoint_candidate = shift(is_chr11_breakpoint_candidate, type = "lead"),
    next_is_partner_segment = shift(is_vector_evidence_segment | is_other_chr_segment, type = "lead")
  ), by = read_id]
  target_dt[, is_partner_segment := is_vector_evidence_segment | is_other_chr_segment]
  target_dt[, adjacent_cutsite_partner_pair := !is.na(next_query_start) &
              abs(next_query_start - query_end) <= QUERY_JUNCTION_GAP_TOLERANCE &
              ((is_chr11_breakpoint_candidate & next_is_partner_segment) |
                 (is_partner_segment & next_is_chr11_breakpoint_candidate))]

  target_chr11_segments <- target_dt[is_target_chr_segment == TRUE & cigar_parseable == TRUE]
  indel_events <- rbindlist(lapply(seq_len(nrow(target_chr11_segments)), function(i) {
    parsed <- parse_cigar_indels(target_chr11_segments$cigar[i], target_chr11_segments$start[i])
    if (!nrow(parsed)) return(NULL)
    cbind(
      target_chr11_segments[i, .(
        row_id, read_id, sample, sample_name, sample_source, amplicon_direction,
        name, read_len, chr, chr_normalized, start, end, strand, score,
        query_start, query_end, alm_size, cigar, read_alm_type
      )],
      parsed
    )
  }), fill = TRUE)
  if (is.null(indel_events) || !nrow(indel_events)) {
    indel_events <- empty_indel_table()
  }

  indel_events[, is_cutsite_indel := fcase(
    indel_type == "D",
    overlaps_interval(indel_start, indel_end, cutsite_indel_start, cutsite_indel_end),
    indel_type == "I",
    !is.na(ins_ref_pos) & ins_ref_pos >= cutsite_indel_start & ins_ref_pos <= cutsite_indel_end,
    default = FALSE
  )]
  indel_events[, distance_to_cutsite := fifelse(
    indel_type == "D",
    fifelse(CUTSITE < indel_start, indel_start - CUTSITE,
            fifelse(CUTSITE > indel_end, CUTSITE - indel_end, 0)),
    fifelse(indel_type == "I", abs(ins_ref_pos - CUTSITE), NA_real_)
  )]
  cutsite_indels <- indel_events[is_cutsite_indel == TRUE]
  cutsite_deletions <- cutsite_indels[indel_type == "D"]
  cutsite_insertions <- cutsite_indels[indel_type == "I"]
  cutsite_deletions[, deletion_overlaps_cutsite_10bp := TRUE]
  cutsite_insertions[, insertion_at_cutsite_10bp := TRUE]
  cutsite_deletion_read_ids <- unique(cutsite_deletions$read_id)
  cutsite_insertion_read_ids <- unique(cutsite_insertions$read_id)
  cutsite_indel_read_ids <- unique(cutsite_indels$read_id)

  # Keep the old deletion-overlap name for compatibility with downstream files.
  indel_events[, deletion_overlaps_cutsite_10bp := indel_type == "D" & overlaps_interval(
    indel_start, indel_end, cutsite_deletion_start, cutsite_deletion_end
  )]

  read_flags <- target_dt[, .(
    sample = first(sample),
    sample_name = first(sample_name),
    sample_source = first(sample_source),
    amplicon_direction = first(amplicon_direction),
    name = first(name),
    read_len = suppressWarnings(first(na.omit(read_len))),
    chromosomes_involved = collapse_unique(chr_normalized),
    n_segments = .N,
    target_chr11_segments = sum(is_target_interval_segment, na.rm = TRUE),
    target_chr11_min_start = collapse_range_min(start[is_target_interval_segment == TRUE]),
    target_chr11_max_end = collapse_range_max(end[is_target_interval_segment == TRUE]),
    vector_segments = sum(is_vector_chr_segment, na.rm = TRUE),
    vector_min_start = collapse_range_min(start[is_vector_chr_segment == TRUE]),
    vector_max_end = collapse_range_max(end[is_vector_chr_segment == TRUE]),
    other_chr_segments = sum(is_other_chr_segment, na.rm = TRUE),
    other_chr_list = collapse_unique(chr_normalized[is_other_chr_segment == TRUE]),
    other_chr_min_start = collapse_range_min(start[is_other_chr_segment == TRUE]),
    other_chr_max_end = collapse_range_max(end[is_other_chr_segment == TRUE]),
    has_vector_segment = any(is_vector_evidence_segment, na.rm = TRUE),
    has_other_chr_segment = any(is_other_chr_segment, na.rm = TRUE),
    has_chr11_breakpoint_near_cutsite = any(is_chr11_breakpoint_candidate, na.rm = TRUE),
    chr11_breakpoint_coordinates = {
      coords <- c(
        paste0("start:", start[is_chr11_breakpoint_candidate == TRUE &
                                segment_start_distance_to_cutsite <= CUTSITE_TOLERANCE]),
        paste0("end:", end[is_chr11_breakpoint_candidate == TRUE &
                              segment_end_distance_to_cutsite <= CUTSITE_TOLERANCE])
      )
      coords <- unique(coords[!is.na(coords)])
      if (length(coords)) paste(coords, collapse = ";") else NA_character_
    },
    min_distance_chr11_breakpoint_to_cutsite = {
      distances <- c(
        segment_start_distance_to_cutsite[is_target_chr_segment == TRUE],
        segment_end_distance_to_cutsite[is_target_chr_segment == TRUE]
      )
      distances <- distances[!is.na(distances)]
      if (length(distances)) min(distances) else NA_real_
    },
    has_query_adjacent_partner_segment = any(adjacent_cutsite_partner_pair, na.rm = TRUE),
    segment_summary = make_segment_summary(chr_normalized, start, end, query_start, query_end)
  ), by = read_id]

  read_flags[, `:=`(
    is_target_interval_read = TRUE,
    has_cutsite_deletion = read_id %chin% cutsite_deletion_read_ids,
    has_cutsite_insertion = read_id %chin% cutsite_insertion_read_ids,
    has_cutsite_indel = read_id %chin% cutsite_indel_read_ids
  )]
  indel_read_counts <- cutsite_indels[
    ,
    .(
      n_cutsite_deletions_in_read = sum(indel_type == "D"),
      n_cutsite_insertions_in_read = sum(indel_type == "I"),
      n_cutsite_indels_in_read = .N
    ),
    by = read_id
  ]
  read_flags <- merge(read_flags, indel_read_counts, by = "read_id", all.x = TRUE, sort = FALSE)
  for (col in c("n_cutsite_deletions_in_read", "n_cutsite_insertions_in_read", "n_cutsite_indels_in_read")) {
    set(read_flags, which(is.na(read_flags[[col]])), col, 0L)
  }
  read_flags[, has_cutsite_supported_chimeric_junction :=
               has_chr11_breakpoint_near_cutsite & has_query_adjacent_partner_segment]
  read_flags[, event_breakpoint_status := fcase(
    (has_vector_segment | has_other_chr_segment) & has_chr11_breakpoint_near_cutsite,
    "cutsite_breakpoint_supported",
    (has_vector_segment | has_other_chr_segment) & !has_chr11_breakpoint_near_cutsite,
    "target_overlap_only_no_cutsite_breakpoint",
    default = "no_partner_event"
  )]

  read_flags[, classification := fcase(
    (has_vector_segment | has_other_chr_segment) & !has_chr11_breakpoint_near_cutsite,
    "target_interval_event_without_cutsite_breakpoint",
    has_cutsite_indel & (has_vector_segment | has_other_chr_segment) &
      has_chr11_breakpoint_near_cutsite,
    "target_interval_complex_with_cutsite_indel",
    has_vector_segment & has_other_chr_segment & has_chr11_breakpoint_near_cutsite,
    "target_interval_complex_vector_plus_other_chr",
    has_vector_segment & has_chr11_breakpoint_near_cutsite,
    "target_interval_vector_integration",
    has_other_chr_segment & has_chr11_breakpoint_near_cutsite,
    "target_interval_translocation_other_chr",
    !has_vector_segment & !has_other_chr_segment & has_cutsite_deletion & !has_cutsite_insertion,
    "target_interval_simple_cutsite_deletion",
    !has_vector_segment & !has_other_chr_segment & !has_cutsite_deletion & has_cutsite_insertion,
    "target_interval_simple_cutsite_insertion",
    !has_vector_segment & !has_other_chr_segment & has_cutsite_deletion & has_cutsite_insertion,
    "target_interval_simple_cutsite_mixed_indel",
    default = "target_interval_chr11_only_no_detected_cutsite_indel"
  )]
  read_flags[, is_biologically_relevant_read := is_target_interval_read &
               ((!has_vector_segment & !has_other_chr_segment) |
                  ((has_vector_segment | has_other_chr_segment) &
                     has_chr11_breakpoint_near_cutsite))]

  if (nrow(target_dt)) {
    target_dt[read_flags, on = "read_id", `:=`(
      classification = i.classification,
      is_biologically_relevant_read = i.is_biologically_relevant_read,
      has_vector_segment = i.has_vector_segment,
      has_other_chr_segment = i.has_other_chr_segment,
      has_cutsite_deletion = i.has_cutsite_deletion,
      has_cutsite_insertion = i.has_cutsite_insertion,
      has_cutsite_indel = i.has_cutsite_indel,
      has_chr11_breakpoint_near_cutsite = i.has_chr11_breakpoint_near_cutsite,
      chr11_breakpoint_coordinates = i.chr11_breakpoint_coordinates,
      min_distance_chr11_breakpoint_to_cutsite = i.min_distance_chr11_breakpoint_to_cutsite,
      has_query_adjacent_partner_segment = i.has_query_adjacent_partner_segment,
      has_cutsite_supported_chimeric_junction = i.has_cutsite_supported_chimeric_junction,
      event_breakpoint_status = i.event_breakpoint_status
    )]
  } else {
    target_dt[, `:=`(
      classification = character(),
      is_biologically_relevant_read = logical(),
      has_vector_segment = logical(),
      has_other_chr_segment = logical(),
      has_cutsite_deletion = logical(),
      has_cutsite_insertion = logical(),
      has_cutsite_indel = logical(),
      has_chr11_breakpoint_near_cutsite = logical(),
      chr11_breakpoint_coordinates = character(),
      min_distance_chr11_breakpoint_to_cutsite = numeric(),
      has_query_adjacent_partner_segment = logical(),
      has_cutsite_supported_chimeric_junction = logical(),
      event_breakpoint_status = character()
    )]
  }

  setorder(target_dt, read_id, query_start, query_end, chr_normalized, start)
  target_dt[, segment_order := seq_len(.N), by = read_id]

  segment_level_cols <- c(
    "read_id", "sample", "sample_name", "sample_source", "amplicon_direction",
    "name", "chr", "chr_normalized", "start", "end", "strand", "query_start",
    "query_end", "alm_size", "cigar", "read_len", "score", "integration_locus",
    "vector_junction_locus", "classification", "is_target_interval_read",
    "is_biologically_relevant_read",
    "has_vector_segment", "has_other_chr_segment", "has_cutsite_deletion",
    "has_cutsite_insertion", "has_cutsite_indel",
    "chr11_segment_spans_cutsite_without_break", "segment_start_distance_to_cutsite",
    "segment_end_distance_to_cutsite", "is_chr11_breakpoint_candidate",
    "has_chr11_breakpoint_near_cutsite", "has_query_adjacent_partner_segment",
    "has_cutsite_supported_chimeric_junction", "event_breakpoint_status",
    "segment_order", "read_alm_type"
  )
  read_level_cols <- c(
    "read_id", "sample", "sample_name", "sample_source", "amplicon_direction",
    "name", "read_len", "classification", "is_biologically_relevant_read",
    "chromosomes_involved", "n_segments",
    "target_chr11_segments", "target_chr11_min_start", "target_chr11_max_end",
    "vector_segments", "vector_min_start", "vector_max_end", "other_chr_segments",
    "other_chr_list", "other_chr_min_start", "other_chr_max_end",
    "has_vector_segment", "has_other_chr_segment", "has_cutsite_deletion",
    "has_cutsite_insertion", "has_cutsite_indel",
    "n_cutsite_deletions_in_read", "n_cutsite_insertions_in_read",
    "n_cutsite_indels_in_read",
    "has_chr11_breakpoint_near_cutsite", "chr11_breakpoint_coordinates",
    "min_distance_chr11_breakpoint_to_cutsite", "has_query_adjacent_partner_segment",
    "has_cutsite_supported_chimeric_junction", "event_breakpoint_status",
    "segment_summary"
  )

  read_classification <- read_flags[order(classification, read_id), ..read_level_cols]
  biologically_relevant_read_ids <- read_flags[is_biologically_relevant_read == TRUE, read_id]
  biologically_relevant_dt <- target_dt[read_id %chin% biologically_relevant_read_ids]
  segment_level <- biologically_relevant_dt[, ..segment_level_cols]
  target_interval_reads_raw <- read_classification
  target_interval_reads <- read_classification[is_biologically_relevant_read == TRUE]
  target_interval_chr11_only_reads <- target_dt[
    is_biologically_relevant_read == TRUE &
      classification %chin% c(
      "target_interval_chr11_only_no_detected_cutsite_indel",
      "target_interval_simple_cutsite_deletion",
      "target_interval_simple_cutsite_insertion",
      "target_interval_simple_cutsite_mixed_indel"
    ),
    ..segment_level_cols
  ]
  target_interval_vector_reads <- target_dt[
    is_biologically_relevant_read == TRUE &
      has_vector_segment == TRUE & has_chr11_breakpoint_near_cutsite == TRUE,
    ..segment_level_cols
  ]
  target_interval_translocation_reads <- target_dt[
    is_biologically_relevant_read == TRUE &
      has_other_chr_segment == TRUE & has_chr11_breakpoint_near_cutsite == TRUE,
    ..segment_level_cols
  ]
  target_interval_complex_reads <- target_dt[
    is_biologically_relevant_read == TRUE &
      classification %chin% c(
      "target_interval_complex_vector_plus_other_chr",
      "target_interval_complex_with_cutsite_indel"
    ),
    ..segment_level_cols
  ]
  event_without_cutsite_breakpoint_read_ids <- read_flags[
    (has_vector_segment | has_other_chr_segment) &
      !has_chr11_breakpoint_near_cutsite,
    read_id
  ]
  vector_without_cutsite_breakpoint_read_ids <- read_flags[
    has_vector_segment & !has_other_chr_segment &
      !has_chr11_breakpoint_near_cutsite,
    read_id
  ]
  translocation_without_cutsite_breakpoint_read_ids <- read_flags[
    !has_vector_segment & has_other_chr_segment &
      !has_chr11_breakpoint_near_cutsite,
    read_id
  ]
  complex_without_cutsite_breakpoint_read_ids <- read_flags[
    has_vector_segment & has_other_chr_segment &
      !has_chr11_breakpoint_near_cutsite,
    read_id
  ]
  cutsite_supported_event_read_ids <- read_flags[
    (has_vector_segment | has_other_chr_segment) &
      has_chr11_breakpoint_near_cutsite,
    read_id
  ]
  target_interval_event_reads_without_cutsite_breakpoint <- target_dt[
    read_id %chin% event_without_cutsite_breakpoint_read_ids,
    ..segment_level_cols
  ]
  target_interval_vector_reads_without_cutsite_breakpoint <- target_dt[
    read_id %chin% vector_without_cutsite_breakpoint_read_ids,
    ..segment_level_cols
  ]
  target_interval_translocation_reads_without_cutsite_breakpoint <- target_dt[
    read_id %chin% translocation_without_cutsite_breakpoint_read_ids,
    ..segment_level_cols
  ]
  target_interval_complex_reads_without_cutsite_breakpoint <- target_dt[
    read_id %chin% complex_without_cutsite_breakpoint_read_ids,
    ..segment_level_cols
  ]
  target_interval_cutsite_supported_event_reads <- target_dt[
    read_id %chin% cutsite_supported_event_read_ids,
    ..segment_level_cols
  ]

  selected_indels <- copy(cutsite_indels)
  if (nrow(selected_indels)) {
    setorder(selected_indels, read_id, distance_to_cutsite, -indel_size, indel_start)
    selected_indels[, selected_rank := seq_len(.N), by = read_id]
    selected_indels[, selected_for_indel_size_summary := selected_rank == 1L]
  } else {
    selected_indels[, `:=`(
      selected_rank = integer(),
      selected_for_indel_size_summary = logical()
    )]
  }

  selected_deletions <- copy(cutsite_deletions)
  if (nrow(selected_deletions)) {
    setorder(selected_deletions, read_id, distance_to_cutsite, -indel_size, indel_start)
    selected_deletions[, selected_rank := seq_len(.N), by = read_id]
    selected_deletions[, selected_for_deletion_size_summary := selected_rank == 1L]
  } else {
    selected_deletions[, `:=`(
      selected_rank = integer(),
      selected_for_deletion_size_summary = logical()
    )]
  }

  selected_insertions <- copy(cutsite_insertions)
  if (nrow(selected_insertions)) {
    setorder(selected_insertions, read_id, distance_to_cutsite, -indel_size, indel_start)
    selected_insertions[, selected_rank := seq_len(.N), by = read_id]
    selected_insertions[, selected_for_insertion_size_summary := selected_rank == 1L]
  } else {
    selected_insertions[, `:=`(
      selected_rank = integer(),
      selected_for_insertion_size_summary = logical()
    )]
  }

  attach_read_indel_flags <- function(x) {
    out <- merge(
      x,
      read_flags[, .(
        read_id, classification, is_biologically_relevant_read,
        has_vector_segment, has_other_chr_segment, has_cutsite_deletion,
        has_cutsite_insertion, has_cutsite_indel,
        n_cutsite_deletions_in_read, n_cutsite_insertions_in_read,
        n_cutsite_indels_in_read
      )],
      by = "read_id",
      all.x = TRUE,
      sort = FALSE
    )
    out[is_biologically_relevant_read == TRUE]
  }

  target_interval_cutsite_indel_reads <- attach_read_indel_flags(selected_indels)
  if (!"selected_for_indel_size_summary" %in% names(target_interval_cutsite_indel_reads)) {
    target_interval_cutsite_indel_reads[, selected_for_indel_size_summary := logical()]
  }
  target_interval_cutsite_indel_reads <- target_interval_cutsite_indel_reads[
    ,
    .(
      read_id, sample, sample_name, sample_source, amplicon_direction, name,
      chr, start, end, strand, query_start, query_end, alm_size, read_len,
      cigar, classification, indel_type, indel_start, indel_end, indel_size,
      ins_ref_pos, ins_between_ref_left, ins_between_ref_right, distance_to_cutsite,
      has_cutsite_deletion, has_cutsite_insertion, has_cutsite_indel,
      n_cutsite_deletions_in_read, n_cutsite_insertions_in_read,
      n_cutsite_indels_in_read, selected_for_indel_size_summary
    )
  ]
  setorder(target_interval_cutsite_indel_reads, classification, read_id, query_start, indel_type, indel_start)

  target_interval_cutsite_deletion_reads <- attach_read_indel_flags(selected_deletions)
  if (!"selected_for_deletion_size_summary" %in% names(target_interval_cutsite_deletion_reads)) {
    target_interval_cutsite_deletion_reads[, selected_for_deletion_size_summary := logical()]
  }
  target_interval_cutsite_deletion_reads <- target_interval_cutsite_deletion_reads[
    ,
    .(
      read_id, sample, sample_name, sample_source, amplicon_direction, name,
      chr, start, end, cigar, del_start, del_end, del_size, distance_to_cutsite,
      classification, is_biologically_relevant_read,
      n_cutsite_deletions_in_read, selected_for_deletion_size_summary,
      strand, query_start, query_end, alm_size, read_len, has_vector_segment,
      has_other_chr_segment, has_cutsite_insertion, has_cutsite_indel
    )
  ]
  setorder(target_interval_cutsite_deletion_reads, classification, read_id, query_start, del_start)

  target_interval_cutsite_insertion_reads <- attach_read_indel_flags(selected_insertions)
  if (!"selected_for_insertion_size_summary" %in% names(target_interval_cutsite_insertion_reads)) {
    target_interval_cutsite_insertion_reads[, selected_for_insertion_size_summary := logical()]
  }
  target_interval_cutsite_insertion_reads <- target_interval_cutsite_insertion_reads[
    ,
    .(
      read_id, sample, sample_name, sample_source, amplicon_direction, name,
      chr, start, end, strand, query_start, query_end, alm_size, read_len,
      cigar, classification, indel_type, indel_start, indel_end, indel_size,
      ins_ref_pos, ins_between_ref_left, ins_between_ref_right, distance_to_cutsite,
      has_cutsite_deletion, has_cutsite_insertion, has_cutsite_indel,
      n_cutsite_deletions_in_read, n_cutsite_insertions_in_read,
      n_cutsite_indels_in_read, selected_for_insertion_size_summary
    )
  ]
  setorder(target_interval_cutsite_insertion_reads, classification, read_id, query_start, ins_ref_pos)

  target_interval_reads_with_multiple_cutsite_deletions <- target_interval_cutsite_deletion_reads[
    n_cutsite_deletions_in_read > 1
  ]
  if (nrow(target_interval_reads_with_multiple_cutsite_deletions)) {
    target_interval_reads_with_multiple_cutsite_deletions[
      ,
      has_multiple_deletion_sizes := uniqueN(del_size) > 1,
      by = read_id
    ]
  }
  target_interval_reads_with_multiple_cutsite_insertions <- target_interval_cutsite_insertion_reads[
    n_cutsite_insertions_in_read > 1
  ]
  if (nrow(target_interval_reads_with_multiple_cutsite_insertions)) {
    target_interval_reads_with_multiple_cutsite_insertions[
      ,
      has_multiple_insertion_sizes := uniqueN(indel_size) > 1,
      by = read_id
    ]
  }
  target_interval_reads_with_multiple_cutsite_indels <- target_interval_cutsite_indel_reads[
    n_cutsite_indels_in_read > 1
  ]

  n_simple_cutsite_deletion_reads <- read_flags[
    classification == "target_interval_simple_cutsite_deletion",
    .N
  ]
  simple_selected_deletions <- target_interval_cutsite_deletion_reads[
    classification == "target_interval_simple_cutsite_deletion" &
      selected_for_deletion_size_summary == TRUE
  ]
  simple_deletion_size_summary <- simple_selected_deletions[
    ,
    .(
      n_reads = uniqueN(read_id),
      example_read_names = paste(head(unique(name), 5), collapse = ";")
    ),
    by = del_size
  ][order(del_size)]
  if (!nrow(simple_deletion_size_summary)) {
    simple_deletion_size_summary <- data.table(
      del_size = numeric(), n_reads = integer(),
      percentage_of_simple_cutsite_deletion_reads = numeric(),
      example_read_names = character()
    )
  } else {
    simple_deletion_size_summary[
      ,
      percentage_of_simple_cutsite_deletion_reads := 100 * n_reads / max(1, n_simple_cutsite_deletion_reads)
    ]
    setcolorder(
      simple_deletion_size_summary,
      c("del_size", "n_reads", "percentage_of_simple_cutsite_deletion_reads", "example_read_names")
    )
  }

  n_simple_cutsite_insertion_reads <- read_flags[
    classification == "target_interval_simple_cutsite_insertion",
    .N
  ]
  simple_selected_insertions <- target_interval_cutsite_insertion_reads[
    classification == "target_interval_simple_cutsite_insertion" &
      selected_for_insertion_size_summary == TRUE
  ]
  simple_insertion_size_summary <- simple_selected_insertions[
    ,
    .(
      n_reads = uniqueN(read_id),
      example_read_names = paste(head(unique(name), 5), collapse = ";")
    ),
    by = .(insertion_size = indel_size)
  ][order(insertion_size)]
  if (!nrow(simple_insertion_size_summary)) {
    simple_insertion_size_summary <- data.table(
      insertion_size = numeric(), n_reads = integer(),
      percentage_of_simple_cutsite_insertion_reads = numeric(),
      example_read_names = character()
    )
  } else {
    simple_insertion_size_summary[
      ,
      percentage_of_simple_cutsite_insertion_reads := 100 * n_reads / max(1, n_simple_cutsite_insertion_reads)
    ]
    setcolorder(
      simple_insertion_size_summary,
      c("insertion_size", "n_reads", "percentage_of_simple_cutsite_insertion_reads", "example_read_names")
    )
  }

  simple_indel_reads <- read_flags[
    classification %chin% c(
      "target_interval_simple_cutsite_deletion",
      "target_interval_simple_cutsite_insertion",
      "target_interval_simple_cutsite_mixed_indel"
    ),
    read_id
  ]
  n_simple_cutsite_indel_reads <- length(simple_indel_reads)
  selected_simple_indels <- target_interval_cutsite_indel_reads[
    read_id %chin% simple_indel_reads & selected_for_indel_size_summary == TRUE
  ]
  selected_simple_indels[
    ,
    `:=`(
      summary_indel_type = fifelse(
        classification == "target_interval_simple_cutsite_mixed_indel",
        "mixed",
        indel_type
      ),
      indel_size_pattern = {
        paste0(indel_type, ":", indel_size)
      }
    )
  ]
  if (nrow(selected_simple_indels)) {
    mixed_patterns <- target_interval_cutsite_indel_reads[
      classification == "target_interval_simple_cutsite_mixed_indel",
      .(
        indel_size_pattern = paste(
          paste0(indel_type, ":", indel_size),
          collapse = ";"
        )
      ),
      by = read_id
    ]
    selected_simple_indels[mixed_patterns, on = "read_id", indel_size_pattern := i.indel_size_pattern]
  }
  simple_indel_size_summary <- selected_simple_indels[
    ,
    .(
      n_reads = uniqueN(read_id),
      example_read_names = paste(head(unique(name), 5), collapse = ";")
    ),
    by = .(indel_type = summary_indel_type, indel_size, indel_size_pattern)
  ][order(indel_type, indel_size, indel_size_pattern)]
  if (!nrow(simple_indel_size_summary)) {
    simple_indel_size_summary <- data.table(
      indel_type = character(), indel_size = numeric(), indel_size_pattern = character(),
      n_reads = integer(), percentage_of_simple_cutsite_indel_reads = numeric(),
      example_read_names = character()
    )
  } else {
    simple_indel_size_summary[
      ,
      percentage_of_simple_cutsite_indel_reads := 100 * n_reads / max(1, n_simple_cutsite_indel_reads)
    ]
    setcolorder(
      simple_indel_size_summary,
      c("indel_type", "indel_size", "indel_size_pattern", "n_reads",
        "percentage_of_simple_cutsite_indel_reads", "example_read_names")
    )
  }

  target_vector_segments <- copy(target_dt[
    chr_normalized == "V" & is_biologically_relevant_read == TRUE
  ])
  vector_segments_out_of_range <- target_vector_segments[
    start < 1 | end > VECTOR_LENGTH | is.na(start) | is.na(end)
  ]

  make_vector_feature_summary <- function(overlap_dt, features_dt, significant_only = FALSE) {
    dt <- if (significant_only) {
      overlap_dt[is_significant_vector_feature_overlap == TRUE]
    } else {
      overlap_dt
    }
    if (!nrow(dt)) {
      out <- features_dt[
        ,
        .(
          feature_id, feature_name, feature_type, feature_start, feature_end,
          feature_length = feature_end - feature_start + 1L
        )
      ]
      out[, `:=`(
        n_vector_segments_overlapping = 0L,
        n_unique_target_interval_reads_overlapping = 0L,
        total_overlap_bp = 0,
        median_overlap_bp = NA_real_,
        mean_overlap_bp = NA_real_,
        min_overlap_bp = NA_real_,
        max_overlap_bp = NA_real_,
        median_fraction_of_segment_overlapping_feature = NA_real_,
        mean_fraction_of_segment_overlapping_feature = NA_real_,
        median_fraction_of_feature_covered = NA_real_,
        mean_fraction_of_feature_covered = NA_real_
      )]
      if (significant_only) {
        out[, `:=`(
          min_vector_feature_overlap_bp = MIN_VECTOR_FEATURE_OVERLAP_BP,
          min_vector_feature_overlap_fraction_of_segment = MIN_VECTOR_FEATURE_OVERLAP_FRACTION_OF_SEGMENT
        )]
      }
      setorder(out, -n_unique_target_interval_reads_overlapping, feature_start)
      return(out)
    }
    summary <- dt[
      ,
      .(
        n_vector_segments_overlapping = uniqueN(row_id),
        n_unique_target_interval_reads_overlapping = uniqueN(read_id),
        total_overlap_bp = sum(overlap_bp, na.rm = TRUE),
        median_overlap_bp = median(overlap_bp, na.rm = TRUE),
        mean_overlap_bp = mean(overlap_bp, na.rm = TRUE),
        min_overlap_bp = min(overlap_bp, na.rm = TRUE),
        max_overlap_bp = max(overlap_bp, na.rm = TRUE),
        median_fraction_of_segment_overlapping_feature = median(
          fraction_of_segment_overlapping_feature,
          na.rm = TRUE
        ),
        mean_fraction_of_segment_overlapping_feature = mean(
          fraction_of_segment_overlapping_feature,
          na.rm = TRUE
        ),
        median_fraction_of_feature_covered = median(fraction_of_feature_covered, na.rm = TRUE),
        mean_fraction_of_feature_covered = mean(fraction_of_feature_covered, na.rm = TRUE)
      ),
      by = .(feature_id, feature_name, feature_type, feature_start, feature_end, feature_length)
    ]
    out <- merge(
      features_dt[
        ,
        .(
          feature_id, feature_name, feature_type, feature_start, feature_end,
          feature_length = feature_end - feature_start + 1L
        )
      ],
      summary,
      by = c("feature_id", "feature_name", "feature_type", "feature_start", "feature_end", "feature_length"),
      all.x = TRUE,
      sort = FALSE
    )
    count_cols <- c("n_vector_segments_overlapping", "n_unique_target_interval_reads_overlapping", "total_overlap_bp")
    for (col in count_cols) {
      set(out, which(is.na(out[[col]])), col, 0)
    }
    if (significant_only) {
      out[, `:=`(
        min_vector_feature_overlap_bp = MIN_VECTOR_FEATURE_OVERLAP_BP,
        min_vector_feature_overlap_fraction_of_segment = MIN_VECTOR_FEATURE_OVERLAP_FRACTION_OF_SEGMENT
      )]
    }
    setorder(out, -n_unique_target_interval_reads_overlapping, feature_start)
    out
  }

  vector_feature_overlap_long <- rbindlist(lapply(seq_len(nrow(target_vector_segments)), function(i) {
    seg <- target_vector_segments[i]
    hits <- vector_features_all[seg$start <= feature_end & seg$end >= feature_start]
    if (!nrow(hits)) {
      hits <- data.table(
        feature_id = "no_feature_overlap",
        feature_name = "no_feature_overlap",
        feature_type = "outside_vector_feature_map",
        feature_start = NA_real_,
        feature_end = NA_real_,
        feature_strand = NA_character_
      )
    }
    cbind(
      seg[, .(
        row_id, read_id, sample, sample_name, sample_source, amplicon_direction,
        name, chr, chr_normalized, start, end, strand, query_start, query_end,
        alm_size, cigar, read_len, classification
      )],
      hits
    )
  }), fill = TRUE)

  if (is.null(vector_feature_overlap_long) || !nrow(vector_feature_overlap_long)) {
    vector_feature_overlap_long <- data.table(
      row_id = integer(), read_id = character(), sample = character(),
      sample_name = character(), sample_source = character(),
      amplicon_direction = character(), name = character(), chr = character(),
      chr_normalized = character(), start = numeric(), end = numeric(),
      strand = character(), query_start = numeric(), query_end = numeric(),
      alm_size = numeric(), cigar = character(), read_len = numeric(),
      classification = character(), feature_id = character(), feature_name = character(),
      feature_type = character(), feature_start = numeric(), feature_end = numeric(),
      feature_strand = character(), overlap_start = numeric(), overlap_end = numeric(),
      overlap_bp = numeric(), feature_length = numeric(), segment_length_on_vector = numeric(),
      fraction_of_feature_covered = numeric(),
      fraction_of_segment_overlapping_feature = numeric(),
      is_significant_vector_feature_overlap = logical()
    )
  } else {
    for (col in c(
      "overlap_start", "overlap_end", "overlap_bp", "feature_length",
      "segment_length_on_vector", "fraction_of_feature_covered",
      "fraction_of_segment_overlapping_feature"
    )) {
      if (!col %in% names(vector_feature_overlap_long)) {
        vector_feature_overlap_long[, (col) := NA_real_]
      }
    }
    vector_feature_overlap_long[, segment_length_on_vector := end - start + 1]
    vector_feature_overlap_long[
      feature_id != "no_feature_overlap",
      `:=`(
        overlap_start = pmax(start, feature_start),
        overlap_end = pmin(end, feature_end),
        feature_length = feature_end - feature_start + 1,
        segment_length_on_vector = end - start + 1
      )
    ]
    vector_feature_overlap_long[
      feature_id != "no_feature_overlap",
      `:=`(
        overlap_bp = overlap_end - overlap_start + 1
      )
    ]
    vector_feature_overlap_long[
      feature_id != "no_feature_overlap",
      `:=`(
        fraction_of_feature_covered = overlap_bp / feature_length,
        fraction_of_segment_overlapping_feature = overlap_bp / segment_length_on_vector
      )
    ]
    vector_feature_overlap_long[
      ,
      is_significant_vector_feature_overlap :=
        !is.na(overlap_bp) &
        (overlap_bp >= MIN_VECTOR_FEATURE_OVERLAP_BP |
           fraction_of_segment_overlapping_feature >= MIN_VECTOR_FEATURE_OVERLAP_FRACTION_OF_SEGMENT)
    ]
  }

  vector_segment_feature_overlap <- copy(vector_feature_overlap_long[
    ,
    .(
      read_id, sample, sample_name, sample_source, amplicon_direction, name,
      chr, start, end, strand, query_start, query_end, alm_size, cigar,
      read_len, classification, feature_id, feature_name, feature_type,
      feature_start, feature_end, feature_strand, overlap_start, overlap_end,
      overlap_bp, feature_length, segment_length_on_vector,
      fraction_of_feature_covered, fraction_of_segment_overlapping_feature,
      is_significant_vector_feature_overlap
    )
  ])
  setorder(vector_segment_feature_overlap, classification, read_id, query_start, start, feature_start)

  vector_segment_dominant_feature <- vector_feature_overlap_long[
    feature_id != "no_feature_overlap"
  ][
    order(row_id, -overlap_bp, feature_start)
  ][
    ,
    .SD[1],
    by = row_id
  ][
    ,
    .(
      row_id, read_id, sample, sample_name, amplicon_direction, name, chr, start, end,
      segment_length_on_vector, classification,
      dominant_feature_id = feature_id,
      dominant_feature_name = feature_name,
      dominant_feature_type = feature_type,
      dominant_feature_start = feature_start,
      dominant_feature_end = feature_end,
      dominant_feature_overlap_bp = overlap_bp,
      dominant_feature_fraction_of_segment = fraction_of_segment_overlapping_feature
    )
  ]
  all_feature_strings <- vector_feature_overlap_long[
    feature_id != "no_feature_overlap",
    .(
      all_overlapping_features = paste(feature_name, collapse = ";"),
      all_overlapping_features_with_bp = paste0(
        feature_id, ":", feature_start, "-", feature_end, "(", overlap_bp, "bp)",
        collapse = ";"
      )
    ),
    by = row_id
  ]
  vector_segment_dominant_feature <- merge(
    vector_segment_dominant_feature,
    all_feature_strings,
    by = "row_id",
    all.x = TRUE,
    sort = FALSE
  )
  setcolorder(
    vector_segment_dominant_feature,
    c(
      "read_id", "sample", "sample_name", "amplicon_direction", "name", "chr",
      "start", "end", "segment_length_on_vector", "classification",
      "dominant_feature_id", "dominant_feature_name", "dominant_feature_type",
      "dominant_feature_start", "dominant_feature_end", "dominant_feature_overlap_bp",
      "dominant_feature_fraction_of_segment", "all_overlapping_features",
      "all_overlapping_features_with_bp"
    )
  )

  vector_segments_multi_feature_qc <- vector_feature_overlap_long[
    feature_id != "no_feature_overlap",
    .(
      read_id = first(read_id),
      sample = first(sample),
      sample_name = first(sample_name),
      amplicon_direction = first(amplicon_direction),
      name = first(name),
      chr = first(chr),
      start = first(start),
      end = first(end),
      segment_length_on_vector = first(segment_length_on_vector),
      classification = first(classification),
      n_features_overlapped_all = uniqueN(feature_id),
      overlapping_feature_ids_all = paste(feature_id, collapse = ";"),
      overlapping_feature_names_all = paste(feature_name, collapse = ";"),
      overlapping_feature_types_all = paste(feature_type, collapse = ";"),
      total_annotated_overlap_bp_all = sum(overlap_bp[feature_type != "unannotated"], na.rm = TRUE)
    ),
    by = row_id
  ]
  vector_segments_multi_feature_qc <- merge(
    vector_segments_multi_feature_qc,
    vector_segment_dominant_feature[
      ,
      .(
        read_id, start, end, dominant_feature_id, dominant_feature_name,
        dominant_feature_type, dominant_feature_overlap_bp,
        dominant_feature_fraction_of_segment
      )
    ],
    by = c("read_id", "start", "end"),
    all.x = TRUE,
    sort = FALSE
  )

  vector_feature_summary_all_overlaps <- make_vector_feature_summary(
    vector_feature_overlap_long[feature_id != "no_feature_overlap"],
    vector_features_all,
    significant_only = FALSE
  )
  vector_feature_summary_significant_overlaps <- make_vector_feature_summary(
    vector_feature_overlap_long[feature_id != "no_feature_overlap"],
    vector_features_all,
    significant_only = TRUE
  )

  small_unannotated_all <- vector_feature_summary_all_overlaps[
    feature_type == "unannotated" & feature_length < 30
  ][
    ,
    .(
      feature_id, feature_name, feature_start, feature_end, feature_length,
      n_vector_segments_overlapping_all = n_vector_segments_overlapping,
      n_unique_reads_overlapping_all = n_unique_target_interval_reads_overlapping,
      median_overlap_bp_all = median_overlap_bp,
      max_overlap_bp_all = max_overlap_bp,
      median_fraction_of_segment_overlapping_feature_all =
        median_fraction_of_segment_overlapping_feature
    )
  ]
  small_unannotated_sig <- vector_feature_summary_significant_overlaps[
    feature_type == "unannotated" & feature_length < 30,
    .(
      feature_id,
      n_vector_segments_overlapping_significant = n_vector_segments_overlapping,
      n_unique_reads_overlapping_significant = n_unique_target_interval_reads_overlapping
    )
  ]
  small_unannotated_examples <- vector_feature_overlap_long[
    feature_type == "unannotated" & feature_length < 30,
    .(
      example_read_names_all = paste(head(unique(name), 10), collapse = ";"),
      example_segment_coordinates_all = paste(
        head(paste0(chr, ":", start, "-", end, " overlap=", overlap_bp, "bp"), 10),
        collapse = ";"
      )
    ),
    by = feature_id
  ]
  small_unannotated_vector_regions_qc <- merge(
    small_unannotated_all,
    small_unannotated_sig,
    by = "feature_id",
    all.x = TRUE,
    sort = FALSE
  )
  small_unannotated_vector_regions_qc <- merge(
    small_unannotated_vector_regions_qc,
    small_unannotated_examples,
    by = "feature_id",
    all.x = TRUE,
    sort = FALSE
  )
  for (col in c("n_vector_segments_overlapping_significant", "n_unique_reads_overlapping_significant")) {
    set(
      small_unannotated_vector_regions_qc,
      which(is.na(small_unannotated_vector_regions_qc[[col]])),
      col,
      0L
    )
  }

  vector_feature_summary <- copy(vector_feature_summary_significant_overlaps)
  vector_feature_summary_notes <- c(
    "Vector feature summary notes",
    "",
    "n_vector_segments_overlapping is the number of vector alignment segments overlapping a feature.",
    "n_unique_target_interval_reads_overlapping is the number of unique biologically relevant reads with at least one vector segment overlapping a feature.",
    "A single read can contribute multiple segments to n_vector_segments_overlapping, but contributes at most once to n_unique_target_interval_reads_overlapping for a feature.",
    "",
    "target_interval_vector_feature_summary_all_overlaps.tsv counts any coordinate overlap, including very small incidental overlaps.",
    "target_interval_vector_feature_summary_significant_overlaps.tsv counts only overlaps where overlap_bp >= MIN_VECTOR_FEATURE_OVERLAP_BP OR fraction_of_segment_overlapping_feature >= MIN_VECTOR_FEATURE_OVERLAP_FRACTION_OF_SEGMENT.",
    paste0("MIN_VECTOR_FEATURE_OVERLAP_BP = ", MIN_VECTOR_FEATURE_OVERLAP_BP),
    paste0("MIN_VECTOR_FEATURE_OVERLAP_FRACTION_OF_SEGMENT = ", MIN_VECTOR_FEATURE_OVERLAP_FRACTION_OF_SEGMENT),
    "",
    "Small unannotated regions can appear in the all-overlaps summary when long vector segments simply pass through them. Use the significant-overlaps and dominant-feature files to interpret biological relevance."
  )

  n_vector_segments_total <- uniqueN(vector_feature_overlap_long$row_id)
  n_vector_segments_with_multiple_feature_overlaps <- vector_segments_multi_feature_qc[
    n_features_overlapped_all > 1,
    .N
  ]
  n_vector_segments_where_dominant_feature_is_unannotated <- vector_segment_dominant_feature[
    dominant_feature_type == "unannotated",
    .N
  ]
  only_small_unannotated_rows <- vector_feature_overlap_long[
    ,
    .(
      n_features = uniqueN(feature_id),
      only_small_unannotated = all(feature_type == "unannotated" & feature_length < 30)
    ),
    by = row_id
  ]
  n_vector_segments_where_only_small_unannotated_overlap <- only_small_unannotated_rows[
    n_features == 1 & only_small_unannotated == TRUE,
    .N
  ]

  vector_segment_feature_overlap_legacy <- vector_feature_overlap_long[, .(
    read_id = first(read_id),
    sample = first(sample),
    sample_name = first(sample_name),
    sample_source = first(sample_source),
    amplicon_direction = first(amplicon_direction),
    name = first(name),
    chr = first(chr),
    start = first(start),
    end = first(end),
    strand = first(strand),
    query_start = first(query_start),
    query_end = first(query_end),
    alm_size = first(alm_size),
    cigar = first(cigar),
    read_len = first(read_len),
    classification = first(classification),
    overlapping_vector_features = paste(unique(feature_name), collapse = ";"),
    overlapping_feature_ids = paste(unique(feature_id), collapse = ";"),
    overlapping_feature_types = paste(unique(feature_type), collapse = ";"),
    n_overlapping_features = uniqueN(feature_id)
  ), by = row_id]

  n_total_unique_reads <- uniqueN(sample_dt$read_id)
  n_target_interval_reads_raw <- nrow(read_flags)
  n_biologically_relevant_reads <- read_flags[is_biologically_relevant_read == TRUE, .N]
  n_removed <- n_total_unique_reads - n_target_interval_reads_raw
  n_target_interval_event_without_cutsite_breakpoint <- read_flags[
    classification == "target_interval_event_without_cutsite_breakpoint",
    .N
  ]

  classification_levels <- data.table(metric = c(
    "target_interval_chr11_only_no_detected_cutsite_indel",
    "target_interval_simple_cutsite_deletion",
    "target_interval_simple_cutsite_insertion",
    "target_interval_simple_cutsite_mixed_indel",
    "target_interval_vector_integration",
    "target_interval_translocation_other_chr",
    "target_interval_complex_vector_plus_other_chr",
    "target_interval_complex_with_cutsite_indel"
  ))
  classification_counts <- merge(
    classification_levels,
    read_flags[
      is_biologically_relevant_read == TRUE,
      .(count = .N),
      by = .(metric = classification)
    ],
    by = "metric",
    all.x = TRUE,
    sort = FALSE
  )
  classification_counts[is.na(count), count := 0L]
  classification_counts[
    ,
    percentage_of_biologically_relevant_reads :=
      100 * count / max(1, n_biologically_relevant_reads)
  ]

  most_common_row <- simple_deletion_size_summary[order(-n_reads, del_size)][1]
  most_common_size <- if (nrow(most_common_row)) most_common_row$del_size else NA_real_
  most_common_n <- if (nrow(most_common_row)) most_common_row$n_reads else 0L
  most_common_insertion_row <- simple_insertion_size_summary[order(-n_reads, insertion_size)][1]
  most_common_insertion_size <- if (nrow(most_common_insertion_row)) {
    most_common_insertion_row$insertion_size
  } else {
    NA_real_
  }
  most_common_insertion_n <- if (nrow(most_common_insertion_row)) {
    most_common_insertion_row$n_reads
  } else {
    0L
  }
  n_multi_del_reads <- uniqueN(
    target_interval_cutsite_deletion_reads[n_cutsite_deletions_in_read > 1, read_id]
  )
  n_multi_ins_reads <- uniqueN(
    target_interval_cutsite_insertion_reads[n_cutsite_insertions_in_read > 1, read_id]
  )
  n_multi_indel_reads <- uniqueN(
    target_interval_cutsite_indel_reads[n_cutsite_indels_in_read > 1, read_id]
  )
  n_cutsite_supported_event_reads <- read_flags[
    (has_vector_segment | has_other_chr_segment) &
      has_chr11_breakpoint_near_cutsite,
    .N
  ]
  n_vector_with_cutsite_breakpoint <- read_flags[
    has_vector_segment == TRUE & has_chr11_breakpoint_near_cutsite == TRUE,
    .N
  ]
  n_translocation_with_cutsite_breakpoint <- read_flags[
    has_other_chr_segment == TRUE & has_chr11_breakpoint_near_cutsite == TRUE,
    .N
  ]
  n_complex_with_cutsite_breakpoint <- read_flags[
    ((has_vector_segment & has_other_chr_segment) |
       (has_cutsite_indel & (has_vector_segment | has_other_chr_segment))) &
      has_chr11_breakpoint_near_cutsite,
    .N
  ]

  summary_metrics <- data.table(
    metric = c(
      "sample",
      "sample_name",
      "sample_source",
      "amplicon_direction",
      "target_window",
      "cutsite_tolerance",
      "target_interval_chr",
      "target_interval_start",
      "target_interval_end",
      "cutsite",
      "cutsite_deletion_window_start",
      "cutsite_deletion_window_end",
      "n_total_unique_reads_in_sample_before_target_filter",
      "n_target_interval_reads_raw",
      "n_biologically_relevant_reads",
      "n_reads_removed_because_not_target_interval",
      "n_target_interval_event_without_cutsite_breakpoint",
      "n_target_interval_chr11_only_reads",
      "n_target_interval_vector_reads",
      "n_target_interval_translocation_reads",
      "n_target_interval_complex_reads",
      "n_target_interval_cutsite_supported_event_reads",
      "n_target_interval_vector_reads_with_cutsite_breakpoint",
      "n_target_interval_translocation_reads_with_cutsite_breakpoint",
      "n_target_interval_complex_reads_with_cutsite_breakpoint",
      "n_target_interval_cutsite_deletion_reads",
      "n_target_interval_cutsite_insertion_reads",
      "n_target_interval_cutsite_indel_reads",
      "n_target_interval_simple_cutsite_deletion_reads",
      "n_target_interval_simple_cutsite_insertion_reads",
      "n_target_interval_simple_cutsite_mixed_indel_reads",
      "n_target_interval_complex_with_cutsite_indel_reads",
      "n_simple_cutsite_deletion_reads",
      "n_simple_cutsite_insertion_reads",
      "n_simple_cutsite_indel_reads",
      "n_distinct_simple_cutsite_deletion_sizes",
      "n_distinct_simple_cutsite_insertion_sizes",
      "most_common_simple_cutsite_deletion_size",
      "most_common_simple_cutsite_insertion_size",
      "n_reads_with_most_common_simple_cutsite_deletion_size",
      "n_reads_with_most_common_simple_cutsite_insertion_size",
      "n_reads_with_multiple_cutsite_deletions",
      "n_reads_with_multiple_cutsite_insertions",
      "n_reads_with_multiple_cutsite_indels",
      "n_vector_segments_total",
      "n_vector_segments_with_multiple_feature_overlaps",
      "n_vector_segments_where_dominant_feature_is_unannotated",
      "n_vector_segments_where_only_small_unannotated_overlap"
    ),
    value = as.character(c(
      sample_value,
      sample_name_value,
      sample_source_value,
      direction,
      TARGET_WINDOW,
      CUTSITE_TOLERANCE,
      target_chr_normalized,
      target_interval_start,
      target_interval_end,
      CUTSITE,
      cutsite_deletion_start,
      cutsite_deletion_end,
      n_total_unique_reads,
      n_target_interval_reads_raw,
      n_biologically_relevant_reads,
      n_removed,
      n_target_interval_event_without_cutsite_breakpoint,
      read_flags[!has_vector_segment & !has_other_chr_segment, .N],
      n_vector_with_cutsite_breakpoint,
      n_translocation_with_cutsite_breakpoint,
      read_flags[classification %chin% c(
        "target_interval_complex_vector_plus_other_chr",
        "target_interval_complex_with_cutsite_indel"
      ), .N],
      n_cutsite_supported_event_reads,
      n_vector_with_cutsite_breakpoint,
      n_translocation_with_cutsite_breakpoint,
      n_complex_with_cutsite_breakpoint,
      read_flags[is_biologically_relevant_read == TRUE & has_cutsite_deletion == TRUE, .N],
      read_flags[is_biologically_relevant_read == TRUE & has_cutsite_insertion == TRUE, .N],
      read_flags[is_biologically_relevant_read == TRUE & has_cutsite_indel == TRUE, .N],
      read_flags[classification == "target_interval_simple_cutsite_deletion", .N],
      read_flags[classification == "target_interval_simple_cutsite_insertion", .N],
      read_flags[classification == "target_interval_simple_cutsite_mixed_indel", .N],
      read_flags[classification %chin% c(
        "target_interval_complex_with_cutsite_indel"
      ), .N],
      n_simple_cutsite_deletion_reads,
      n_simple_cutsite_insertion_reads,
      n_simple_cutsite_indel_reads,
      uniqueN(simple_deletion_size_summary$del_size),
      uniqueN(simple_insertion_size_summary$insertion_size),
      most_common_size,
      most_common_insertion_size,
      most_common_n,
      most_common_insertion_n,
      n_multi_del_reads,
      n_multi_ins_reads,
      n_multi_indel_reads,
      n_vector_segments_total,
      n_vector_segments_with_multiple_feature_overlaps,
      n_vector_segments_where_dominant_feature_is_unannotated,
      n_vector_segments_where_only_small_unannotated_overlap
    ))
  )
  summary_metrics[, count := suppressWarnings(as.numeric(value))]
  non_count_metrics <- c(
    "sample", "sample_name", "sample_source", "amplicon_direction",
    "target_window", "cutsite_tolerance", "target_interval_chr",
    "target_interval_start", "target_interval_end", "cutsite",
    "cutsite_deletion_window_start", "cutsite_deletion_window_end",
    "most_common_simple_cutsite_deletion_size",
    "most_common_simple_cutsite_insertion_size"
  )
  summary_metrics[metric %chin% non_count_metrics, count := NA_real_]
  summary_metrics[, percentage_of_biologically_relevant_reads := fifelse(
    metric %chin% c(
      non_count_metrics,
      "n_total_unique_reads_in_sample_before_target_filter",
      "n_target_interval_reads_raw",
      "n_reads_removed_because_not_target_interval",
      "n_target_interval_event_without_cutsite_breakpoint",
      "n_distinct_simple_cutsite_deletion_sizes",
      "n_distinct_simple_cutsite_insertion_sizes",
      "n_vector_segments_total",
      "n_vector_segments_with_multiple_feature_overlaps",
      "n_vector_segments_where_dominant_feature_is_unannotated",
      "n_vector_segments_where_only_small_unannotated_overlap"
    ),
    NA_real_,
    100 * count / max(1, n_biologically_relevant_reads)
  )]

  summary_counts <- rbindlist(list(
    data.table(section = "control_and_main_metrics", summary_metrics),
    data.table(
      section = "classification",
      metric = classification_counts$metric,
      value = as.character(classification_counts$count),
      count = classification_counts$count,
      percentage_of_biologically_relevant_reads =
        classification_counts$percentage_of_biologically_relevant_reads
    )
  ), fill = TRUE)

  fwrite(summary_counts, file.path(output_dir, "summary_counts.tsv"), sep = "\t")
  fwrite(read_classification, file.path(output_dir, "read_classification.tsv"), sep = "\t")
  fwrite(segment_level, file.path(output_dir, "segment_level.tsv"), sep = "\t")
  fwrite(target_interval_reads_raw, file.path(output_dir, "target_interval_reads_raw.tsv"), sep = "\t")
  fwrite(target_interval_reads, file.path(output_dir, "target_interval_reads.tsv"), sep = "\t")
  fwrite(target_interval_chr11_only_reads, file.path(output_dir, "target_interval_chr11_only_reads.tsv"), sep = "\t")
  fwrite(target_interval_vector_reads, file.path(output_dir, "target_interval_vector_reads.tsv"), sep = "\t")
  fwrite(target_interval_translocation_reads, file.path(output_dir, "target_interval_translocation_reads.tsv"), sep = "\t")
  fwrite(target_interval_complex_reads, file.path(output_dir, "target_interval_complex_reads.tsv"), sep = "\t")
  fwrite(
    target_interval_event_reads_without_cutsite_breakpoint,
    file.path(output_dir, "target_interval_event_reads_without_cutsite_breakpoint.tsv"),
    sep = "\t"
  )
  fwrite(
    target_interval_vector_reads_without_cutsite_breakpoint,
    file.path(output_dir, "target_interval_vector_reads_without_cutsite_breakpoint.tsv"),
    sep = "\t"
  )
  fwrite(
    target_interval_translocation_reads_without_cutsite_breakpoint,
    file.path(output_dir, "target_interval_translocation_reads_without_cutsite_breakpoint.tsv"),
    sep = "\t"
  )
  fwrite(
    target_interval_complex_reads_without_cutsite_breakpoint,
    file.path(output_dir, "target_interval_complex_reads_without_cutsite_breakpoint.tsv"),
    sep = "\t"
  )
  fwrite(
    target_interval_cutsite_supported_event_reads,
    file.path(output_dir, "target_interval_cutsite_supported_event_reads.tsv"),
    sep = "\t"
  )
  fwrite(target_interval_cutsite_deletion_reads, file.path(output_dir, "target_interval_cutsite_deletion_reads.tsv"), sep = "\t")
  fwrite(target_interval_cutsite_insertion_reads, file.path(output_dir, "target_interval_cutsite_insertion_reads.tsv"), sep = "\t")
  fwrite(target_interval_cutsite_indel_reads, file.path(output_dir, "target_interval_cutsite_indel_reads.tsv"), sep = "\t")
  fwrite(simple_deletion_size_summary, file.path(output_dir, "target_interval_simple_cutsite_deletion_size_summary.tsv"), sep = "\t")
  fwrite(simple_insertion_size_summary, file.path(output_dir, "target_interval_simple_cutsite_insertion_size_summary.tsv"), sep = "\t")
  fwrite(simple_indel_size_summary, file.path(output_dir, "target_interval_simple_cutsite_indel_size_summary.tsv"), sep = "\t")
  fwrite(target_interval_reads_with_multiple_cutsite_deletions, file.path(output_dir, "target_interval_reads_with_multiple_cutsite_deletions.tsv"), sep = "\t")
  fwrite(target_interval_reads_with_multiple_cutsite_insertions, file.path(output_dir, "target_interval_reads_with_multiple_cutsite_insertions.tsv"), sep = "\t")
  fwrite(target_interval_reads_with_multiple_cutsite_indels, file.path(output_dir, "target_interval_reads_with_multiple_cutsite_indels.tsv"), sep = "\t")
  fwrite(vector_features_all, file.path(output_dir, "manual_vector_features_with_unannotated.tsv"), sep = "\t")
  fwrite(vector_segment_feature_overlap, file.path(output_dir, "target_interval_vector_segment_feature_overlap.tsv"), sep = "\t")
  fwrite(vector_feature_summary_all_overlaps, file.path(output_dir, "target_interval_vector_feature_summary_all_overlaps.tsv"), sep = "\t")
  fwrite(vector_feature_summary_significant_overlaps, file.path(output_dir, "target_interval_vector_feature_summary_significant_overlaps.tsv"), sep = "\t")
  fwrite(vector_feature_summary, file.path(output_dir, "target_interval_vector_feature_summary.tsv"), sep = "\t")
  fwrite(small_unannotated_vector_regions_qc, file.path(output_dir, "target_interval_small_unannotated_vector_regions_qc.tsv"), sep = "\t")
  fwrite(vector_segments_multi_feature_qc, file.path(output_dir, "target_interval_vector_segments_multi_feature_qc.tsv"), sep = "\t")
  fwrite(vector_segment_dominant_feature, file.path(output_dir, "target_interval_vector_segment_dominant_feature.tsv"), sep = "\t")
  writeLines(vector_feature_summary_notes, file.path(output_dir, "vector_feature_summary_notes.txt"))
  fwrite(vector_segments_out_of_range, file.path(output_dir, "target_interval_vector_segments_out_of_range.tsv"), sep = "\t")

  summary_row <- data.table(
    sample = sample_value,
    sample_name = sample_name_value,
    sample_source = sample_source_value,
    amplicon_direction = direction,
    output_folder = output_dir,
    target_window = TARGET_WINDOW,
    cutsite_tolerance = CUTSITE_TOLERANCE,
    target_interval_chr = target_chr_normalized,
    target_interval_start = target_interval_start,
    target_interval_end = target_interval_end,
    cutsite = CUTSITE,
    cutsite_deletion_window_start = cutsite_deletion_start,
    cutsite_deletion_window_end = cutsite_deletion_end,
    n_total_unique_reads_in_sample_before_target_filter = n_total_unique_reads,
    n_target_interval_reads_raw = n_target_interval_reads_raw,
    n_biologically_relevant_reads = n_biologically_relevant_reads,
    n_reads_removed_because_not_target_interval = n_removed,
    n_target_interval_event_without_cutsite_breakpoint = n_target_interval_event_without_cutsite_breakpoint,
    n_target_interval_chr11_only_reads = read_flags[!has_vector_segment & !has_other_chr_segment, .N],
    n_target_interval_vector_reads = n_vector_with_cutsite_breakpoint,
    n_target_interval_translocation_reads = n_translocation_with_cutsite_breakpoint,
    n_target_interval_complex_reads = read_flags[classification %chin% c(
      "target_interval_complex_vector_plus_other_chr",
      "target_interval_complex_with_cutsite_indel"
    ), .N],
    n_target_interval_cutsite_supported_event_reads = n_cutsite_supported_event_reads,
    n_target_interval_vector_reads_with_cutsite_breakpoint = n_vector_with_cutsite_breakpoint,
    n_target_interval_translocation_reads_with_cutsite_breakpoint = n_translocation_with_cutsite_breakpoint,
    n_target_interval_complex_reads_with_cutsite_breakpoint = n_complex_with_cutsite_breakpoint,
    n_target_interval_cutsite_deletion_reads = read_flags[
      is_biologically_relevant_read == TRUE & has_cutsite_deletion == TRUE, .N
    ],
    n_target_interval_cutsite_insertion_reads = read_flags[
      is_biologically_relevant_read == TRUE & has_cutsite_insertion == TRUE, .N
    ],
    n_target_interval_cutsite_indel_reads = read_flags[
      is_biologically_relevant_read == TRUE & has_cutsite_indel == TRUE, .N
    ],
    n_target_interval_simple_cutsite_deletion_reads = read_flags[
      classification == "target_interval_simple_cutsite_deletion", .N
    ],
    n_target_interval_simple_cutsite_insertion_reads = read_flags[
      classification == "target_interval_simple_cutsite_insertion", .N
    ],
    n_target_interval_simple_cutsite_mixed_indel_reads = read_flags[
      classification == "target_interval_simple_cutsite_mixed_indel", .N
    ],
    n_target_interval_complex_with_cutsite_indel_reads = read_flags[
      classification == "target_interval_complex_with_cutsite_indel", .N
    ],
    n_simple_cutsite_deletion_reads = n_simple_cutsite_deletion_reads,
    n_simple_cutsite_insertion_reads = n_simple_cutsite_insertion_reads,
    n_simple_cutsite_indel_reads = n_simple_cutsite_indel_reads,
    n_distinct_simple_cutsite_deletion_sizes = uniqueN(simple_deletion_size_summary$del_size),
    n_distinct_simple_cutsite_insertion_sizes = uniqueN(simple_insertion_size_summary$insertion_size),
    most_common_simple_cutsite_deletion_size = most_common_size,
    most_common_simple_cutsite_insertion_size = most_common_insertion_size,
    n_reads_with_most_common_simple_cutsite_deletion_size = most_common_n,
    n_reads_with_most_common_simple_cutsite_insertion_size = most_common_insertion_n,
    n_reads_with_multiple_cutsite_deletions = n_multi_del_reads,
    n_reads_with_multiple_cutsite_insertions = n_multi_ins_reads,
    n_reads_with_multiple_cutsite_indels = n_multi_indel_reads,
    n_vector_segments_total = n_vector_segments_total,
    n_vector_segments_with_multiple_feature_overlaps = n_vector_segments_with_multiple_feature_overlaps,
    n_vector_segments_where_dominant_feature_is_unannotated = n_vector_segments_where_dominant_feature_is_unannotated,
    n_vector_segments_where_only_small_unannotated_overlap = n_vector_segments_where_only_small_unannotated_overlap
  )

  metadata_row <- data.table(
    sample = sample_value,
    sample_name = sample_name_value,
    sample_source = sample_source_value,
    amplicon_direction = direction,
    n_rows_in_data = nrow(sample_dt),
    n_unique_reads_in_data = n_total_unique_reads,
    target_interval_chr = target_chr_normalized,
    target_interval_start = target_interval_start,
    target_interval_end = target_interval_end,
    output_folder = output_dir,
    status = "ok",
    notes = ""
  )

  list(summary_row = summary_row, metadata_row = metadata_row)
}

# -----------------------------
# Load and validate inputs
# -----------------------------
if (!file.exists(DATA_FILE)) stop("Missing input data file: ", DATA_FILE)
if (!file.exists(METADATA_FILE)) stop("Missing metadata file: ", METADATA_FILE)

data_header <- names(fread(DATA_FILE, nrows = 0, showProgress = FALSE))
metadata_header <- names(fread(METADATA_FILE, nrows = 0, showProgress = FALSE))
missing_data_cols <- setdiff(required_data_cols, data_header)
missing_metadata_cols <- setdiff(required_metadata_cols, metadata_header)

if (length(missing_data_cols)) {
  stop("data/sequences.tsv.gz is missing required columns: ", paste(missing_data_cols, collapse = ", "))
}
if (length(missing_metadata_cols)) {
  stop("data/af.tsv is missing required columns: ", paste(missing_metadata_cols, collapse = ", "))
}

cat("Controllo colonne: OK\n")

data_select_cols <- c(required_data_cols, intersect(optional_data_cols, data_header))
data_dt <- fread(DATA_FILE, select = data_select_cols, showProgress = FALSE)
metadata_dt <- fread(METADATA_FILE, showProgress = FALSE)

missing_optional_data_cols <- setdiff(optional_data_cols, names(data_dt))
for (col in missing_optional_data_cols) {
  if (col %chin% c("read_len", "alm_size", "score")) {
    data_dt[, (col) := NA_real_]
  } else {
    data_dt[, (col) := NA_character_]
  }
}
setcolorder(data_dt, output_data_cols)

numeric_cols <- c("start", "end", "query_start", "query_end", "read_len", "alm_size", "score")
for (col in numeric_cols) {
  set(data_dt, j = col, value = to_numeric_quiet(data_dt[[col]]))
}

metadata_dt[, amplicon_direction := derive_amplicon_direction(sample_source)]
ambiguous_direction <- metadata_dt[
  is.na(amplicon_direction) |
    (grepl("downstream", sample_source, ignore.case = TRUE) &
       grepl("upstream", sample_source, ignore.case = TRUE))
]
if (nrow(ambiguous_direction)) {
  stop(
    "Cannot derive unambiguous upstream/downstream from sample_source for samples: ",
    paste(ambiguous_direction$sample, collapse = ", ")
  )
}

if (anyDuplicated(metadata_dt$sample)) {
  stop("Metadata contains duplicated sample values: ",
       paste(unique(metadata_dt$sample[duplicated(metadata_dt$sample)]), collapse = ", "))
}

data_samples <- sort(unique(data_dt$sample))
metadata_samples <- sort(unique(metadata_dt$sample))
missing_samples <- setdiff(metadata_samples, data_samples)
if (length(missing_samples)) {
  stop("Metadata samples not present in data/sequences.tsv.gz: ", paste(missing_samples, collapse = ", "))
}
extra_data_samples <- setdiff(data_samples, metadata_samples)

pair_check <- metadata_dt[
  ,
  .(
    has_upstream = any(amplicon_direction == "upstream"),
    has_downstream = any(amplicon_direction == "downstream")
  ),
  by = sample_name
]
pair_notes <- pair_check[!(has_upstream & has_downstream)]

global_output_dir <- make_unique_dir(GLOBAL_OUTPUT_BASE)
vector_features_all <- manual_vector_features_with_unannotated(VECTOR_LENGTH)

summary_rows <- list()
metadata_rows <- list()
for (i in seq_len(nrow(metadata_dt))) {
  res <- run_one_sample(metadata_dt[i], data_dt, vector_features_all, global_output_dir)
  summary_rows[[i]] <- res$summary_row
  metadata_rows[[i]] <- res$metadata_row
}

all_samples_summary_counts <- rbindlist(summary_rows, fill = TRUE)
all_samples_metadata_check <- rbindlist(metadata_rows, fill = TRUE)
if (nrow(pair_notes)) {
  all_samples_metadata_check[
    sample_name %chin% pair_notes$sample_name,
    notes := paste0(notes, "sample_name lacks complete upstream/downstream pair;")
  ]
}
if (nrow(metadata_dt) != 10L) {
  all_samples_metadata_check[
    ,
    notes := paste0(notes, "metadata row count is ", nrow(metadata_dt), ", expected 10;")
  ]
}
if (length(extra_data_samples)) {
  extra_rows <- data_dt[
    sample %chin% extra_data_samples,
    .(n_rows_in_data = .N, n_unique_reads_in_data = uniqueN(paste(sample, name, sep = "__"))),
    by = sample
  ][
    ,
    `:=`(
      sample_name = NA_character_,
      sample_source = NA_character_,
      amplicon_direction = NA_character_,
      target_interval_chr = NA_character_,
      target_interval_start = NA_real_,
      target_interval_end = NA_real_,
      output_folder = NA_character_,
      status = "data_sample_not_in_metadata",
      notes = "Present in data/sequences.tsv.gz but absent from data/af.tsv."
    )
  ]
  setcolorder(extra_rows, names(all_samples_metadata_check))
  all_samples_metadata_check <- rbindlist(list(all_samples_metadata_check, extra_rows), fill = TRUE)
}

run_manifest <- data.table(
  input_data_file = DATA_FILE,
  input_metadata_file = METADATA_FILE,
  script_file = file.path(SCRIPT_DIR, "analyze_all_samples_window5_biologically_relevant_indels_github.R"),
  run_datetime = as.character(Sys.time()),
  n_metadata_rows = nrow(metadata_dt),
  n_output_folders_created = nrow(metadata_dt)
)

fwrite(all_samples_summary_counts, file.path(global_output_dir, "all_samples_summary_counts.tsv"), sep = "\t")
fwrite(all_samples_metadata_check, file.path(global_output_dir, "all_samples_metadata_check.tsv"), sep = "\t")
fwrite(run_manifest, file.path(global_output_dir, "all_samples_run_manifest.tsv"), sep = "\t")

console_summary <- all_samples_summary_counts[
  ,
  .(
    sample_name,
    amplicon_direction,
    n_biologically_relevant_reads,
    n_target_interval_cutsite_deletion_reads,
    n_target_interval_cutsite_insertion_reads,
    n_target_interval_cutsite_indel_reads,
    n_target_interval_simple_cutsite_deletion_reads,
    n_target_interval_simple_cutsite_insertion_reads,
    n_target_interval_simple_cutsite_mixed_indel_reads,
    n_target_interval_vector_reads,
    n_target_interval_translocation_reads,
    n_target_interval_complex_reads
  )
]

cat("Analisi window5 biologically relevant indels\n")
cat("TARGET_WINDOW =", TARGET_WINDOW, "\n")
cat("CUTSITE_TOLERANCE =", CUTSITE_TOLERANCE, "\n")
cat("Cartella globale:", global_output_dir, "\n")
cat("Numero sample analizzati:", nrow(metadata_dt), "\n")
print(console_summary)
