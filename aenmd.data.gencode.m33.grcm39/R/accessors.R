annotation_cache <- new.env(parent = emptyenv())

read_annotation_file <- function(name) {
  path <- system.file(
    "extdata", paste0(name, ".rds"),
    package = "aenmd.data.gencode.m33.grcm39"
  )
  if (!nzchar(path)) {
    stop("Missing GENCODE M33 data artifact: ", name, call. = FALSE)
  }
  readRDS(path)
}

annotation_data <- function(name) {
  if (!exists(name, envir = annotation_cache, inherits = FALSE)) {
    if (name == "snv_index") {
      keys <- read_annotation_file("tri-keys_gencode_m33_all-stop-making-snvs")
      vals <- read_annotation_file("tri-vals_gencode_m33_all-stop-making-snvs")
      value <- triebeard::trie(keys = keys, values = vals)
    } else {
      value <- read_annotation_file(name)
    }
    annotation_cache[[name]] <- value
  }
  annotation_cache[[name]]
}

#' Get the annotation genome
#'
#' This package provides mouse GENCODE M33 annotation on GRCm39.
#'
#' @param details Logical scalar. If \code{TRUE}, return reference sequence
#'   information.
#' @return The assembly name as a character string or, when \code{details}
#'   is \code{TRUE}, a \code{Seqinfo} object.
#' @importClassesFrom Biostrings DNAString
#' @importClassesFrom GenomicRanges GRanges
#' @export
ad_get_genome <- function(details = FALSE) {
  if (details) {
    return(GenomeInfoDb::seqinfo(ad_get_txs()))
  }
  "GRCm39"
}

#' Get the annotated transcripts
#'
#' @return A \code{GRanges} with one range per transcript and transcript
#'   annotation in its metadata.
#' @export
ad_get_txs <- function() annotation_data("gr_gencode_v43_txs")

#' Get the coding exon mask
#'
#' @return A \code{GRanges} of coding intervals. The \code{transcript_id}
#'   metadata column lists the overlapping coding transcripts for each interval.
#' @export
ad_get_txs_mask <- function() annotation_data("gr_gencode_v43_txs-mask")

#' Get the splice-region mask
#'
#' @return A \code{GRanges} of splice-region intervals.
#' @export
ad_get_spl_mask <- function() annotation_data("gr_gencode_v43_spl-mask")

#' Get the coding exons of a transcript
#'
#' @param txname A single versioned GENCODE transcript identifier.
#' @return A \code{GRanges} of coding exons in 5' to 3' transcript order,
#'   or \code{NULL} if the transcript is absent.
#' @export
ad_get_exns_by_tx <- function(txname) {
  annotation_data("env_gencode_v43_exns_byTx")[[txname]]
}

#' Get the coding DNA sequence of a transcript
#'
#' @param txname A single versioned GENCODE transcript identifier.
#' @return A \code{DNAString} containing the spliced coding sequence,
#'   or \code{NULL} if the transcript is absent.
#' @export
ad_get_cds_by_tx <- function(txname) {
  annotation_data("env_gencode_v43_seqs_byTx")[[txname]]
}

#' Check for single-exon transcripts
#'
#' @param txname A character vector of versioned GENCODE transcript identifiers.
#' @return One logical value per identifier. Missing or unrecognized identifiers
#'   return \code{FALSE}.
#' @export
ad_is_single_exn_tx <- function(txname) {
  transcripts <- annotation_data("env_gencode_v43_set")
  vapply(txname, function(id) {
    !is.na(id) && nzchar(id) &&
      exists(id, envir = transcripts, inherits = FALSE)
  }, logical(1), USE.NAMES = FALSE)
}

#' Check for stop-gain SNVs
#'
#' @param keys A character vector of SNV keys in the form
#'   \code{chrom:start|ref|alt}. Use NCBI chromosome names and pad the
#'   one-based position to nine digits.
#' @param txname A single versioned GENCODE transcript identifier.
#'   Use \code{NULL} to query across all transcripts.
#' @return One logical value per key indicating whether it introduces a
#'   premature stop codon in the requested transcript or transcript set.
#' @export
ad_is_ptc_snv <- function(keys, txname = NULL) {
  result <- rep(FALSE, length(keys))
  valid <- grepl(
    "^(?:[1-9]|1[0-9]|X|Y|MT):[0-9]{9}\\|[ACGT]\\|[ACGT]$",
    keys,
    perl = TRUE
  )
  if (!any(valid)) {
    return(result)
  }

  matches <- triebeard::longest_match(annotation_data("snv_index"), keys[valid])
  present <- !is.na(matches)
  if (!is.null(txname)) {
    present[present] <- vapply(
      strsplit(matches[present], "|", fixed = TRUE),
      function(transcripts) txname %in% transcripts,
      logical(1)
    )
  }
  result[valid] <- present
  result
}
