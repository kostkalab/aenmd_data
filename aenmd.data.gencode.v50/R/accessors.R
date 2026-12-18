annotation_cache <- new.env(parent = emptyenv())

read_annotation_file <- function(name) {
  path <- system.file(
    "extdata", paste0(name, ".rds"),
    package = "aenmd.data.gencode.v50"
  )
  if (!nzchar(path)) {
    stop("Missing GENCODE v50 data artifact: ", name, call. = FALSE)
  }
  readRDS(path)
}

annotation_data <- function(name) {
  if (!exists(name, envir = annotation_cache, inherits = FALSE)) {
    if (name == "snv_index") {
      keys <- read_annotation_file("tri-keys_gencode_v50_all-stop-making-snvs")
      vals <- read_annotation_file("tri-vals_gencode_v50_all-stop-making-snvs")
      value <- triebeard::trie(keys = keys, values = vals)
    } else {
      value <- read_annotation_file(name)
    }
    annotation_cache[[name]] <- value
  }
  annotation_cache[[name]]
}

ad_get_genome <- function(details = FALSE) {
  if (details) {
    return(GenomeInfoDb::seqinfo(ad_get_txs()))
  }
  "GRCh38"
}

ad_get_txs <- function() annotation_data("gr_gencode_v50_txs")

ad_get_txs_mask <- function() annotation_data("gr_gencode_v50_txs-mask")

ad_get_spl_mask <- function() annotation_data("gr_gencode_v50_spl-mask")

ad_get_exns_by_tx <- function(txname) {
  annotation_data("env_gencode_v50_exns_byTx")[[txname]]
}

ad_get_cds_by_tx <- function(txname) {
  annotation_data("env_gencode_v50_seqs_byTx")[[txname]]
}

ad_is_single_exn_tx <- function(txname) {
  transcripts <- annotation_data("env_gencode_v50_set")
  vapply(txname, function(id) {
    !is.na(id) && nzchar(id) &&
      exists(id, envir = transcripts, inherits = FALSE)
  }, logical(1), USE.NAMES = FALSE)
}

ad_is_ptc_snv <- function(keys, txname = NULL) {
  result <- rep(FALSE, length(keys))
  valid <- grepl(
    "^(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT):[0-9]{9}\\|[ACGT]\\|[ACGT]$",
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
