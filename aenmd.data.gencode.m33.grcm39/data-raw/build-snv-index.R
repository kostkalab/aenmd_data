# Preserve the existing substitution rules and exclude the terminal codon.
stop_keys <- function(cds, exons) {
  codons <- as.character(Biostrings::codons(cds))
  codons <- head(codons, -1L)
  rules <- data.frame(
    pattern = c(
      "^T[CGT][AG]$", "^T[AG][CGT]$", "^T[ACT]A$", "^TA[ACT]$",
      "^[ACG](AA|AG|GA)$"
    ),
    offset = c(2L, 3L, 2L, 3L, 1L),
    alt = c("A", "A", "G", "G", "T")
  )
  minus <- as.character(GenomicRanges::strand(exons)[1L]) == "-"
  positions <- IRanges::IntegerList(lapply(seq_along(exons), function(i) {
    start <- GenomicRanges::start(exons)[i]
    end <- GenomicRanges::end(exons)[i]
    if (minus) seq.int(end, start) else seq.int(start, end)
  }))
  coordinates <- unlist(positions, use.names = FALSE)
  complement <- c(A = "T", C = "G", G = "C", T = "A")
  chrom <- as.character(GenomicRanges::seqnames(exons)[1L])

  unlist(lapply(seq_len(nrow(rules)), function(i) {
    matches <- grep(rules$pattern[i], codons)
    if (!length(matches)) {
      return(character())
    }
    offset <- rules$offset[i]
    ref <- substring(codons[matches], offset, offset)
    alt <- rules$alt[i]
    if (minus) {
      ref <- complement[ref]
      alt <- complement[alt]
    }
    pos <- coordinates[3L * (matches - 1L) + offset]
    sprintf("%s:%09d|%s|%s", chrom, pos, ref, alt)
  }), use.names = FALSE)
}

build_snv_index <- function(extdata, fasta_path, output) {
  reference_md5 <- "bffa410b822ae1518413091fed1e4aa8"
  if (!identical(unname(tools::md5sum(fasta_path)), reference_md5)) {
    stop("The input must be the verified GENCODE M39 GRCm39 primary FASTA.")
  }
  if (file.exists(output)) {
    stop("Output already exists: ", output)
  }

  inputs <- file.path(extdata, c(
    "env_gencode_v43_exns_byTx.rds",
    "env_gencode_v43_seqs_byTx.rds",
    "gr_gencode_v43_txs-mask.rds"
  ))
  exons <- readRDS(inputs[1L])
  cds <- readRDS(inputs[2L])
  mask <- readRDS(inputs[3L])
  ids <- sort(unique(unlist(mask$transcript_id, use.names = FALSE)), method = "radix")
  stopifnot(
    length(ids) > 0L, all(grepl("^ENSMUST", ids)),
    all(ids %in% ls(exons)), all(ids %in% ls(cds)),
    identical(unique(unname(GenomeInfoDb::genome(mask))), "GRCm39")
  )

  message("Building the M33 stop-gain index for ", length(ids), " transcripts.")
  keys_by_tx <- lapply(seq_along(ids), function(i) {
    if (i %% 5000L == 0L) message(i, " / ", length(ids), " transcripts")
    tx <- ids[i]
    stop_keys(cds[[tx]], exons[[tx]])
  })
  keys <- unlist(keys_by_tx, use.names = FALSE)
  stopifnot(length(keys) > 0L, all(grepl(
    "^(?:[1-9]|1[0-9]|X|Y|MT):[0-9]{9}\\|[ACGT]\\|[ACGT]$", keys, perl = TRUE
  )))
  key_map <- split(
    rep(ids, lengths(keys_by_tx)),
    factor(keys, levels = sort(unique(keys), method = "radix"))
  )
  keys <- names(key_map)
  values <- vapply(key_map, function(x) paste(unique(x), collapse = "|"),
                   character(1), USE.NAMES = FALSE)

  message("Checking stop-gain reference bases against the verified GRCm39 FASTA.")
  stage <- tempfile(".gencode-m33-", tmpdir = dirname(output))
  stopifnot(dir.create(stage))
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  fasta <- file.path(stage, "genome.fa")
  R.utils::gunzip(fasta_path, destname = fasta, remove = FALSE)
  Rsamtools::indexFa(fasta)
  sample_index <- unique(round(seq(1L, length(keys), length.out = 10000L)))
  sampled <- do.call(rbind, strsplit(keys[sample_index], "[:|]"))
  chrom <- ifelse(sampled[, 1L] == "MT", "chrM", paste0("chr", sampled[, 1L]))
  ranges <- GenomicRanges::GRanges(
    chrom, IRanges::IRanges(as.integer(sampled[, 2L]), width = 1L)
  )
  reference <- unname(as.character(Rsamtools::scanFa(fasta, ranges)))
  stopifnot(length(reference) == nrow(sampled), !anyNA(reference))
  mismatch <- which(reference != sampled[, 3L])
  if (length(mismatch)) {
    stop("GRCm39 reference mismatch for ", keys[sample_index[mismatch[1L]]])
  }

  bundle <- file.path(stage, "index")
  stopifnot(dir.create(bundle))
  files <- file.path(bundle, paste0(
    "tri-", c("keys", "vals"), "_gencode_m33_all-stop-making-snvs.rds"
  ))
  saveRDS(keys, files[1L], compress = "xz")
  saveRDS(values, files[2L], compress = "xz")
  writeLines(
    c(
      paste("GRCm39 primary FASTA MD5:", reference_md5),
      paste("M33 input MD5:", basename(inputs), unname(tools::md5sum(inputs))),
      paste("Indexed transcripts:", sum(lengths(keys_by_tx) > 0L)),
      paste("Unique stop-gain SNVs:", length(keys)),
      paste("Reference bases verified:", length(sample_index)),
      paste("Output MD5:", basename(files), unname(tools::md5sum(files)))
    ),
    file.path(bundle, "snv-index-manifest.txt")
  )
  stopifnot(file.rename(bundle, output))
  message("Wrote ", length(keys), " verified mouse stop-gain keys to ", output, ".")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript build-snv-index.R EXT_DATA GRCM39_FASTA_GZ OUTPUT_DIR")
}
build_snv_index(args[1L], args[2L], args[3L])
