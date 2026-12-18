input_md5 <- c(
  "gencode.v50.annotation.gtf.gz" = "2d273848c6068682fabea72fae4896a9",
  "GRCh38.primary_assembly.genome.fa.gz" = "da1a11258be075cfa7af718162c894e7"
)
source_url <- paste0(
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/",
  names(input_md5)
)
reference_chromosomes <- paste0("chr", c(seq_len(22L), "X", "Y", "M"))

transcript_tags <- function(gtf_path, transcript_ids) {
  input <- gzfile(gtf_path, open = "rt")
  on.exit(close(input))
  result <- vector("list", length(transcript_ids))
  repeat {
    lines <- readLines(input, n = 50000L)
    if (!length(lines)) break
    rows <- grep("^[^\t]+\t[^\t]+\ttranscript\t", lines, value = TRUE)
    id_matches <- regexpr('transcript_id "[^"]+"', rows)
    stopifnot(all(id_matches > 0L))
    ids <- sub('^transcript_id "(.*)"$', "\\1", regmatches(rows, id_matches))
    indices <- match(ids, transcript_ids)
    found <- !is.na(indices)
    rows <- rows[found]
    matches <- gregexpr('(?:^|;) *tag "[^"]+"', rows, perl = TRUE)
    tags <- lapply(regmatches(rows, matches), function(x) {
      sub('^.*tag "(.*)"$', "\\1", x)
    })
    result[indices[found]] <- tags
  }
  IRanges::CharacterList(result)
}

transcript_mask <- function(ranges) {
  GenomicRanges::strand(ranges) <- "*"
  mask <- GenomicRanges::reduce(ranges, with.revmap = TRUE)
  tx_ids <- names(ranges)
  mask$transcript_id <- lapply(mask$revmap, function(i) unique(tx_ids[i]))
  mask$revmap <- NULL
  mask
}

# Keep the v43 substitution rules and terminal-codon exclusion for the pilot.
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

build_gencode <- function(gtf_path, fasta_path, output,
                          chromosomes = reference_chromosomes) {
  stopifnot(
    length(chromosomes) > 0L, !anyDuplicated(chromosomes),
    all(chromosomes %in% reference_chromosomes)
  )
  inputs <- c(gtf_path, fasta_path)
  if (!identical(unname(tools::md5sum(inputs)), unname(input_md5))) {
    stop("Inputs failed the official GENCODE v50 MD5 checks.", call. = FALSE)
  }
  if (file.exists(output)) {
    stop("Output already exists: ", output, call. = FALSE)
  }
  dependencies <- c(
    "BiocManager", "Biostrings", "GenomeInfoDb", "GenomicFeatures",
    "GenomicRanges", "IRanges", "Rsamtools", "R.utils", "rtracklayer",
    "S4Vectors", "txdbmaker"
  )
  versions <- vapply(
    dependencies, function(pkg) as.character(utils::packageVersion(pkg)),
    character(1)
  )

  dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile(".gencode-v50-", tmpdir = dirname(output))
  if (!dir.create(stage)) {
    stop("Cannot create staging directory.", call. = FALSE)
  }
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  bundle <- file.path(stage, "bundle")
  dir.create(bundle)

  message("Indexing the pinned GRCh38 reference.")
  fasta <- file.path(stage, "genome.fa")
  R.utils::gunzip(fasta_path, destname = fasta, remove = FALSE)
  Rsamtools::indexFa(fasta)
  reference <- Rsamtools::FaFile(fasta)
  reference_index <- Rsamtools::scanFaIndex(reference)
  reference_names <- as.character(GenomicRanges::seqnames(reference_index))
  reference_lengths <- GenomicRanges::width(reference_index)
  reference_lengths <- reference_lengths[match(chromosomes, reference_names)]
  stopifnot(!anyNA(reference_lengths))
  genome_info <- GenomeInfoDb::Seqinfo(
    chromosomes,
    seqlengths = reference_lengths,
    isCircular = chromosomes == "chrM", genome = "GRCh38"
  )
  ncbi_names <- sub("^chr", "", chromosomes)
  ncbi_names[ncbi_names == "M"] <- "MT"
  ncbi_info <- GenomeInfoDb::renameSeqlevels(genome_info, ncbi_names)

  message("Importing gene models and applying the v43 selection rules.")
  gtf <- rtracklayer::import(gtf_path, format = "gtf")
  gtf <- GenomeInfoDb::keepSeqlevels(gtf, chromosomes, pruning.mode = "coarse")
  GenomeInfoDb::seqinfo(gtf) <- genome_info[GenomeInfoDb::seqlevels(gtf)]
  # TxDb uses CDS phase and merges stop codons by their coordinates.
  gtf$phase[gtf$type == "stop_codon"] <- NA_integer_
  txdb <- txdbmaker::makeTxDbFromGRanges(
    gtf,
    drop.stop.codons = FALSE, metadata = data.frame(
      name = "Data source", value = "GENCODE v50 comprehensive CHR"
    )
  )
  txs <- gtf[gtf$type == "transcript"]
  names(txs) <- txs$transcript_id
  stopifnot(!anyNA(names(txs)), !anyDuplicated(names(txs)))
  coding <- GenomicFeatures::cdsBy(txdb, by = "tx", use.names = TRUE)
  full_exons <- GenomicFeatures::exonsBy(txdb, by = "tx", use.names = TRUE)
  stopifnot(
    !anyNA(names(coding)), !anyDuplicated(names(coding)),
    !anyDuplicated(names(full_exons)), all(names(coding) %in% names(txs))
  )
  widths <- vapply(GenomicRanges::width(coding), sum, integer(1))
  in_frame <- widths %% 3L == 0L
  long_enough <- widths >= 9L
  protein_coding_gene <- txs[names(coding)]$gene_type %in% "protein_coding"
  keep_cds <- in_frame & long_enough & protein_coding_gene
  selected <- sort(names(coding)[keep_cds], method = "radix")
  stopifnot(length(selected) > 0L, all(selected %in% names(full_exons)))
  coding <- coding[selected]
  full_exons <- full_exons[selected]
  txs <- txs[selected]
  keep <- c(
    "source", "transcript_id", "transcript_type", "transcript_support_level",
    "gene_id", "gene_type", "gene_name", "protein_id", "ccdsid"
  )
  txs <- txs[, intersect(keep, colnames(S4Vectors::mcols(txs)))]
  if (is.null(txs$transcript_support_level)) {
    txs$transcript_support_level <- rep(NA_integer_, length(txs))
  } else {
    txs$transcript_support_level <- match(
      sub(" .*", "", txs$transcript_support_level), as.character(1:5)
    )
  }
  # rtracklayer retains only one value for repeated GTF tag attributes.
  txs$tag <- transcript_tags(gtf_path, selected)
  txs$is_canonical <- vapply(as.list(txs$tag), function(tags) {
    "Ensembl_canonical" %in% tags
  }, logical(1))
  stopifnot(length(txs$is_canonical) == length(txs), any(txs$is_canonical))
  txs$num_exons <- unname(S4Vectors::elementNROWS(full_exons))

  message("Extracting CDS sequences and constructing masks.")
  query <- unlist(coding, use.names = FALSE)
  minus <- as.character(GenomicRanges::strand(query)) == "-"
  GenomicRanges::strand(query) <- "*"
  seqs <- Rsamtools::scanFa(reference, param = query)
  seqs[minus] <- Biostrings::reverseComplement(seqs[minus])
  by_tx <- split(seqs, rep(seq_along(coding), S4Vectors::elementNROWS(coding)))
  cds <- lapply(by_tx, unlist)
  names(cds) <- selected
  stopifnot(identical(unname(lengths(cds)), unname(widths[selected])))

  to_ncbi <- function(x) {
    names_to_replace <- GenomeInfoDb::seqlevels(x)
    target_names <- ncbi_names[match(names_to_replace, chromosomes)]
    GenomeInfoDb::renameSeqlevels(x, target_names)
  }
  coding <- to_ncbi(coding)
  full_exons <- to_ncbi(full_exons)
  txs <- to_ncbi(txs)
  GenomeInfoDb::seqinfo(txs) <- ncbi_info[GenomeInfoDb::seqlevels(txs)]
  exons <- unlist(full_exons)
  splice_start <- GenomicRanges::resize(
    GenomicRanges::resize(exons, width = 3L, fix = "start"),
    width = 11L, fix = "end"
  )
  splice_end <- GenomicRanges::resize(
    GenomicRanges::resize(exons, width = 3L, fix = "end"),
    width = 11L, fix = "start"
  )
  coding_mask <- transcript_mask(unlist(coding))
  splice_mask <- transcript_mask(c(splice_start, splice_end))

  genome_objects <- list(
    TxDb = txdb, transcripts = txs, coding_exons = coding,
    coding_mask = coding_mask, splice_mask = splice_mask
  )
  for (name in names(genome_objects)) {
    genome <- unique(GenomeInfoDb::genome(genome_objects[[name]]))
    if (!identical(unname(genome), "GRCh38")) {
      stop("Expected GRCh38 sequence labels on ", name, call. = FALSE)
    }
  }

  message("Building the stop-making SNV index.")
  stop_by_tx <- lapply(seq_along(selected), function(i) {
    if (i %% 10000L == 0L) message(i, " / ", length(selected), " transcripts")
    stop_keys(cds[[i]], coding[[i]])
  })
  stopifnot(sum(lengths(stop_by_tx)) > 0L)
  keys <- unlist(stop_by_tx, use.names = FALSE)
  key_map <- split(
    rep(selected, lengths(stop_by_tx)),
    factor(keys, levels = sort(unique(keys), method = "radix"))
  )
  snv_index <- list(
    keys = names(key_map),
    values = vapply(
      key_map, function(ids) paste(unique(ids), collapse = "|"),
      character(1),
      USE.NAMES = FALSE
    )
  )
  key_count <- length(snv_index$keys)
  sample_index <- unique(round(seq(1L, key_count, length.out = 1000L)))
  sample_keys <- do.call(rbind, strsplit(snv_index$keys[sample_index], "[:|]"))
  sample_ranges <- GenomicRanges::GRanges(
    chromosomes[match(sample_keys[, 1L], ncbi_names)],
    IRanges::IRanges(as.integer(sample_keys[, 2L]), width = 1L)
  )
  sample_reference <- unname(as.character(
    Rsamtools::scanFa(reference, sample_ranges)
  ))
  stopifnot(
    length(sample_reference) == nrow(sample_keys), !anyNA(sample_reference)
  )
  mismatch <- which(sample_reference != sample_keys[, 3L])
  if (length(mismatch)) {
    first <- mismatch[[1L]]
    stop(
      "SNV reference mismatch for ", snv_index$keys[sample_index[first]],
      ": FASTA has ", sample_reference[first],
      call. = FALSE
    )
  }

  single_exon <- selected[txs$num_exons == 1L]
  artifacts <- list(
    gr_gencode_v50_txs = txs,
    env_gencode_v50_exns_byTx = list2env(as.list(coding), parent = emptyenv()),
    env_gencode_v50_seqs_byTx = list2env(cds, parent = emptyenv()),
    env_gencode_v50_set = list2env(
      setNames(rep(list(TRUE), length(single_exon)), single_exon),
      parent = emptyenv()
    ),
    `gr_gencode_v50_txs-mask` = coding_mask,
    `gr_gencode_v50_spl-mask` = splice_mask,
    `tri-keys_gencode_v50_all-stop-making-snvs` = snv_index$keys,
    `tri-vals_gencode_v50_all-stop-making-snvs` = snv_index$values
  )
  for (name in names(artifacts)) {
    compression <- if (name == "env_gencode_v50_seqs_byTx") "xz" else "gzip"
    saveRDS(
      artifacts[[name]], file.path(bundle, paste0(name, ".rds")),
      compress = compression
    )
  }

  provenance <- c(
    "GENCODE: 50", "Assembly: GRCh38.p14", "Ensembl: 116",
    paste("Chromosomes:", paste(chromosomes, collapse = ",")),
    paste("Input:", source_url, unname(input_md5)),
    paste("R:", getRversion()), paste("Bioconductor:", BiocManager::version()),
    paste(names(versions), versions, sep = ": "),
    paste("Transcripts with CDS:", length(widths)),
    paste("Excluded for CDS length modulo three:", sum(!in_frame)),
    paste(
      "Excluded for short CDS after frame check:",
      sum(in_frame & !long_enough)
    ),
    paste(
      "Excluded for gene biotype after CDS checks:",
      sum(in_frame & long_enough & !protein_coding_gene)
    ),
    paste("Transcripts retained:", length(selected)),
    paste("Stop-making SNV keys:", length(snv_index$keys))
  )
  writeLines(provenance, file.path(bundle, "provenance.txt"))
  artifact_hashes <- tools::md5sum(list.files(bundle, full.names = TRUE))
  writeLines(
    paste(unname(artifact_hashes), basename(names(artifact_hashes))),
    file.path(bundle, "MD5SUMS")
  )
  if (file.exists(output) || !file.rename(bundle, output)) {
    stop("Could not publish generated data to ", output, call. = FALSE)
  }
  message("Wrote GENCODE v50 data to ", output)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 2L) {
    stop(
      "Usage: Rscript data-raw/build.R GENCODE_GTF.gz GRCH38_FASTA.gz",
      call. = FALSE
    )
  }
  script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
  package_root <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
  output <- file.path(package_root, "inst", "extdata")
  build_gencode(args[[1L]], args[[2L]], output)
}
