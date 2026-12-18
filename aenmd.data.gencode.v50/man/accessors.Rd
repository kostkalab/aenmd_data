\name{aenmd-data-accessors}
\alias{ad_get_cds_by_tx}
\alias{ad_get_exns_by_tx}
\alias{ad_get_genome}
\alias{ad_get_spl_mask}
\alias{ad_get_txs}
\alias{ad_get_txs_mask}
\alias{ad_is_ptc_snv}
\alias{ad_is_single_exn_tx}
\title{Access human GENCODE v50 annotations for aenmd}
\description{Query transcript annotations and stop-making SNVs on GRCh38.}
\usage{
ad_get_genome(details = FALSE)
ad_get_txs()
ad_get_txs_mask()
ad_get_spl_mask()
ad_get_exns_by_tx(txname)
ad_get_cds_by_tx(txname)
ad_is_single_exn_tx(txname)
ad_is_ptc_snv(keys, txname = NULL)
}
\arguments{
  \item{details}{Logical flag requesting sequence information.}
  \item{txname}{A versioned GENCODE transcript identifier. A null value for
    \code{ad_is_ptc_snv} queries all transcripts.}
  \item{keys}{SNV keys in the format \code{chrom:start|ref|alt}, with a
    nine-digit padded position and NCBI chromosome names.}
}
\value{
  The genome name or its sequence information, transcript or mask ranges,
  transcript coding exon ranges in 5' to 3' order, a coding DNA sequence,
  or logical values for transcript and SNV queries, respectively.
}
