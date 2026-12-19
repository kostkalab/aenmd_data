## aenmd_data

### Data packages for the `aenmd` R package

- [Introduction](#introduction)
- [Installation](#installation)
- [Annotating GRCh38 variants with GENCODE v50](#annotating-grch38-variants-with-gencode-v50)
- [Annotating mouse variants with GENCODE M39](#annotating-mouse-variants-with-gencode-m39)
- [Using the GENCODE M33 mouse annotation](#using-the-gencode-m33-mouse-annotation)
- [Building the GENCODE v50 provider](#building-the-gencode-v50-provider)
- [Example](#annotating-variants-from-grch37-or-grch38-assemblies)
- [Additional information](#additional-information)

#### Introduction

This repository contains R data packages for `aenmd`, which predicts escape from nonsense-mediated decay (NMD) for variants that introduce premature stop codons. The packages provide transcript annotations for human GRCh37 and GRCh38 and mouse GRCm39.

Human annotation packages:

- `aenmd.data.ensdb.v105` High-confidence transcript set based on Ensembl version 105. High-confidence means protein-coding transcripts with transcript support level 1 (or single exon transcripts).

- `aenmd.data.gencode.v50` Human GRCh38 annotations from [GENCODE release 50](https://www.gencodegenes.org/human/release_50.html).

- `aenmd.data.gencode.v43` Protein-coding transcripts from [GENCODE version 43](https://www.gencodegenes.org/human/release_43.html).

- `aenmd.data.gencode.v43.grch37` Protein-coding transcripts from [GENCODE version 43, mapped to GRCh37](https://www.gencodegenes.org/human/release_43lift37.html).

#### Installation

Install packages by selecting the appropriate subdirectory from this `aenmd_data` repository.

```R
#- need the remotes package
if(!require(remotes)){
    install.packages("remotes")
}

#- install ENSEMBL v105 transcripts on GRCh38
remotes::install_github(repo = "kostkalab/aenmd_data",
                          subdir = "aenmd.data.ensdb.v105")

#- install GENCODE v50 transcripts on GRCh38
remotes::install_github(
    repo = "kostkalab/aenmd_data",
    subdir = "aenmd.data.gencode.v50"
)

#- install GENCODE v43 transcripts on GRCh38
remotes::install_github(repo = "kostkalab/aenmd_data",
                          subdir = 'aenmd.data.gencode.v43')

#- install GENCODE v43 transcripts on GRCh37
remotes::install_github(repo = "kostkalab/aenmd_data",
                          subdir = 'aenmd.data.gencode.v43.grch37')

```

#### Annotating GRCh38 variants with GENCODE v50

With aenmd 0.4.0 and the v50 provider installed, select the provider and run
the bundled ClinVar GRCh38 sample.

```R
library(aenmd)
ad_swap_annotation("aenmd.data.gencode.v50")

vcf <- system.file(
    "extdata", "clinvar_20221211_noinfo_sample1k.vcf.gz", package = "aenmd"
)
variants <- aenmd:::parse_vcf_vcfR(vcf, verbose = FALSE)$vcf_rng
filtered <- process_variants(variants, verbose = FALSE)
annotations <- annotate_nmd(filtered, rettype = "gr")

length(filtered)     # 91 retained variants
length(annotations)  # 1,467 variant–transcript pairs
```

#### Annotating mouse variants with GENCODE M39

Install the [GENCODE M39](https://www.gencodegenes.org/mouse/release_M39.html)
provider and select it with aenmd 0.4.0. Use a VCF on the mouse GRCm39
assembly.

```R
remotes::install_github(
    repo = "kostkalab/aenmd_data",
    subdir = "aenmd.data.gencode.m39"
)

library(aenmd)
ad_swap_annotation("aenmd.data.gencode.m39")
ad_get_genome()  # "GRCm39"

variants <- aenmd:::parse_vcf_vcfR("mouse-grcm39.vcf.gz")$vcf_rng
filtered <- process_variants(variants)
annotations <- annotate_nmd(filtered, rettype = "gr")
```

To regenerate the M39 bundle, use the pinned R and Bioconductor environment
described under [Building the GENCODE v50 provider](#building-the-gencode-v50-provider).
Run that environment setup from `aenmd.data.gencode.m39`, which has its own
copy of the build environment files. Download the comprehensive CHR GTF and
primary assembly FASTA from the [GENCODE M39 release](https://www.gencodegenes.org/mouse/release_M39.html).

From `aenmd.data.gencode.m39`, create a build copy whose `inst/extdata`
directory is still absent. The builder creates that directory after verifying
its inputs and generating the bundle.

```sh
build_dir=$(mktemp -d /path/to/scratch/m39-build.XXXXXX)
cp -R .Rbuildignore DESCRIPTION LICENSE NAMESPACE R man data-raw "$build_dir/"
mamba run -p "$build_env" Rscript --vanilla "$build_dir/data-raw/build.R" \
    /path/to/gencode.vM39.annotation.gtf.gz \
    /path/to/GRCm39.primary_assembly.genome.fa.gz
(cd "$build_dir" && mamba run -p "$build_env" R --vanilla CMD build .)
```

#### Using the GENCODE M33 mouse annotation

Select `aenmd.data.gencode.m33.grcm39` to reproduce an analysis on GENCODE
M33 models with GRCm39 variants. Use package version 0.0.4 or later, which
provides a mouse stop-gain SNV index.

```r
remotes::install_github(
    "kostkalab/aenmd_data",
    subdir = "aenmd.data.gencode.m33.grcm39"
)
aenmd::ad_swap_annotation("aenmd.data.gencode.m33.grcm39")
```

To regenerate the SNV index, run this command from the M33 package directory
using the pinned build environment described above for M39. Use the GRCm39
primary assembly FASTA from the GENCODE M39 download. The script verifies the
FASTA and uses the original M33 transcript sequences and coding coordinates
from `inst/extdata`.

```sh
mamba run -p "$build_env" Rscript --vanilla data-raw/build-snv-index.R \
    inst/extdata /path/to/GRCm39.primary_assembly.genome.fa.gz /path/to/m33-snv-index
```

#### Building the GENCODE v50 provider

To regenerate the provider's bundled data, use the comprehensive
reference-chromosome GTF and primary assembly FASTA from
[GENCODE v50](https://www.gencodegenes.org/human/release_50.html).

From the package directory, create the Linux x86-64 build environment with
the pinned Conda package list and install the Bioconductor 3.24 dependencies.
Choose an environment prefix outside the package directory.

```sh
build_env=/path/to/gencode50-bioc324
mamba create -p "$build_env" --file data-raw/conda-linux-64.txt
unset R_LIBS R_LIBS_SITE
export R_LIBS_USER="$build_env/lib/R/library"
mamba run -p "$build_env" Rscript --vanilla data-raw/install-dependencies.R
```

In the same shell, pass the two original compressed files.

```sh
mamba run -p "$build_env" Rscript --vanilla data-raw/build.R \
    /path/to/gencode.v50.annotation.gtf.gz \
    /path/to/GRCh38.primary_assembly.genome.fa.gz
mamba run -p "$build_env" R --vanilla CMD build .
```

The build verifies the official input checksums, stages the uncompressed
reference and generated artifacts, and publishes the bundle to
`inst/extdata/` after generation succeeds. The bundle records input URLs,
tool versions, transcript selection counts, and file checksums. Allow disk
space for the uncompressed reference and memory for the genome-wide
stop-making SNV index. Data filenames follow the v43 layout. The CDS
sequence environment uses XZ compression.

Transcript selection follows the v43 rules. Canonical status comes from
the v50 GTF's `Ensembl_canonical` tag.

#### Annotating variants from GRCh37 or GRCh38 assemblies

```R
library(aenmd)

#- load variants (two assemblies)
vars_grch38 <- system.file('extdata/clinvar_20221211_noinfo_sample1k.vcf.gz', package = 'aenmd') |> 
               aenmd:::parse_vcf_vcfR()

vars_grch37 <- system.file('extdata/clinvar_grch37_20221211_noinfo_sample1k.vcf.gz', package = 'aenmd') |> 
               aenmd:::parse_vcf_vcfR()

#- ANALYZE GRCH38 VARIANTS
#-------------------------

#- per default we have
ad_get_packagename()
#[1] "aenmd.data.ensdb.v105"
ad_get_genome()
#[1] "GRCh38"

vars_rng_38 <- process_variants(vars_grch38$vcf_rng)
res_38      <- annotate_nmd(vars_rng_38)

#- ANALYZE GRCH37 VARIANTS
#-------------------------

#- change to a GRCh37 annotation package
ad_swap_annotation('aenmd.data.gencode.v43.grch37')

ad_get_packagename()
#[[1] "aenmd.data.gencode.v43.grch37"
ad_get_genome()
#[1] "GRCh37"

#- process variants
vars_rng_37 <- process_variants(vars_grch37$vcf_rng)

#- filter out out variants where we don't know the alternative 100%
n_N         <- Biostrings::alphabetFrequency(vars_rng_37$alt) [,-(1:4)] |> rowSums()
ind_out     <- which(n_N > 0)
vars_rng_37 <- vars_rng_37[-ind_out]

#- finally, annotate on GRCH37
res_37  <- annotate_nmd(vars_rng_37)

```

#### Additional information

Each annotation package provide transcript information, which in turn is available via the `aenmd` package to the user. Typically the functions below are used by `aenmd` internally, but users can use them to get information about `aenmd`s transcript set, and about PTC-generating SNVs. 
Below, transcripts  are identified by their GENCODE/ENSEMBL transcript ID, e.g. `txname <- ENSG00000187634.13`; SNVs are identified by their location and alleles, e.g. `snvname <- 10:000047074|C|A`. 

*Information about transcripts:*

* *Transcripts in transcript set.* `ad_get_txs()` List of transcripts in transcript set.
* *Transcript coding exons.* `ad_get_exns_by_tx(txname)` Coding exons for a ranscript.
* *Transcript coding sequence.* `ad_get_cds_by_tx(txname)` Coding (reference) sequence for a transcript. 
* *Transcript mask.* `ad_get_txs_mask()` Reduced genomic ranges for coding sequence considered in that package.
* *Single exon transcripts.* `ad_is_single_exn_tx(txname)` Query whether a transcript only has a single exon.
* *Splice regions.* `ad_get_splice_mask()` Reduced genomic ranges for for splice regions.

*Information about PTC-generating SNVs:*

* *PTC-generating SNVs.* `ad_is_ptc_snv(snvname)` Does a SNV generate a PTC in a transcript? 




