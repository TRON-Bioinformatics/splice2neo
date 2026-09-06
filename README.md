<!-- README.md is generated from README.Rmd. Please edit that file -->

# splice2neo

<!-- badges: start -->

[![R-CMD-check](https://github.com/TRON-Bioinformatics/splice2neo/workflows/R-CMD-check/badge.svg)](https://github.com/TRON-Bioinformatics/splice2neo/actions)
[![Codecov test coverage](https://codecov.io/gh/TRON-Bioinformatics/splice2neo/branch/master/graph/badge.svg)](https://codecov.io/gh/TRON-Bioinformatics/splice2neo?branch=master)
[![](https://img.shields.io/github/v/release/TRON-Bioinformatics/splice2neo)](https://github.com/TRON-Bioinformatics/splice2neo/releases)
[![](https://img.shields.io/github/last-commit/TRON-Bioinformatics/splice2neo.svg)](https://github.com/TRON-Bioinformatics/splice2neo/commits/dev)

<!-- badges: end -->

- Documentation: <https://tron-bioinformatics.github.io/splice2neo/>
- Publication: Lang et al. (2024)
  [Prediction of tumor-specific splicing from somatic mutations as a source of neoantigen candidates](https://doi.org/10.1093/bioadv/vbae080)

## Overview

This package provides functions for the analysis of splice junctions and their
association with somatic mutations. It integrates the output of several tools
that predict splicing effects from mutations or detect expressed splice
junctions from RNA-seq data into a standardized splice junction format based on
genomic coordinates. Users can filter detected splice junctions against
canonical splice junctions and annotate them with affected transcript sequences,
CDS, and resulting peptide sequences. Splice2neo supports splice events from
alternative 3’/5’ splice sites, exons skipping, intron retentions, exitrons, and
mutually exclusive exons. Integrating splice2neo functions and detection rules
based on splice effect scores and RNA-seq support facilitates the identification
of mutation-associated splice junctions that are tumor-specific and can encode
neoantigen candidates.

Currently, splice2neo supports the output data from the following tools:

- Mutation effect prediction tools:
  - [SpliceAI](https://github.com/Illumina/SpliceAI)
  - [CI-SpliceAI](https://github.com/YStrauch/CI-SpliceAI__Annotation)
  - [MMsplice](https://github.com/gagneurlab/MMSplice_MTSplice)
  - [Pangolin](https://github.com/tkzeng/Pangolin)
- RNA-seq-based splice junction detection tools:
  - [LeafCutter](https://github.com/davidaknowles/leafcutter)
  - [RegTools](https://github.com/griffithlab/regtools)
  - [SplAdder](https://github.com/ratschlab/spladder)
  - [IRfinder](https://github.com/RitchieLabIGH/IRFinder)
  - [SUPPA2](https://github.com/comprna/SUPPA)
  - [STAR](https://github.com/alexdobin/STAR)
  - [StringTie](https://github.com/gpertea/stringtie)

For a more detailed description and a full example workflow see the
[vignette](https://tron-bioinformatics.github.io/splice2neo/articles/splice2neo_workflow.html)

## Installation

The R package splice2neo is not yet on [CRAN](https://CRAN.R-project.org) or
[Bioconductor](https://www.bioconductor.org/). Therefore, you need to install
splice2neo from [github](https://github.com/TRON-Bioinformatics/splice2neo).
Since it uses non-standard dependencies, we recommend
[`pak`](https://pak.r-lib.org/) to install this package and its dependencies:

```r
if (!requireNamespace("pak", quietly = TRUE)) {
  install.packages("pak")
}

pak::pak("TRON-Bioinformatics/splice2neo")
```

During the install, `pak` will also tell you if you are missing system packages.
However, to ensure a known-good software environment is used, we provide
[Pixi](https://pixi.prefix.dev) infrastructure where all system packages and
their versions needed to install `splice2neo` are recorded. Further, we provide
[`renv`](https://rstudio.github.io/renv/) infrastructure to install exactly the
same `R` packages as were used during development.

> Note to packagers: While the liftOver package is listed as a `Suggests`
> package, it is not strictly required and the package can be built and used
> without it.

### Docker image

We provide a [Docker](https://www.docker.com/) image that contains all software
pre-installed for running the splice2neo analysis. Find it at our container
[registry](https://github.com/TRON-Bioinformatics/splice2neo/pkgs/container/splice2neo).

Install it with:

```
# Adjust as needed.
tag="v0.6.14"

docker pull "ghcr.io/tron-bioinformatics/splice2neo:${tag}"
```

However, [apptainer](https://apptainer.org/) is our preferred method for running
splice2neo as it allows unprivileged users to run the application in a
container. The image can also be converted to the apptainer format, so this will
work too:

```
apptainer pull splice2neo.sif "docker://ghcr.io/tron-bioinformatics/splice2neo:${tag}"
```

## Example usage

This is a basic example of how to use some functions.

```r
library(splice2neo)

# load human genome reference sequence
requireNamespace("BSgenome.Hsapiens.UCSC.hg19", quietly = TRUE)
#> Warning: replacing previous import 'S4Arrays::makeNindexFromArrayViewport' by
#> 'DelayedArray::makeNindexFromArrayViewport' when loading 'SummarizedExperiment'
bsg <- BSgenome.Hsapiens.UCSC.hg19::BSgenome.Hsapiens.UCSC.hg19
```

### 1 Example data

We start with some example splice junctions provided with the package.

```r
junc_df <- dplyr::tibble(
  junc_id = toy_junc_id[c(1, 6, 10)]
)

junc_df
#> # A tibble: 3 x 1
#>   junc_id                   
#>   <chr>                     
#> 1 chr2:152389996-152392205:-
#> 2 chr2:179415981-179416357:-
#> 3 chr2:179446225-179446226:-
```

### 2 Add transcripts

Next, we find the transcripts which are in the same genomic region as the splice
junction and that may be affected by the junction.

```r
junc_df %>%
  add_tx(toy_transcripts)
#> # A tibble: 21 x 3
#>    junc_id                    tx_id           tx_lst      
#>    <chr>                      <chr>           <named list>
#>  1 chr2:152389996-152392205:- ENST00000409198 <GRanges>   
#>  2 chr2:152389996-152392205:- ENST00000172853 <GRanges>   
#>  3 chr2:152389996-152392205:- ENST00000397345 <GRanges>   
#>  4 chr2:152389996-152392205:- ENST00000427231 <GRanges>   
#>  5 chr2:152389996-152392205:- ENST00000618972 <GRanges>   
#>  6 chr2:152389996-152392205:- ENST00000413693 <GRanges>   
#>  7 chr2:152389996-152392205:- ENST00000603639 <GRanges>   
#>  8 chr2:152389996-152392205:- ENST00000604864 <GRanges>   
#>  9 chr2:152389996-152392205:- ENST00000420924 <GRanges>   
#> 10 chr2:179415981-179416357:- ENST00000342992 <GRanges>   
#> # i 11 more rows
```

### 3 Modify transcripts with junctions

We modify the canonical transcripts by introducing the splice junctions. Then we
add the transcript sequence in a fixed-sized window around the junction
positions, the context sequence.

```r
toy_junc_df
#> # A tibble: 17 x 2
#>    junc_id                    tx_id          
#>    <chr>                      <chr>          
#>  1 chr2:152389996-152392205:- ENST00000409198
#>  2 chr2:152389996-152390729:- ENST00000409198
#>  3 chr2:152389955-152389956:- ENST00000397345
#>  4 chr2:152388410-152392205:- ENST00000409198
#>  5 chr2:152388410-152390729:- ENST00000409198
#>  6 chr2:179415981-179416357:- ENST00000342992
#>  7 chr2:179415987-179415988:- ENST00000342992
#>  8 chr2:179415000-179416357:- ENST00000342992
#>  9 chr2:179445336-179446207:- ENST00000342992
#> 10 chr2:179446225-179446226:- ENST00000342992
#> 11 chr2:179445336-179446633:- ENST00000342992
#> 12 chr2:179642044-179642187:- ENST00000342992
#> 13 chr2:179642146-179642147:- ENST00000342992
#> 14 chr2:179642044-179642431:- ENST00000342992
#> 15 chr2:152226533-152226534:+ ENST00000460812
#> 16 chr2:152222731-152222732:+ ENST00000460812
#> 17 chr2:152388410-152388411:- ENST00000397345


toy_junc_df %>%
  add_context_seq(transcripts = toy_transcripts, size = 400, bsg = bsg)
#> # A tibble: 17 x 8
#>    junc_id      tx_id tx_mod_id junc_pos_tx cts_seq cts_junc_pos cts_size cts_id
#>    <chr>        <chr> <chr>           <int> <chr>   <chr>           <int> <chr> 
#>  1 chr2:152389~ ENST~ ENST0000~       16412 AAGAAG~ 200               400 a5a43~
#>  2 chr2:152389~ ENST~ ENST0000~       16517 AAGAAG~ 200               400 67457~
#>  3 chr2:152389~ ENST~ ENST0000~       21620 AAGAAG~ 0,200,1745,~     1945 ab0cf~
#>  4 chr2:152388~ ENST~ ENST0000~       16412 AAGAAG~ 200               400 37521~
#>  5 chr2:152388~ ENST~ ENST0000~       16517 AAGAAG~ 200               400 cb77f~
#>  6 chr2:179415~ ENST~ ENST0000~       83789 TGGATT~ 200               400 84fa9~
#>  7 chr2:179415~ ENST~ ENST0000~       84158 TGGATT~ 0,200,569,7~      769 58823~
#>  8 chr2:179415~ ENST~ ENST0000~       83789 TGGATT~ 200               400 5e48f~
#>  9 chr2:179445~ ENST~ ENST0000~       59307 CGGGCT~ 200               400 4a81c~
#> 10 chr2:179446~ ENST~ ENST0000~       59288 TTATCT~ 0,200,1089,~     1289 90895~
#> 11 chr2:179445~ ENST~ ENST0000~       58982 TGGCTA~ 200               400 29cdb~
#> 12 chr2:179642~ ENST~ ENST0000~        4828 TAGAAG~ 200               400 aaafd~
#> 13 chr2:179642~ ENST~ ENST0000~        4868 TAGACC~ 0,200,302,5~      502 35894~
#> 14 chr2:179642~ ENST~ ENST0000~        4703 GTCTCC~ 200               400 907ed~
#> 15 chr2:152226~ ENST~ ENST0000~        3878 AAAACT~ 0,76,3878,4~     4078 a4c58~
#> 16 chr2:152222~ ENST~ ENST0000~          76 AAAACT~ 0,76,3878,4~     4078 a4c58~
#> 17 chr2:152388~ ENST~ ENST0000~       23165 AAGAAG~ 0,200,1745,~     1945 ab0cf~
```

### 4 Annotate peptide sequence

Here, we use the splice junctions to modify the coding sequences (CDS) of the
reference transcripts. The resulting CDS sequences are translated into protein
sequence and further annotated with the peptide around the junction, the
relative position of the splice junction in the peptide, and the location of the
junction in an open reading frame (ORF).

```r
toy_junc_df %>%
  # add peptide sequence
  add_peptide(cds = toy_cds, flanking_size = 13, bsg = bsg) %>%
  # select subset of columns
  dplyr::select(junc_id, peptide_context, junc_in_orf, cds_description)
#> # A tibble: 17 x 4
#>    junc_id                    peptide_context        junc_in_orf cds_description
#>    <chr>                      <chr>                  <lgl>       <chr>          
#>  1 chr2:152389996-152392205:- NRHFKYATQLMNEIC        TRUE        mutated cds    
#>  2 chr2:152389996-152390729:- HLLAKTAGDQISQIC        TRUE        mutated cds    
#>  3 chr2:152389955-152389956:- MLTALYNSHMWSQVMSDGM    TRUE        mutated cds    
#>  4 chr2:152388410-152392205:- NRHFKYATQLMNEIKYRKNYE~ TRUE        mutated cds    
#>  5 chr2:152388410-152390729:- <NA>                   TRUE        wt cds         
#>  6 chr2:179415981-179416357:- SDPSKFTLAVSPVAGTPDYID~ TRUE        mutated cds    
#>  7 chr2:179415987-179415988:- SDPSKFTLAVSPVGK        TRUE        mutated cds    
#>  8 chr2:179415000-179416357:- SDPSKFTLAVSPVVPPIVEFG~ TRUE        mutated cds    
#>  9 chr2:179445336-179446207:- SDVPDKHYPKDILSKYYQGDST TRUE        mutated cds    
#> 10 chr2:179446225-179446226:- SDVPDKHYPKDILSKYYQGEY~ TRUE        mutated cds    
#> 11 chr2:179445336-179446633:- SDASKAAYARDPQFPPEGELD~ TRUE        mutated cds    
#> 12 chr2:179642044-179642187:- SDSGEWTVVAQNRLWNIR     TRUE        mutated cds    
#> 13 chr2:179642146-179642147:- AGRSSISVILTVEGKMR      TRUE        mutated cds    
#> 14 chr2:179642044-179642431:- VGRPMPETFWFHDAVEHQVKP~ TRUE        mutated cds    
#> 15 chr2:152226533-152226534:+ <NA>                   NA          no wt cds      
#> 16 chr2:152222731-152222732:+ <NA>                   NA          no wt cds      
#> 17 chr2:152388410-152388411:- MLTALYNSHMWSQVMSDGM    TRUE        mutated cds
```

## Development

### Pixi

For dev tasks, we use Pixi as well. Use the following command to get an R shell
in the environment:

```sh
# radian shell.
pixi run dev-interactive

# Plain R shell.
pixi run -e dev R
```

From there, follow the general R package
[development guidelines](https://r-pkgs.org/).

Run tests as follows:

```sh
pixi run test
```

Update the docs like this:

```sh
pixi run document
```

Re-install and lock R packages:

```sh
pixi run lock-r
```

To do a full build to a tarball with a check, i.e., both `R CMD build` and
`R CMD check`, do this:

```sh
pixi run build-check
```

> Note: Due to how unwieldy the texlive-core package is, the building of the
> manual, for which it is required, is skipped here. That will need to happen
> during CI tasks.

### Container details

#### Building the image

We use podman to build and manage our Docker images. Podman is API compatible
with Docker and provides unprivileged execution of images.

See our build script for how to build the image locally. Or just run it via

```
./build_docker.sh
```

#### Apptainer

For simplicity, we currently only use a Docker build process and expect users to
use apptainer to convert the build Docker image to an apptainer image (e.g.,
using a combination of `docker image save`/`podman save` and `apptainer build`).

To run the analysis, bind your input directory into the container. The container
ships the HG19 version of BSgenome.

Also note that you’ll need to always use `apptainer run` for invocations if you
intend to have the software environment provided by Pixi loaded automatically.
This happens via the entrypoint running each command through the
`/pixi-shell-hook-default.sh` script, which is not used with other `apptainer`
commands. You’ll need to run commands through it manually in those cases.

#### Script usage

```
apptainer run -e -B `pwd` -B /path/to/your/inputs splice2neo.sif Rscript splice2neo.R
```

#### Interactive usage

```
apptainer run -B `pwd` -B /path/to/your/inputs splice2neo.sif bash
```

Within the container you can now open a R session and execute the commands.

## Issues

Please report issues here:
<https://github.com/TRON-Bioinformatics/splice2neo/issues>

## Reference

Lang F, Sorn P, Suchan M, Henrich A, Albrecht C, Köhl N, Beicht A,
Riesgo-Ferreiro P, Holtsträter C, Schrörs B, Weber D, Löwer M, Sahin U,
Ibn-Salem J. **Prediction of tumor-specific splicing from somatic mutations as a
source of neoantigen candidates**. *Bioinform Adv.* 2024 May 29;4(1):vbae080.
doi: [10.1093/bioadv/vbae080](https://doi.org/10.1093/bioadv/vbae080). PMID:
38863673; PMCID: PMC11165244.
