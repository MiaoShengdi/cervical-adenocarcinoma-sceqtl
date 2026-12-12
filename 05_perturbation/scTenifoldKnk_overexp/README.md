# scTenifoldKnk overexpression build

This folder distributes a **modified copy of `scTenifoldKnk` 1.0.3** used for
the network-level overexpression experiments in the cervical adenocarcinoma
study.

## What changed

The upstream package supports only virtual knockout: after the consensus
network is transposed so that rows are outgoing regulatory edges, the target
row is set to zero. This build adds an optional `ifko = "over"` mode, which
multiplies the same row by `expfold`:

```r
WT <- t(WT)
KO <- WT
if (ifko == "KO") {
  KO[gKO, ] <- 0                    # released knockout behaviour
}
if (ifko == "over") {
  KO[gKO, ] <- KO[gKO, ] * expfold  # added overexpression behaviour
}
```

Nothing else in the method changed. The input expression matrix and the target
gene's expression values are untouched; tensor decomposition,
`strictDirection`, manifold alignment and `dRegulation` are unchanged. Console
messages were neutralised (promotional strings removed), which has no effect on
the computation.

`expfold = 3` was used for the CMTM8 unit in the paper; the function keeps
`expfold = 100` as its package default only because that was the default in the
patched build. Call `expfold = 3` explicitly to reproduce the manuscript.

## Install

```r
remotes::install_local(
  "scTenifoldKnk_overexp_1.0.3.tar.gz",
  repos = NULL, type = "source"
)
library(scTenifoldKnk)
```

## Reproduce the CMTM8 overexpression run

```r
res <- scTenifoldKnk(
  countMatrix = countMatrix,
  gKO = "CMTM8",
  ifko = "over",
  expfold = 3,
  qc_mtThreshold = 0.1,
  qc_minLSize = 1000,
  qc_minCells = 0,
  nc_nNet = 10,
  nc_nCells = 500,
  nc_nComp = 3,
  nc_q = 0.9,
  nc_lambda = 0,
  td_K = 3,
  ma_nDim = 2
)
```

`gKO` is retained as the argument name for compatibility with the upstream
function; in `ifko = "over"` mode it is the gene whose outgoing regulatory
edges are amplified.

## Provenance and licence

Upstream: `scTenifoldKnk` 1.0.3, Osorio D, Zhong Y, Li G, Xu Q, Yang Y,
Tian Y, Chapkin R, Huang J, Cai JJ,
<https://github.com/cailab-tamu/scTenifoldKnk>, GPL-2.0 or later.

This folder is a modified copy, not the original package. The original author
headers, citation and GPL licence are retained. The modification is limited to
the `ifko` / `expfold` branch and neutralised console messages. See
`NOTICE` and the package `DESCRIPTION`.

## Checksums

`SHA256SUMS.txt` contains the SHA-256 of the tarball.
