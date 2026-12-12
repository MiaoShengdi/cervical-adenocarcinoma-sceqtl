# Patch applied to scTenifoldKnk for virtual overexpression

The released `scTenifoldKnk` only simulates deletion of a gene. For the CMTM8
unit we needed the opposite operation, a stronger source node. Two lines in the
package were changed; nothing else was touched, and the knockout path is
bit-identical to the release.

`R/scTenifoldKnk.R` in the package, inside the body:

```r
  WT <- t(WT)
  KO <- WT
  if (ifko == "KO") {
    KO[gKO, ] <- 0                  # released behaviour: remove all outgoing edges
  }
  if (ifko == "over") {
    KO[gKO, ] <- KO[gKO, ] * expfold # added: amplify the outgoing edges
  }
```

The function signature gains two arguments:

```r
scTenifoldKnk <- function(countMatrix, qc = TRUE, gKO = NULL, qc_mtThreshold = 0.1,
                          qc_minLSize = 1000, qc_minCells = 25, nc_lambda = 0,
                          nc_nNet = 10, nc_nCells = 500, nc_nComp = 3,
                          nc_scaleScores = TRUE, nc_symmetric = FALSE, nc_q = 0.9,
                          td_K = 3, td_maxIter = 1000, ifko = "KO", expfold = 100,
                          td_maxError = 1e-05, td_nDecimal = 3, ma_nDim = 2,
                          nCores = parallel::detectCores())
```

Everything downstream (tensor decomposition, `strictDirection`, manifold
alignment with `d = 2`, `dRegulation`) is unchanged, because the perturbation is
expressed entirely through the adjacency matrix that those steps receive.

Install the patched build with

```r
remotes::install_github("cailab-tamu/scTenifoldKnk")
# then replace R/scTenifoldKnk.R with the version above and reinstall, or
# source the modified file directly into your session
```

In the adenocarcinoma run `expfold = 3` was used. The fold has to be stated
because the predicted magnitude scales with it: CMTM8 is detected in only 15%
of CD4 memory cells, and at a lower fold the gene never becomes a node in the
reconstructed network.

The patched build is also used by the companion squamous-cell project
(`MiaoShengdi/HLA-DOA-virtual-overexpression`), so the two projects share one
perturbation implementation.
