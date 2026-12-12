
---

## Network-level overexpression variant (modified copy)

This tarball is a **modified copy** of `scTenifoldKnk` 1.0.3
(Osorio D, Zhong Y, Li G, Xu Q, Yang Y, Tian Y, Chapkin R, Huang J, Cai JJ;
GPL-2.0 or later; original repository
<https://github.com/cailab-tamu/scTenifoldKnk>). The original authors and
licence are retained. The only functional change is an optional
network-level overexpression mode: after the consensus network is transposed
so that rows are outgoing regulatory edges, the target row is multiplied by
`expfold` instead of being set to zero:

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

The input expression matrix and the target gene's expression values are not
changed. Tensor decomposition, `strictDirection`, manifold alignment and
`dRegulation` are unchanged. Console messages were neutralised; no other
functional change was made.

Install the tarball:

```r
remotes::install_local("scTenifoldKnk_overexp_1.0.3.tar.gz", repos = NULL, type = "source")
library(scTenifoldKnk)
```

Run the overexpression mode used in the cervical adenocarcinoma study:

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

`expfold = 3` is the value used for the CMTM8 unit in the paper. The function
also retains `ifko = "KO"` as the default, so the released knockout behaviour
is unchanged.

If you use this build, cite the original scTenifoldKnk paper (Osorio et al.,
*Patterns* 2022, 3, 100434) and this repository. This modified copy is
distributed under GPL-2.0 or later; see `DESCRIPTION`.
