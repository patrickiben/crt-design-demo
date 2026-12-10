# Native R session for the December 2026 reproduction check

This snapshot was recorded on 4 December 2026 in a fresh R session on the Mac used for native reproduction. The package lock and the archived result files document the settings and results available for replay. The code below loads the four packages discussed in the Methods before requesting session information.

```sh
Rscript --vanilla -e 'invisible(lapply(c("Rcpp", "mgcv", "TDA", "lme4"), loadNamespace)); print(sessionInfo())'
```

The BLAS and LAPACK entries show the library filenames. All version strings are as reported by R.

```text
R version 4.6.0 (2026-04-24)
Platform: aarch64-apple-darwin23
Running under: macOS 27.0.1

Matrix products: default
BLAS:   libRblas.0.dylib
LAPACK: libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8

time zone: America/New_York
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base

loaded via a namespace (and not attached):
 [1] lme4_2.0-1       mgcv_1.9-4       Matrix_1.7-5     lattice_0.22-9
 [5] splines_4.6.0    TDA_1.9.4        cli_3.6.6        Rdpack_2.6.6
 [9] nloptr_2.2.1     grid_4.6.0       reformulas_0.4.4 compiler_4.6.0
[13] boot_1.3-32      rbibutils_2.4.1  tools_4.6.0      nlme_3.1-169
[17] minqa_1.2.8      Rcpp_1.1.1-1.1   rlang_1.2.0      MASS_7.3-65
```
