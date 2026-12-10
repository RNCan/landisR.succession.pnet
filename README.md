# landisR.succession.pnet

[![R-CMD-check](https://github.com/RNCan/landisR.succession.pnet/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/RNCan/landisR.succession.pnet/actions/workflows/R-CMD-check.yaml)

Source-derived R/C++ implementation of LANDIS-II v7 PnET-Succession 4.0.1. This is a release candidate, not a claim of complete LANDIS-II compatibility.

## Quick start

```r
# Standard public API. No LANDIS-II installation required.
library(landisR)
library(landisR.succession.pnet)
d <- system.file("extdata", "ward16", package = "landisR.succession.pnet")
inputs <- pnet_succession_read(file.path(d,"scenario_inputs"), file.path(d,"defaults"))
succession <- pnet_succession_build(inputs)
project <- pnet_succession_project(succession)
sim <- landis_initialize(project,seed=succession$metadata$seed,succession=succession)
run <- landis_sim(sim,steps=1L,extensions=list(pnet=pnet_succession_extension(succession)),progress=FALSE)
f <- tempfile("pnet_bundle_")
pnet_succession_save(run, f)
run <- landis_sim(pnet_succession_load(f), steps=1L, progress=FALSE)
print(utils::head(landis_state(run$simulation,"cohorts")))
print(utils::head(pnet_succession_state(run)$sites))
```

See [the user guide](inst/guide/USER_GUIDE.md), the R help topics (`help(package="landisR.succession.pnet")`) and `NEWS.md`. The guide and executable example are also installed in `system.file("guide", package="landisR.succession.pnet")`.

## Performance and qualification

The qualified engine (0.0.0.9039, v92) required a median 29.67 seconds for 20 years on 16,384 cells in the Ward benchmark, compared with 618.91 seconds for historical LANDIS-II PnET 4.0.1 on the same host (separate campaigns, three replicates each). This is 20.86x faster in that experiment, not a guarantee for other landscapes or longer simulations. All R benchmark checkpoint hashes matched across builds and replicates. Ten autonomous scenarios had 2,563,140 exact historical field comparisons. See the installed guide for scope and limitations. Version 0.0.0.9045 uses the persistent native engine automatically. In v108 Core-only Windows tests, median peak working set at 65,536 cells was 543.94 MiB versus 838.01 MiB for v107, and median CPU time was 127.06 versus 145.31 seconds (two repeats, same host). Final real-disturbance and R package checks are pending. Cross-machine comparisons with LANDIS-II are indicative only.

## Dependencies and installation

R >= 4.3, a C++17 toolchain, Rcpp and landisR >= 0.1.0.9017. OpenMP is optional for read-only projection, not growth. Generate the native interfaces with `Rcpp::compileAttributes()` on a source checkout before building. Install into an isolated library until validation succeeds. The final qualification targets Fire 0.1.0.9030, Harvest 0.0.0.9041 and BDA 0.0.0.9017; these are optional packages, and their requalification with v108 is pending. Do not install historical versions over production libraries.

## Attribution

See NOTICE and Apache-2.0 license. The release candidate is not an official LANDIS-II binary. Confirm authorship, maintainer contact, redistribution of input fixtures and repository ownership before publication.

## Automatic storage and portable saves

Normal use requires no `storage` or `checkpoint_directory` argument. The native session is reused when possible; immutable boundary files are authoritative for branching and error recovery. On Windows the default root is `%LOCALAPPDATA%/landisR_pnet/boundaries`; on other platforms it is the package user cache. Files accumulate and must not be removed while any run or ordinary RDS refers to them. An explicit portable save is a new directory containing all required native checkpoints and the R object. Move it as a whole; load only trusted bundles and use compatible packages. Do not delete the bundle while a loaded object refers to it. No automatic cleanup or disk-space ceiling is claimed.
