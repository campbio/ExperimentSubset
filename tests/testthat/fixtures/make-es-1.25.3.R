# Makes es-1.25.3.rds: an object saved by ExperimentSubset 1.25.3, before
# AssaySubset gained the ownsParent slot (ADR 0008). Subset "s" was kept
# with dependents = "keep" when the main "counts" was removed, so it
# stores its own "counts"; its sibling "u" stores its own "counts" too,
# and "t" was made from "s". The tests check that such objects still
# work, with and without updateObject().
# It was run once, from the package root on devel at 1.25.3, with
#   devtools::load_all()
#   source("tests/testthat/fixtures/make-es-1.25.3.R")
# Don't run it again on a later version: the point is the old class.
stopifnot(packageVersion("ExperimentSubset") == "1.25.3")
set.seed(1)
counts <- matrix(rpois(60, lambda = 5), nrow = 6,
                 dimnames = list(paste0("gene", 1:6), paste0("cell", 1:10)))
es <- ExperimentSubset(list(counts = counts, logcounts = log1p(counts)))
es <- createSubset(es, "s", rows = 1:4, cols = 1:8, parentAssay = "counts")
es <- createSubset(es, "t", rows = 1:3, cols = 1:5, parentAssay = "s")
es <- createSubset(es, "u", rows = 2:5, cols = 2:9, parentAssay = "counts")
es <- setSubsetAssay(es, "u", counts[2:5, 2:9] * 10L, "counts",
                     unlink = TRUE)
assay(es, "counts", dependents = "keep") <- NULL
saveRDS(es, "tests/testthat/fixtures/es-1.25.3.rds", version = 3)
