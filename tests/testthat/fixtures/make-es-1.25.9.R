# Makes es-1.25.9.rds: an object saved by ExperimentSubset 1.25.9, before
# AssaySubset gained the ownsRows slot (ADR 0011). Its altExp "ADT" has
# subset "adt" made from it, and "clean.antibodies" from the view of it of
# subset "clean", which stores its own "clr" there; "tcell" was made from
# "clean.antibodies". The tests check that such objects still work, with
# and without updateObject(), and that removing ADT can keep the subsets.
# It was run once, from the package root on devel at 1.25.9, with
#   devtools::load_all()
#   source("tests/testthat/fixtures/make-es-1.25.9.R")
# Don't run it again on a later version: the point is the old class.
stopifnot(packageVersion("ExperimentSubset") == "1.25.9")
set.seed(1)
counts <- matrix(rpois(60, lambda = 5), nrow = 6,
                 dimnames = list(paste0("gene", 1:6), paste0("cell", 1:10)))
proteins <- matrix(rpois(40, lambda = 20), nrow = 4,
                   dimnames = list(c("CD3", "CD4", "CD8", "Isotype"),
                                   colnames(counts)))
adt <- SingleCellExperiment(list(counts = proteins))
rowData(adt)$isotype <- c(FALSE, FALSE, FALSE, TRUE)
es <- ExperimentSubset(list(counts = counts))
es$batch <- rep(c("a", "b"), 5)
altExp(es, "ADT") <- adt
es <- createSubset(es, "adt", rows = c(4, 2), cols = 2:7, altExp = "ADT")
es <- createSubset(es, "clean", cols = 1:8)
cleanAdt <- altExp(es, "ADT", subsetName = "clean")
assay(cleanAdt, "clr") <- log1p(assay(cleanAdt, "counts"))
altExp(es, "ADT", subsetName = "clean") <- cleanAdt
es <- createSubset(es, "clean.antibodies", rows = 1:3,
                   parentAssay = "clean/clr", altExp = "ADT")
es <- createSubset(es, "tcell", rows = c(3, 1), cols = 2:5,
                   parentAssay = "clean.antibodies")
saveRDS(es, "tests/testthat/fixtures/es-1.25.9.rds", version = 3)
