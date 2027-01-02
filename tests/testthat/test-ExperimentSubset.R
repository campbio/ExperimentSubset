library(testthat)
library(SingleCellExperiment)
library(SummarizedExperiment)
library(ExperimentSubset)
# most tests use sce_chcl from scds (Suggests); skip the file without it
skip_if_not_installed("scds")

#load data once
data(sce_chcl, package = "scds")
# a small simulated count matrix with dimnames, in place of a download
set.seed(1)
simCounts <- matrix(rpois(300 * 120, lambda = 1), nrow = 300,
                    dimnames = list(paste0("gene", 1:300),
                                    paste0("cell", 1:120)))
simSce <- SingleCellExperiment(list(counts = simCounts))

# Checks that a subset made from the main assay "counts" holds the given
# rows and columns of it, through the exported API
expectSubsetOf <- function(es, subsetName, rows, cols) {
  expect_equal(subsetRownames(es, subsetName), rownames(es)[rows])
  expect_equal(subsetColnames(es, subsetName), colnames(es)[cols])
  expect_equal(subsetParent(es, subsetName), list("counts"))
  expect_equal(assay(es, subsetName),
               assay(es, "counts")[rows, cols, drop = FALSE])
}

# x as an ExperimentSubset without the constructor's checks, as an object
# saved before every assay needed a name (#124) can be
savedEs <- function(x) {
  methods::as(x, "SubsetSingleCellExperiment")
}

# es with altExp name set to value by SingleCellExperiment's method,
# without the package's checks, as an object saved before every assay
# needed a name (#124) can have it
setSavedAltExp <- function(es, name, value) {
  setAltExp <- methods::selectMethod("altExp<-",
                                     c("SingleCellExperiment", "character"))
  setAltExp(es, name, value = value)
}

# es with the parent that subset subsetName records set to parent, as an
# object saved by an older version, or one whose parent is gone, has it
setParent <- function(es, subsetName, parent) {
  subsets <- ExperimentSubset:::.subsets(es)
  subsets[[subsetName]] <- ExperimentSubset:::.copySubset(
    subsets[[subsetName]], parentAssay = parent
  )
  ExperimentSubset:::`.subsets<-`(es, subsets)
}

# es with the ownsParent that subset subsetName records set to value, NA as
# in an object saved before the slot existed
setOwnsParent <- function(es, subsetName, value) {
  subsets <- ExperimentSubset:::.subsets(es)
  subsets[[subsetName]] <- ExperimentSubset:::.copySubset(
    subsets[[subsetName]], ownsParent = value
  )
  ExperimentSubset:::`.subsets<-`(es, subsets)
}

test_that("ExperimentSubset() wraps a SingleCellExperiment", {
  es <- ExperimentSubset(sce_chcl)
  expect_true(validObject(es))
  expect_equal(class(es)[1], "SubsetSingleCellExperiment")
})

test_that("ExperimentSubset() wraps a SummarizedExperiment", {
  se <- SummarizedExperiment::SummarizedExperiment(sce_chcl)
  expect_error(
    es <- ExperimentSubset(se),
    paste0("Experiment objects with unnamed assays are not supported. Use ",
           "assayNames<- setter method to set assay names before creating ",
           "ES object.")
  )
  se <- SummarizedExperiment::SummarizedExperiment(list(
    counts = assay(sce_chcl, "counts"),
    logcounts = assay(sce_chcl, "logcounts")
  ))
  expect_s4_class(es <- ExperimentSubset(se), "SubsetSummarizedExperiment")
  expect_true(validObject(es))
  expect_equal(length(metadata(es)), 0)
  expect_s4_class(assay(es, "counts"), "dgCMatrix")
  es <- createSubset(es, "s1", rows = c(1:10))
  expect_true("s1" %in% subsetNames(es))
  expect_true("s1" %in% subsetAssayNames(es))
  expectSubsetOf(es, "s1", rows = 1:10, cols = seq_len(ncol(se)))
  expect_output(show(es), "subsets\\(1\\): s1")
  s1Plus <- assay(es, "s1") + 1
  es <- setSubsetAssay(es, "s1", s1Plus, "newS1")
  expect_true("s1/newS1" %in% subsetAssayNames(es))
  expect_false("newS1" %in% subsetNames(es))
  expect_equal(getSubsetAssay(es, "s1", subsetAssayName = "newS1"),
               s1Plus)
  expect_output(show(es), "subsetAssays\\(2\\): s1 s1/newS1")
  assay(es, "assay2") <- assay(es, "counts")
  expect_true("assay2" %in% assayNames(es))
  expect_equal(assay(es, "assay2"), assay(es, "counts"))
  expect_equal(subsetParent(es, "s1"), list("counts"))
  expect_equal(subsetParent(es, "s1/newS1"), list("s1", "counts"))
  expect_output(subsetSummary(es), "s1 +10, 2000 +counts +newS1")
  expect_equal(subsetDim(es, "s1")[1], 10)
  expect_equal(subsetDim(es, "s1")[2], 2000)
  expect_equal(subsetCount(es), 1)
  metadata(es) <- list(a = "meta")
  expect_equal(length(metadata(es)), 1)
  expect_s4_class(getSubsetAssay(es, "s1"), "dgCMatrix")
  expect_equal(getSubsetAssay(es, "s1"),
               assay(se, "counts")[1:10, ])
  subsetRownames(es, "s1") <- subsetRownames(es, "s1")
  expect_equal(subsetRownames(es, "s1"), rownames(se)[1:10])
  subsetColnames(es, "s1") <- subsetColnames(es, "s1")
  expect_equal(subsetColnames(es, "s1"), colnames(se))
  subsetRownames(es, "s1/newS1") <- subsetRownames(es, "s1/newS1")
  expect_equal(subsetRownames(es, "s1/newS1"), rownames(se)[1:10])
  subsetColnames(es, "s1/newS1") <- subsetColnames(es, "s1/newS1")
  expect_equal(subsetColnames(es, "s1/newS1"), colnames(se))
  colData(es, subsetName = "s1") <- cbind(
    colData(es, subsetName = "s1"),
    DataFrame(col1 = c(seq(subsetDim(es, subsetName = "s1")[2])))
  )
  expect_equal(ncol(colData(es, subsetName = "s1")), 1)
  expect_equal(colData(es, subsetName = "s1")$col1, seq_len(2000))
  rowData(es, subsetName = "s1") <- cbind(
    rowData(es, subsetName = "s1"),
    DataFrame(col1 = c(seq(subsetDim(es, subsetName = "s1")[1])))
  )
  expect_equal(ncol(rowData(es, subsetName = "s1")), 1)
  expect_equal(rowData(es, subsetName = "s1")$col1, seq_len(10))


  skip_if_not_installed("airway")
  data(airway, package = "airway")
  rse <- airway
  expect_s4_class(es <- ExperimentSubset(rse),
                  "SubsetRangedSummarizedExperiment")
  expect_output(subsetSummary(es),
                "Main assay\\(s\\):\n counts.*Subset\\(s\\):\nNULL")
  expect_equal(length(metadata(es)), 1)

  es <- createSubset(es, "s2", rows = c(1:15))
  expect_true("s2" %in% subsetNames(es))
  expect_true("s2" %in% subsetAssayNames(es))
  expectSubsetOf(es, "s2", rows = 1:15, cols = seq_len(ncol(rse)))
  expect_output(show(es), "subsets\\(1\\): s2")
  s2Plus <- assay(es, "s2") + 1
  es <- setSubsetAssay(es, "s2", s2Plus, "newS2")
  expect_true("s2/newS2" %in% subsetAssayNames(es))
  expect_false("newS2" %in% subsetNames(es))
  expect_equal(getSubsetAssay(es, "s2", subsetAssayName = "newS2"),
               s2Plus)
  assay(es, "assay2") <- assay(es, "counts")
  expect_true("assay2" %in% assayNames(es))
  expect_equal(assay(es, "assay2"), assay(es, "counts"))
  expect_equal(subsetParent(es, "s2"), list("counts"))
  expect_output(subsetSummary(es), "s2 +15, 8 +counts +newS2")
  expect_equal(subsetDim(es, "s2")[1], 15)
  expect_equal(subsetDim(es, "s2")[2], 8)
  expect_equal(subsetCount(es), 1)
  metadata(es) <- list(a = "meta")
  expect_equal(length(metadata(es)), 1)

  subsetRownames(es, "s2") <- subsetRownames(es, "s2")
  expect_equal(subsetRownames(es, "s2"), rownames(rse)[1:15])
  subsetColnames(es, "s2") <- subsetColnames(es, "s2")
  expect_equal(subsetColnames(es, "s2"), colnames(rse))
  subsetRownames(es, "s2/newS2") <- subsetRownames(es, "s2/newS2")
  expect_equal(subsetRownames(es, "s2/newS2"),
               rownames(rse)[1:15])
  subsetColnames(es, "s2/newS2") <- subsetColnames(es, "s2/newS2")
  expect_equal(subsetColnames(es, "s2/newS2"), colnames(rse))
  colData(es, subsetName = "s2") <- cbind(
    colData(es, subsetName = "s2"),
    DataFrame(col1 = c(seq(subsetDim(es, subsetName = "s2")[2])))
  )
  expect_equal(ncol(colData(es, subsetName = "s2", parentColData = TRUE)), 10)
  expect_equal(colData(es, subsetName = "s2")$col1, seq_len(8))
  rowData(es, subsetName = "s2") <- cbind(
    rowData(es, subsetName = "s2"),
    DataFrame(col1 = c(seq(subsetDim(es, subsetName = "s2")[1])))
  )
  expect_equal(ncol(rowData(es, subsetName = "s2", parentRowData = FALSE)), 1)
  expect_equal(rowData(es, subsetName = "s2")$col1, seq_len(15))

  # compare the whole message, so it is one line with no runs of spaces
  expect_equal(
    tryCatch(createSubset(es, "s2", rows = c(1:15)),
             error = conditionMessage),
    paste0("'subsetName' must differ from the names of existing subsets; ",
           "'s2' is already a subset name.")
  )
  expect_error(es <- createSubset(es, subsetName = 12, rows = c(1:15)),
               "'subsetName' must be a single, non-empty")
  expect_equal(
    tryCatch(createSubset(es, subsetName = "s3", rows = list()),
             error = conditionMessage),
    paste0("'rows' must be NULL, to include all rows, or a numeric or ",
           "character vector of the rows to include.")
  )
  expect_equal(
    tryCatch(createSubset(es, subsetName = "s3", cols = list()),
             error = conditionMessage),
    paste0("'cols' must be NULL, to include all columns, or a numeric or ",
           "character vector of the columns to include.")
  )
  expect_equal(
    tryCatch(createSubset(es, subsetName = "s3", parentAssay = 1),
             error = conditionMessage),
    paste0("'parentAssay' must be NULL, to use the default assay, or a ",
           "single character string naming the assay or subset to make ",
           "the subset from.")
  )
  expect_error(es <- createSubset(es, subsetName = "s3", rows = c(64103:64103)),
               "Selected rows not available in the specified assay.")
  expect_error(es <- createSubset(es, subsetName = "s3",
                                  rows = c(seq(1:64102), 64102)),
               "Selected rows not available in the specified assay.")
  expect_error(es <- createSubset(es, subsetName = "s3", rows = c(1, 3, NA)),
               "Selected rows not available in the specified assay.")
  expect_error(es <- createSubset(es, subsetName = "s3", cols = c(10:12)),
               "Selected columns not available in the specified assay.")
  expect_error(es <- createSubset(es, subsetName = "s3", cols = c(seq(1:8), 8)),
               "Selected columns not available in the specified assay.")
  expect_error(es <- createSubset(es, subsetName = "s3", cols = c(1, 3, NA)),
               "Selected columns not available in the specified assay.")

})

test_that("ExperimentSubset(subset =) and createSubset() without parentAssay", {
  es <- ExperimentSubset(sce_chcl, subset = list(subsetName = "subset10",
                                                 rows = c(1:10),
                                                 cols = c(1:2),
                                                 parentAssay = "counts"))
  expect_equal(subsetNames(es), "subset10")
  expectSubsetOf(es, "subset10", rows = 1:10, cols = 1:2)

  rows1 <- c(10, 11, 50, 56, 98, 99, 102, 105, 109, 200)
  cols1 <- c(20, 21, 40, 45, 90, 99, 100, 123, 166, 299)
  es <- createSubset(es, "subset1", rows = rows1, cols = cols1)
  expect_equal(subsetNames(es), c("subset10", "subset1"))
  expectSubsetOf(es, "subset1", rows = rows1, cols = cols1)
  expectSubsetOf(es, "subset10", rows = 1:10, cols = 1:2)
})

test_that("Testing createSubset and setSubsetAssay", {
  es <- ExperimentSubset(sce_chcl)
  rows1 <- c(10, 11, 50, 56, 98, 99, 102, 105, 109, 200)
  cols1 <- c(20, 21, 40, 45, 90, 99, 100, 123, 166, 299)
  #createSubset
  es <- createSubset(es, "subset1", rows = rows1, cols = cols1,
                     parentAssay = "counts")
  expectSubsetOf(es, "subset1", rows = rows1, cols = cols1)

  subsetRownames(es, "subset1") <- subsetRownames(es, "subset1")
  subsetColnames(es, "subset1") <- subsetColnames(es, "subset1")
  expect_equal(subsetRownames(es, "subset1"), rownames(es)[rows1])
  expect_equal(subsetColnames(es, "subset1"), colnames(es)[cols1])

  # the same rows and columns, given by name
  es <- createSubset(es, "subset2",
                     rows = c("OPCML", "RP11-338K17.8", "RP11-770J1.3",
                              "NPSR1", "AC060835.1", "GABRA2", "PRDM16",
                              "CAB39", "LYRM1", "RP1-178F10.3"),
                     cols = c("TTAGTTCTCGTAGGAG", "GGCTGGTGTCTCGTTC",
                              "TCGCGTTGTTAAGTAG", "GGATGTTGTAGGCATG",
                              "AATCGGTTCTGATACG", "GTTCTCGGTATGAAAC",
                              "TCCACACTCTTTAGTC", "GCGCAGTAGATGCGAC",
                              "CGGACACTCAAGAAGT", "TGACTTTGTCGCGAAA"),
                     parentAssay = "counts")
  expectSubsetOf(es, "subset2", rows = rows1, cols = cols1)

  # numbers given as names are not row names
  expect_error(
    createSubset(es, "subset3", rows = c("OPCML", "RP11-338K17.8", "50"),
                 cols = 1:2, parentAssay = "counts"),
    regexp = "Selected rows not available in the specified assay."
  )

  #setSubsetAssay
  counts1p <- assay(es, "subset1")
  counts1p[, ] <- counts1p[, ] + 1
  # the same message as other functions give for an unknown subset
  expect_equal(
    tryCatch(setSubsetAssay(es, "subset4", counts1p, "scaledSubset1"),
             error = conditionMessage),
    paste0("subset4 subset does not exist. 'subsetName' must be the name ",
           "of a subset.")
  )
  es <- setSubsetAssay(es, "subset1", counts1p, "scaledSubset1")
  expect_true("subset1/scaledSubset1" %in% subsetAssayNames(es))
  expect_equal(
    getSubsetAssay(es, "subset1", subsetAssayName = "scaledSubset1"), counts1p
  )
  # the subset's own data is unchanged
  expect_equal(getSubsetAssay(es, "subset1"),
               assay(es, "counts")[rows1, cols1])
  # an assay stored in a subset needs a name
  # NULL, NA and 1L failed at dispatch before reaching this check (#97)
  for (badName in list(NA_character_, "", c("a", "b"), NULL, NA, 1L)) {
    expect_error(
      setSubsetAssay(es, "subset1", counts1p, subsetAssayName = badName),
      regexp = "'subsetAssayName' must be a single, non-empty character",
      info = deparse(badName)
    )
  }
})

test_that("Testing rownames, colnames, rowData and colData", {
  es <- ExperimentSubset(sce_chcl)
  rows1 <- c(10, 11, 50, 56, 98, 99, 102, 105, 109, 200)
  cols1 <- c(20, 21, 40, 45, 90, 99, 100, 123, 166, 299)
  es <- createSubset(es, "subset1", rows = rows1, cols = cols1,
                     parentAssay = "counts")
  counts1p <- assay(es, "subset1")
  counts1p[, ] <- counts1p[, ] + 1
  es <- setSubsetAssay(es, "subset1", counts1p, "scaledSubset1")

  expect_equal(subsetRownames(es, "subset1/scaledSubset1"),
               rownames(es)[rows1])
  expect_equal(subsetColnames(es, "subset1/scaledSubset1"),
               colnames(es)[cols1])
  expect_equal(subsetRownames(es, "subset1"), rownames(es)[rows1])
  expect_equal(subsetColnames(es, "subset1"), colnames(es)[cols1])
  expect_error(colData(es, subsetName = "subset1Internal"),
               "subset1Internal subset does not exist.")
  expect_error(rowData(es, subsetName = "subset1Internal"),
               "subset1Internal subset does not exist.")
  rowData(es, subsetName = "subset1") <- DataFrame(
    col1 = c(seq(subsetDim(es, subsetName = "subset1")[1]))
  )
  colData(es, subsetName = "subset1") <- DataFrame(
    col1 = c(seq(subsetDim(es, subsetName = "subset1")[2]))
  )
  expect_equal(
    ncol(rowData(es, subsetName = "subset1", parentRowData = TRUE)), 2
  )
  expect_equal(
    nrow(rowData(es, subsetName = "subset1", parentRowData = TRUE)),
    subsetDim(es, subsetName = "subset1")[1]
  )
  expect_equal(
    ncol(colData(es, subsetName = "subset1", parentColData = TRUE)), 12
  )
  expect_equal(nrow(colData(es, subsetName = "subset1", parentColData = TRUE)),
               subsetDim(es, subsetName = "subset1")[2])
  expect_equal(rowData(es, subsetName = "subset1")$col1,
               seq_along(rows1))
  expect_equal(colData(es, subsetName = "subset1")$col1,
               seq_along(cols1))
  # the subset is square, so check names to tell its rows from its columns
  expect_equal(
    rownames(rowData(es, subsetName = "subset1", parentRowData = TRUE)),
    rownames(es)[rows1]
  )
  expect_equal(
    rownames(colData(es, subsetName = "subset1", parentColData = TRUE)),
    colnames(es)[cols1]
  )
})

test_that("Testing subset helper/supplementary functions", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "subset1",
                     rows = c(10, 11, 50, 56, 98, 99, 102, 105, 109, 200),
                     cols = c(20, 21, 40, 45, 90, 99, 100, 123, 166, 299),
                     parentAssay = "counts")
  counts1p <- assay(es, "subset1")
  counts1p[, ] <- counts1p[, ] + 1
  es <- setSubsetAssay(es, "subset1", counts1p, "scaledSubset1")
  expect_equal(subsetCount(es), 1)
  expect_equal(subsetAssayCount(es), 2)
  expect_equal(subsetAssayNames(es), c("subset1", "subset1/scaledSubset1"))
  expect_equal(subsetNames(es), "subset1")
  expect_output(subsetSummary(es),
                "subset1 +10, 10 +counts +scaledSubset1")
  expect_equal(subsetParent(es, "subset1/scaledSubset1"),
               list("subset1", "counts"))
  expect_output(show(es),
                "subsetAssays\\(2\\): subset1 subset1/scaledSubset1")
})

test_that("Testing assay function", {
  es <- ExperimentSubset(sce_chcl)
  rows1 <- c(10, 11, 50, 56, 98, 99, 102, 105, 109, 200)
  cols1 <- c(20, 21, 40, 45, 90, 99, 100, 123, 166, 299)
  es <- createSubset(es, "subset1", rows = rows1, cols = cols1,
                     parentAssay = "counts")
  subset1Assay <- assay(es, "subset1")
  expect_equal(subset1Assay, assay(es, "counts")[rows1, cols1])
  assay(es, "counts2") <- assay(es, "counts")
  expect_equal(assay(es, "counts2"), assay(es, "counts"))
})

# Builds the object the reducedDims, metadata and altExp tests share, as
# the vignette does: keep cells with more counts than average, normalize
# and choose highly variable genes with scrapper, then subset those genes
# by name. The subset keeps its historical name, hvg1000.
makeHvgFixture <- function() {
  es <- ExperimentSubset(simSce)
  colData(es) <- cbind(colData(es), colSums = colSums(assay(es, "counts")))
  rowData(es) <- cbind(rowData(es), rowSums = rowSums(assay(es, "counts")))
  keptCells <- which(colData(es)$colSums > mean(colData(es)$colSums))
  es <- createSubset(es, "filteredAssay", rows = rownames(es),
                     cols = keptCells, parentAssay = "counts")
  filteredCounts <- assay(es, "filteredAssay")
  filteredSizeFactors <- scrapper::centerSizeFactors(colSums(filteredCounts))
  # a fixture, so its "Storing assay inside subset" message isn't tested
  suppressMessages(
    assay(
      es, "filteredAssay", withDimnames = FALSE,
      subsetAssayName = "filteredAssayNormalized"
    ) <- scrapper::normalizeCounts(
      filteredCounts, size.factors = filteredSizeFactors
    )
  )
  geneVariances <- scrapper::modelGeneVariances(
    assay(es, "filteredAssay/filteredAssayNormalized")
  )
  hvgIndices <- scrapper::chooseHighlyVariableGenes(
    geneVariances$statistics$residuals, top = 50
  )
  #pass gene names to keep character rows with a subset parent covered
  normalized <- assay(es, "filteredAssay/filteredAssayNormalized")
  hvgNames <- rownames(normalized)[hvgIndices]
  stopifnot(length(hvgNames) > 0, !anyNA(hvgNames))
  createSubset(
    es, "hvg1000", rows = hvgNames, cols = seq_along(keptCells),
    parentAssay = "filteredAssay/filteredAssayNormalized"
  )
}

test_that("Testing reducedDims", {
  skip_if_not_installed("scrapper")
  skip_if_not_installed("scater")
  es <- makeHvgFixture()
  set.seed(20)
  colData(es, subsetName = "hvg1000") <- cbind(
    colData(es, subsetName = "hvg1000"),
    cluster = kmeans(t(assay(es, "hvg1000")), 5)$cluster
  )
  expect_true("cluster" %in% colnames(colData(es, subsetName = "hvg1000")))

  hvgPca <- scater::calculatePCA(assay(es, "hvg1000"))
  reducedDim(es, "PCA", subsetName = "hvg1000") <- hvgPca
  expect_true("PCA" %in% reducedDimNames(es, subsetName = "hvg1000"))
  pcaList <- list(a = hvgPca, b = hvgPca)
  reducedDims(es, subsetName = "hvg1000") <- pcaList
  expect_equal(reducedDimNames(es, subsetName = "hvg1000"),
               c("a", "b"))
  expect_equal(reducedDim(es, "b", subsetName = "hvg1000"), hvgPca)

  reducedDimNames(es, subsetName = "hvg1000") <- c("PCA_1", "PCA_2")
  expect_equal(reducedDimNames(es, subsetName = "hvg1000"),
               c("PCA_1", "PCA_2"))
  expect_equal(reducedDims(es, subsetName = "hvg1000"),
               SimpleList(PCA_1 = hvgPca, PCA_2 = hvgPca))

  expect_error(reducedDimNames(es, subsetName = "hvg123"),
               "hvg123 subset does not exist.")

  expect_error(reducedDimNames(es, subsetName = "hvg123") <- c("PCA_1"),
               "hvg123 subset does not exist.")

  countsPca <- scater::calculatePCA(assay(es, "counts"))
  reducedDim(es, type = "PCA") <- countsPca
  expect_equal(reducedDim(es, type = "PCA"), countsPca)

  reducedDims(es) <- list(a = countsPca, b = countsPca * 2)
  expect_equal(reducedDims(es),
               SimpleList(a = countsPca, b = countsPca * 2))
  expect_equal(reducedDimNames(es), c("a", "b"))

  reducedDimNames(es) <- c("PCA_Counts_1", "PCA_Counts_2")
  expect_equal(reducedDimNames(es), c("PCA_Counts_1", "PCA_Counts_2"))
  expect_equal(reducedDim(es, "PCA_Counts_2"), countsPca * 2)

})

test_that("Testing metadata", {
  skip_if_not_installed("scrapper")
  es <- makeHvgFixture()
  metadata(es, subsetName = "hvg1000") <- list(
    meta1 = "This is testing meta1",
    meta2 = "This is testing meta2"
  )
  expect_equal(metadata(es, subsetName = "hvg1000")$meta1,
               "This is testing meta1")
  expect_equal(metadata(es, subsetName = "hvg1000")$meta2,
               "This is testing meta2")

  expect_error(
    metadata(es, subsetName = "hvg") <- list(meta1 = "This is testing meta1",
                                             meta2 = "This is testing meta2"),
    "hvg subset does not exist."
  )

  expect_error(metadata(es, subsetName = "hvg"),
               "hvg subset does not exist.")

  metadata(es) <- list(meta1 = "This is testing meta1",
                       meta2 = "This is testing meta2")
  expect_equal(metadata(es)$meta1, "This is testing meta1")
  expect_equal(metadata(es)$meta2, "This is testing meta2")
})

test_that("Testing altExperiments", {
  skip_if_not_installed("scrapper")
  es <- makeHvgFixture()
  # altExps for the subset's cells, told apart by their counts
  hvgCells <- subsetColnames(es, "hvg1000")
  makeHvgAlt <- function(value) {
    counts <- matrix(value, 2, length(hvgCells),
                     dimnames = list(c("f1", "f2"), hvgCells))
    SingleCellExperiment(list(counts = counts))
  }
  hvgAlt <- makeHvgAlt(1)
  altExp(es, "alt1", subsetName = "hvg1000") <- hvgAlt
  altExp(es, "alt2", subsetName = "hvg1000") <- hvgAlt
  expect_equal(altExpNames(es, subsetName = "hvg1000"),
               c("alt1", "alt2"))

  expect_error(altExp(es, "alt1", subsetName = "hvg") <- hvgAlt,
               "hvg subset does not exist.")

  # without a name, altExp<- replaces the first altExp
  altExp(es, subsetName = "hvg1000") <- makeHvgAlt(2)
  expect_equal(length(altExpNames(es, subsetName = "hvg1000")), 2)

  expect_equal(
    assay(altExp(es, subsetName = "hvg1000"), "counts"),
    assay(makeHvgAlt(2), "counts")
  )
  expect_equal(
    assay(altExp(es, "alt2", subsetName = "hvg1000"), "counts"),
    assay(hvgAlt, "counts")
  )

  altExp(es) <- simSce
  expect_equal(assay(altExp(es), "counts"), simCounts)

  altExp(es, "a1") <- simSce
  expect_true("a1" %in% altExpNames(es))
  expect_equal(assay(altExp(es, "a1"), "counts"), simCounts)

  expect_error(altExpNames(es, subsetName = "na"),
               "na subset does not exist.")

  expect_error(altExpNames(es, subsetName = "na") <- c("na2"),
               "na subset does not exist.")

  altExpNames(es) <- c("a1", "a2")
  expect_equal(altExpNames(es), c("a1", "a2"))

  expect_error(altExp(es, "alt1", subsetName = "hvg10002"),
               "hvg10002 subset does not exist.")

  # the subset sees the main object's altExps a1 and a2, then its own
  # alt1 and alt2, and renames only its own (#58)
  altExpNames(es, subsetName = "hvg1000") <- c("a1", "a2", "b1", "b2")
  expect_equal(altExpNames(es, subsetName = "hvg1000"),
               c("a1", "a2", "b1", "b2"))

  expect_error(altExpNames(es, subsetName = "hvg1000x"),
               "hvg1000x subset does not exist.")

  altExps(es, subsetName = "hvg1000") <- list(a = hvgAlt, b = makeHvgAlt(3))
  # its own altExps are replaced; the main object's stay visible (#58)
  expect_equal(altExpNames(es, subsetName = "hvg1000"),
               c("a1", "a2", "a", "b"))
  expect_equal(
    assay(altExp(es, "b", subsetName = "hvg1000"), "counts"),
    assay(makeHvgAlt(3), "counts")
  )

  expect_error(altExps(es, subsetName = "hvg") <- list(a = hvgAlt),
               "hvg subset does not exist.")

  expect_error(altExps(es, subsetName = "hvg10002"),
               "hvg10002 subset does not exist.")

  altExps(es) <- list(a = simSce, b = simSce)
  expect_equal(altExpNames(es), c("a", "b"))
}
)

test_that("altExp gets and sets the altExp chosen by name or index", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "small", rows = 1:20, cols = 1:10)
  # altExps told apart by their number of rows
  makeAlt <- function(value, nrow, cells) {
    counts <- matrix(value, nrow, length(cells), dimnames = list(NULL, cells))
    SingleCellExperiment(list(counts = counts))
  }
  subsetCells <- subsetColnames(es, "small")
  alt1 <- makeAlt(1, 2, subsetCells)
  alt2 <- makeAlt(2, 3, subsetCells)
  alt3 <- makeAlt(3, 4, subsetCells)
  altExp(es, "alt1", subsetName = "small") <- alt1
  altExp(es, "alt2", subsetName = "small") <- alt2

  expect_equal(nrow(altExp(es, "alt2", subsetName = "small")), 3L)
  expect_equal(nrow(altExp(es, 2, subsetName = "small")), 3L)
  expect_equal(nrow(altExp(es, subsetName = "small")), 2L)

  altExp(es, 2, subsetName = "small") <- alt3
  expect_equal(nrow(altExp(es, "alt1", subsetName = "small")), 2L)
  expect_equal(nrow(altExp(es, "alt2", subsetName = "small")), 4L)

  # same calls on the main object, without subsetName
  altExp(es, "a1") <- makeAlt(1, 2, colnames(es))
  altExp(es, "a2") <- makeAlt(2, 3, colnames(es))
  altExp(es, 2) <- makeAlt(3, 4, colnames(es))
  expect_equal(nrow(altExp(es, "a1")), 2L)
  expect_equal(nrow(altExp(es, 2)), 4L)
})

test_that("Accessors on the main object pass extra arguments on", {
  # withDimnames is passed through the generic's ... for these getters
  sce <- sce_chcl
  reducedDim(sce, "PCA") <- matrix(seq_len(ncol(sce) * 2), ncol = 2)
  # stored altExp colnames differ, so withDimnames changes the result
  altCells <- paste0("alt_", seq_len(ncol(sce)))
  counts <- matrix(1, 2, ncol(sce), dimnames = list(NULL, altCells))
  alt <- SingleCellExperiment(list(counts = counts))
  altExps(sce, withDimnames = FALSE) <- list(alt1 = alt)
  es <- ExperimentSubset(sce)

  expect_equal(reducedDim(es, "PCA", withDimnames = FALSE),
               reducedDim(sce, "PCA", withDimnames = FALSE))
  expect_equal(reducedDims(es, withDimnames = FALSE),
               reducedDims(sce, withDimnames = FALSE))
  expect_equal(altExps(es, withDimnames = FALSE),
               altExps(sce, withDimnames = FALSE))
  expect_equal(colnames(altExps(es, withDimnames = FALSE)[[1]]),
               altCells)
})

test_that("Subsets of subsets use the right rows and columns", {
  sce <- sce_chcl
  rowData(sce)$geneIndex <- seq_len(nrow(sce))
  colData(sce)$cellIndex <- seq_len(ncol(sce))
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 101:200, cols = 501:600)
  # s2 is made from the subset s1
  es <- createSubset(es, "s2", rows = 1:10, cols = 1:10, parentAssay = "s1")
  # s3 is made from s2, three levels below the main assay
  es <- createSubset(es, "s3", rows = 2:3, cols = 4:5, parentAssay = "s2")
  # s4 is made from an assay stored inside s1
  es <- setSubsetAssay(es, "s1", assay(es, "s1"), "s1copy")
  es <- createSubset(es, "s4", rows = 5:6, cols = 2:3,
                     parentAssay = "s1/s1copy")

  expect_equal(rownames(assay(es, "s2")), rownames(sce)[101:110])
  expect_equal(subsetRownames(es, "s2"), rownames(sce)[101:110])
  expect_equal(subsetColnames(es, "s2"), colnames(sce)[501:510])
  expect_equal(subsetRownames(es, "s3"), rownames(sce)[102:103])
  expect_equal(subsetColnames(es, "s3"), colnames(sce)[504:505])
  expect_equal(subsetRownames(es, "s4"), rownames(sce)[105:106])
  expect_equal(subsetColnames(es, "s4"), colnames(sce)[502:503])

  s2RowData <- rowData(es, subsetName = "s2", parentRowData = TRUE)
  s2ColData <- colData(es, subsetName = "s2", parentColData = TRUE)
  expect_equal(s2RowData$geneIndex, 101:110)
  expect_equal(s2ColData$cellIndex, 501:510)
  s3ColData <- colData(es, subsetName = "s3", parentColData = TRUE)
  expect_equal(s3ColData$cellIndex, 504:505)
})

test_that("Subset rowData and colData keep the subset's names", {
  sce <- sce_chcl
  colData(sce)$cellIndex <- seq_len(ncol(sce))
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:8)
  genes <- rownames(sce)[1:5]
  cells <- colnames(sce)[1:8]

  # getters return the subset's row and column names
  expect_equal(rownames(rowData(es, subsetName = "s1")), genes)
  expect_equal(rownames(colData(es, subsetName = "s1")), cells)
  s1ColData <- subsetColData(es, "s1", parentColData = TRUE)
  expect_equal(rownames(s1ColData), cells)
  expect_equal(s1ColData$cellIndex, 1:8)

  # get, modify and set back keeps the cell names
  s1ColData <- subsetColData(es, "s1", parentColData = FALSE)
  s1ColData$score <- seq_len(8)
  subsetColData(es, "s1") <- s1ColData
  expect_equal(subsetColnames(es, "s1"), cells)
  expect_equal(colData(es, subsetName = "s1")$score, 1:8)
  # so a reducedDim with the cell names can be stored without a warning
  umap <- matrix(0, 8, 2, dimnames = list(cells, c("U1", "U2")))
  expect_warning(reducedDim(es, "umap", subsetName = "s1") <- umap,
                 NA)

  # a value without rownames takes the subset's names
  colData(es, subsetName = "s1") <- DataFrame(group = letters[1:8])
  expect_equal(subsetColnames(es, "s1"), cells)
  rowData(es, subsetName = "s1") <- DataFrame(rank = 5:1)
  expect_equal(subsetRownames(es, "s1"), genes)

  # colData with other rownames, or of the wrong size, is an error
  otherCells <- DataFrame(group = letters[1:8], row.names = LETTERS[1:8])
  expect_error(subsetColData(es, "s1") <- otherCells,
               regexp = "rownames of 'value'")
  expect_error(colData(es, subsetName = "s1") <- otherCells,
               regexp = "rownames of 'value'")
  expect_error(subsetColData(es, "s1") <- DataFrame(a = 1:5),
               regexp = "nrow")
  expect_equal(subsetColnames(es, "s1"), cells)
  # rowData with other rownames is an error too, so values meant for other
  # rows aren't stored by position (#100)
  rowData(es, subsetName = "s1") <- DataFrame(rank = 11:15, row.names = genes)
  expect_equal(rowData(es, subsetName = "s1")$rank, 11:15)
  rowMsg <- paste0("The rownames of 'value' must be NULL or the row names ",
                   "of subset 's1', in the same order.")
  otherGenes <- DataFrame(rank = 1:5, row.names = LETTERS[1:5])
  expect_error(subsetRowData(es, "s1") <- otherGenes,
               regexp = rowMsg, fixed = TRUE)
  expect_error(rowData(es, subsetName = "s1") <- otherGenes,
               regexp = rowMsg, fixed = TRUE)
  reordered <- DataFrame(rank = 1:5, row.names = rev(genes))
  expect_error(subsetRowData(es, "s1") <- reordered,
               regexp = rowMsg, fixed = TRUE)
  otherFrame <- data.frame(rank = 1:5, row.names = paste0("x", 1:5))
  expect_error(subsetRowData(es, "s1") <- otherFrame,
               regexp = rowMsg, fixed = TRUE)
  expect_equal(subsetRownames(es, "s1"), genes)
  expect_equal(rowData(es, subsetName = "s1")$rank, 11:15)
  # a value of the wrong size gets the size error, even with rownames
  tooFewGenes <- DataFrame(rank = 1:3, row.names = genes[1:3])
  tooFewCells <- DataFrame(group = letters[1:5], row.names = cells[1:5])
  expect_error(subsetRowData(es, "s1") <- tooFewGenes,
               regexp = "3 rows in value to replace 5")
  expect_error(subsetColData(es, "s1") <- tooFewCells,
               regexp = "nrow")
  # the colData message names the subset's column names
  expect_error(subsetColData(es, "s1") <- otherCells,
               regexp = paste0("The rownames of 'value' must be ",
                               "NULL or the column names of ",
                               "subset 's1', in the same order."),
               fixed = TRUE)
  # a subset without row names has none to check against
  unnamed <- ExperimentSubset(list(counts = matrix(1:20, nrow = 5)))
  unnamed <- createSubset(unnamed, "s1", rows = 1:3, cols = 1:2)
  rowData(unnamed, subsetName = "s1") <- otherGenes[1:3, , drop = FALSE]
  expect_equal(rowData(unnamed, subsetName = "s1")$rank, 1:3)
  expect_null(subsetRownames(unnamed, "s1"))

  # with the parent's data, the result has the subset's renamed names
  subsetColnames(es, "s1") <- paste0("cell", 1:8)
  subsetRownames(es, "s1") <- paste0("gene", 1:5)
  s1ColData <- subsetColData(es, "s1", parentColData = TRUE)
  s1RowData <- subsetRowData(es, "s1", parentRowData = TRUE)
  expect_equal(rownames(s1ColData), paste0("cell", 1:8))
  expect_equal(rownames(s1RowData), paste0("gene", 1:5))
})

test_that("Subsets of subsets use the right spatial coordinates", {
  spots <- paste0("spot", 1:30)
  counts <- matrix(seq_len(600), nrow = 20,
                   dimnames = list(paste0("gene", 1:20), spots))
  coords <- cbind(x = as.numeric(1:30), y = as.numeric(1:30) * 10)
  spe <- SpatialExperiment(assays = list(counts = counts),
                           sample_id = rep(c("A", "B"), each = 15),
                           spatialCoords = coords)
  es <- ExperimentSubset(spe)
  es <- createSubset(es, "s1", rows = 1:10, cols = 11:20)
  es <- createSubset(es, "s2", rows = 1:5, cols = 4:8, parentAssay = "s1")

  expect_equal(subsetColnames(es, "s2"), spots[14:18])
  expect_equal(unname(subsetSpatialCoords(es, "s2")[, "x"]),
               as.numeric(14:18))
  expect_equal(colData(es, subsetName = "s2")$sample_id,
               c("A", "A", "B", "B", "B"))
})

test_that("Subsets of subsets use the right rowLinks", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(seq_len(100), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:10)))
  tse <- TreeSummarizedExperiment(assays = list(counts = counts),
                                  rowTree = tinyTree)
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 3:8, cols = 1:10)
  es <- createSubset(es, "s2", rows = 2:4, cols = 1:5, parentAssay = "s1")

  links <- subsetRowLinks(es, "s2", parentRowLinkData = TRUE)
  expect_equal(links$nodeLab, rowLinks(tse)$nodeLab[4:6])
})

test_that("Every Subset* class is an ExperimentSubset (#5)", {
  counts <- matrix(seq_len(60), nrow = 6,
                   dimnames = list(paste0("gene", 1:6), paste0("cell", 1:10)))
  se <- SummarizedExperiment(assays = list(counts = counts))
  rse <- as(se, "RangedSummarizedExperiment")
  sce <- SingleCellExperiment(assays = list(counts = counts))
  tse <- TreeSummarizedExperiment(assays = list(counts = counts))
  spe <- SpatialExperiment(assays = list(counts = counts))
  inputs <- list(se = se, rse = rse, sce = sce, tse = tse, spe = spe,
                 list = list(counts = counts))
  expectedClasses <- c(se = "SubsetSummarizedExperiment",
                       rse = "SubsetRangedSummarizedExperiment",
                       sce = "SubsetSingleCellExperiment",
                       tse = "SubsetTreeSummarizedExperiment",
                       spe = "SubsetSpatialExperiment",
                       list = "SubsetSingleCellExperiment")
  for (name in names(inputs)) {
    es <- ExperimentSubset(inputs[[name]])
    expect_equal(class(es)[1], expectedClasses[[name]],
                 info = name)
    expect_true(is(es, "ExperimentSubset"), info = name)
  }

  # the issue's case: a SubsetSpatialExperiment isn't a
  # SubsetSingleCellExperiment, but it is an ExperimentSubset
  expect_false(is(ExperimentSubset(spe),
                  "SubsetSingleCellExperiment"))
  expect_false(is(sce, "ExperimentSubset"))
  expect_false(is(se, "ExperimentSubset"))
  expect_false(is(spe, "ExperimentSubset"))

  # a new Subset* class must be added to the union in allClasses.R
  packageClasses <- getClasses(asNamespace("ExperimentSubset"))
  subsetClasses <- grep("^Subset", packageClasses, value = TRUE)
  expect_length(subsetClasses, 5)
  for (subsetClass in subsetClasses) {
    expect_true(extends(subsetClass, "ExperimentSubset"),
                info = subsetClass)
  }
})

test_that("The package defines the same S4 methods (#36)", {
  # one line per method, "<generic>,<signature>(<arguments>)", with the
  # signature as in the help aliases. A change to how methods are defined,
  # such as looping over the classes, must not add, drop or retype any of
  # them, or change their arguments or defaults
  ns <- asNamespace("ExperimentSubset")
  argumentText <- function(method) {
    # a method with arguments its generic lacks is wrapped in .local()
    arguments <- formals(unRematchDefinition(method))
    defaults <- vapply(arguments, function(argument) {
      if (identical(argument, quote(expr = ))) {
        return("")
      }
      paste0(" = ", paste(deparse(argument), collapse = ""))
    }, character(1))
    paste0(names(arguments), defaults, collapse = ", ")
  }
  methodNames <- character(0)
  for (generic in as.character(getGenerics(where = ns))) {
    methodList <- findMethods(generic, where = ns)
    methodNames <- c(
      methodNames,
      paste0(generic, ",", gsub("#", ",", names(methodList)), "(",
             vapply(methodList, argumentText, character(1)), ")")
    )
  }
  # radix sorts in the C locale, so the order is the same on every machine
  expect_snapshot(writeLines(sort(methodNames, method = "radix")))
})

test_that("The method loops cover every Subset* class (#36)", {
  esClasses <- ExperimentSubset:::.esClasses
  esSCEClasses <- ExperimentSubset:::.esSCEClasses
  # a new Subset* class must be added to .esClasses as well as the union
  unionMembers <- Filter(function(cls) extends(cls, "ExperimentSubset"),
                         getClasses(asNamespace("ExperimentSubset")))
  unionMembers <- setdiff(unionMembers, "ExperimentSubset")
  expect_setequal(esClasses, unionMembers)
  expect_true(all(esSCEClasses %in% esClasses))
  isSCE <- vapply(esClasses, extends, logical(1), "SingleCellExperiment")
  expect_setequal(esSCEClasses, esClasses[isSCE])
})

test_that(".rdMethods() documents looped methods as roxygen would (#36)", {
  rdMethods <- ExperimentSubset:::.rdMethods
  tags <- rdMethods("subsetDim", "SubsetSummarizedExperiment")
  expect_equal(tags, c(
    "@aliases subsetDim,SubsetSummarizedExperiment-method",
    "@usage \\S4method{subsetDim}{SubsetSummarizedExperiment}(x, subsetName)"
  ))

  # replacement methods, with the value class in the signature
  tags <- rdMethods("colData<-", "SubsetSingleCellExperiment")
  expect_match(tags[1],
               "colData<-,SubsetSingleCellExperiment,DataFrame-method",
               fixed = TRUE)
  expect_match(
    tags[2],
    paste0("\\S4method{colData}{SubsetSingleCellExperiment,DataFrame}",
           "(x, ...) <- value"),
    fixed = TRUE
  )

  # defaults are written out, for each method of each class
  tags <- rdMethods("reducedDim<-", ExperimentSubset:::.esSCEClasses)
  usage <- strsplit(sub("^@usage ", "", tags[2]), "\n\n")[[1]]
  expect_length(usage, 9)
  expect_true(all(grepl("withDimnames = TRUE", usage, fixed = TRUE)))
  expect_equal(
    usage[1],
    paste0("\\S4method{reducedDim}{SubsetSingleCellExperiment,character}",
           "(x, type, withDimnames = TRUE, ...) <- value")
  )

  # arguments the generic lacks, which S4 wraps in .local()
  tags <- rdMethods("combineCols", "SubsetSummarizedExperiment")
  expect_equal(
    tags[2],
    paste0("@usage \\S4method{combineCols}{SubsetSummarizedExperiment}",
           "(x, ..., delayed = TRUE, fill = NA, use.names = TRUE)")
  )

  # a generic without methods for the classes is an error, not empty docs
  expect_error(rdMethods("subsetDims"),
               regexp = "'generics' includes 'subsetDims', which has no",
               fixed = TRUE)
  expect_error(rdMethods("altExp", "SubsetSummarizedExperiment"),
               regexp = "includes 'altExp', which has no methods",
               fixed = TRUE)
  # so is one missing for some of the classes, which would drop their docs
  expect_error(
    rdMethods("altExp"),
    regexp = paste("no methods for SubsetSummarizedExperiment,",
                   "SubsetRangedSummarizedExperiment."),
    fixed = TRUE
  )

  # defaults with Rd special characters are escaped
  usage <- ExperimentSubset:::.rdUsage(
    "subsetDim", "SubsetSummarizedExperiment",
    function(x, sep = "%s", brace = "{") NULL
  )
  expect_equal(
    usage,
    paste0("\\S4method{subsetDim}{SubsetSummarizedExperiment}",
           "(x, sep = \"\\%s\", brace = \"\\{\")")
  )

  # several generics on one page, by class and then in the given order
  tags <- rdMethods(c("metadata", "metadata<-"),
                    c("SubsetSummarizedExperiment", "SubsetSpatialExperiment"))
  expect_equal(
    strsplit(sub("^@aliases ", "", tags[1]), " ")[[1]],
    c("metadata,SubsetSummarizedExperiment-method",
      "metadata<-,SubsetSummarizedExperiment-method",
      "metadata,SubsetSpatialExperiment-method",
      "metadata<-,SubsetSpatialExperiment-method")
  )
})

# Runs the methods every Subset*Experiment class shares on es, whose main
# assay "counts" has row and column names and at least 5 rows and 6
# columns. Returns es with a subset "s1" and a stored assay "doubled".
checkSharedMethods <- function(es) {
  counts <- as.matrix(assay(es, "counts"))
  es <- createSubset(es, "s1", rows = 2:5, cols = 3:6)
  expect_equal(subsetNames(es), "s1")
  expect_equal(subsetCount(es), 1L)
  expect_equal(subsetDim(es, "s1"), c(4L, 4L))
  expect_equal(subsetRownames(es, "s1"), rownames(counts)[2:5])
  expect_equal(subsetColnames(es, "s1"), colnames(counts)[3:6])
  expect_equal(as.matrix(assay(es, "s1")), counts[2:5, 3:6])

  doubled <- counts[2:5, 3:6] * 2
  es <- setSubsetAssay(es, "s1", doubled, "doubled")
  storedDoubled <- getSubsetAssay(es, "s1", subsetAssayName = "doubled")
  expect_equal(as.matrix(storedDoubled), doubled)
  expect_equal(subsetAssayNames(es), c("s1", "s1/doubled"))
  expect_equal(subsetAssayCount(es), 2L)
  expect_equal(subsetParent(es, "s1/doubled"), list("s1", "counts"))
  expect_output(show(es), "subsets\\(1\\): s1")
  expect_output(subsetSummary(es), "doubled")

  metadata(es, subsetName = "s1") <- list(note = "kept")
  expect_equal(metadata(es, subsetName = "s1")$note, "kept")

  genes <- subsetRownames(es, "s1")
  cells <- subsetColnames(es, "s1")
  rowData(es, subsetName = "s1") <- DataFrame(score = 1:4, row.names = genes)
  expect_equal(rowData(es, subsetName = "s1")$score, 1:4)
  colData(es, subsetName = "s1") <- DataFrame(group = letters[1:4],
                                              row.names = cells)
  expect_equal(colData(es, subsetName = "s1")$group, letters[1:4])
  subsetRowData(es, "s1") <- DataFrame(rank = 4:1, row.names = genes)
  expect_equal(subsetRowData(es, "s1", FALSE)$rank, 4:1)
  subsetColData(es, "s1") <- DataFrame(batch = 1:4, row.names = cells)
  expect_equal(subsetColData(es, "s1", FALSE)$batch, 1:4)
  parentCols <- subsetColData(es, "s1", parentColData = TRUE)
  expect_equal(rownames(parentCols), colnames(counts)[3:6])

  # reducedDims and altExps, which these classes get from SCE
  pca <- matrix(as.numeric(1:8), nrow = 4, dimnames = list(cells, NULL))
  reducedDim(es, "PCA", subsetName = "s1") <- pca
  expect_equal(reducedDim(es, "PCA", subsetName = "s1"), pca)
  expect_equal(reducedDimNames(es, subsetName = "s1"), "PCA")
  expect_equal(names(reducedDims(es, subsetName = "s1")), "PCA")
  altCounts <- matrix(1, 2, 4, dimnames = list(NULL, cells))
  alt <- SingleCellExperiment(list(counts = altCounts))
  altExp(es, "alt", subsetName = "s1") <- alt
  expect_equal(altExpNames(es, subsetName = "s1"), "alt")
  expect_equal(dim(altExp(es, "alt", subsetName = "s1")), c(2L, 4L))
  expect_equal(names(altExps(es, subsetName = "s1")), "alt")

  # access by position or default, and the remaining setters
  expect_equal(reducedDim(es, 1, subsetName = "s1"), pca)
  reducedDim(es, 1, subsetName = "s1") <- pca * 2
  expect_equal(reducedDim(es, "PCA", subsetName = "s1"), pca * 2)
  expect_equal(dim(altExp(es, 1, subsetName = "s1")), c(2L, 4L))
  expect_equal(dim(altExp(es, subsetName = "s1")), c(2L, 4L))
  altExp(es, subsetName = "s1") <- alt
  altExp(es, 1, subsetName = "s1") <- alt
  altExps(es, subsetName = "s1") <- list(first = alt, second = alt)
  expect_equal(altExpNames(es, subsetName = "s1"),
               c("first", "second"))
  altExpNames(es, subsetName = "s1") <- c("x1", "x2")
  expect_equal(altExpNames(es, subsetName = "s1"), c("x1", "x2"))
  tripled <- counts[2:5, 3:6] * 3
  suppressMessages(assay(es, "s1", subsetAssayName = "tripled") <- tripled)
  expect_equal(as.matrix(assay(es, "s1/tripled")), tripled)

  # renaming comes last, since later lookups would see the new names
  subsetRownames(es, "s1") <- paste0("g", 1:4)
  subsetColnames(es, "s1") <- paste0("c", 1:4)
  expect_equal(subsetRownames(es, "s1"), paste0("g", 1:4))
  expect_equal(subsetColnames(es, "s1"), paste0("c", 1:4))
  es
}

test_that("TreeSummarizedExperiment subsets support all methods", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  tse <- TreeSummarizedExperiment(assays = list(counts = counts),
                                  rowTree = tinyTree)
  es <- ExperimentSubset(tse)
  expect_s4_class(es, "SubsetTreeSummarizedExperiment")
  es <- checkSharedMethods(es)

  links <- subsetRowLinks(es, "s1", parentRowLinkData = TRUE)
  expect_equal(links$nodeLab, rowLinks(tse)$nodeLab[2:5])
  # the subset itself stores no links
  expect_null(subsetRowLinks(es, "s1", parentRowLinkData = FALSE))
  expect_null(subsetColLinks(es, "s1", parentColLinkData = FALSE))
  # parentColLinkData = TRUE errors without a column tree (#44)
})

test_that("SpatialExperiment subsets support all methods", {
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(paste0("gene", 1:10),
                                   paste0("spot", 1:6)))
  coords <- cbind(x = as.numeric(1:6), y = as.numeric(1:6) * 10)
  spe <- SpatialExperiment(assays = list(counts = counts),
                           sample_id = rep(c("A", "B"), each = 3),
                           spatialCoords = coords)
  es <- ExperimentSubset(spe)
  expect_s4_class(es, "SubsetSpatialExperiment")
  es <- checkSharedMethods(es)

  spotCoords <- spatialCoords(es, subsetName = "s1")
  expect_equal(unname(spotCoords[, "y"]), c(30, 40, 50, 60))
  expect_equal(subsetSpatialCoords(es, "s1"), spotCoords)
  # the main object's coordinates are unchanged
  expect_equal(spatialCoords(es), spatialCoords(spe))
})

# A SpatialExperiment with six spots in two samples, A and B, and an
# in-memory image for each sample
makeImageSpe <- function() {
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(paste0("gene", 1:10),
                                   paste0("spot", 1:6)))
  image <- SpatialImage(as.raster(matrix(c(0, 0.5, 1, 0.5), nrow = 2)))
  images <- S4Vectors::DataFrame(sample_id = c("A", "B"),
                                 image_id = "lowres",
                                 data = I(list(image, image)),
                                 scaleFactor = c(1, 0.5))
  SpatialExperiment(assays = list(counts = counts),
                    sample_id = rep(c("A", "B"), each = 3),
                    spatialCoords = cbind(x = as.numeric(1:6),
                                          y = as.numeric(1:6) * 10),
                    imgData = images)
}

test_that("subsetImgData returns the images of a subset's samples", {
  es <- ExperimentSubset(makeImageSpe())
  es <- createSubset(es, "sampleB", cols = 4:6)
  es <- createSubset(es, "both", cols = 3:4)
  expect_equal(subsetImgData(es, "sampleB"), imgData(es)[2, ])
  expect_equal(subsetImgData(es, "both"), imgData(es))
  # a subset of a subset
  es <- createSubset(es, "childA", cols = 1, parentAssay = "both")
  expect_equal(subsetImgData(es, "childA"), imgData(es)[1, ])
  # the same images as getSubsetExperiment() carries
  expect_equal(subsetImgData(es, "sampleB"),
               imgData(getSubsetExperiment(es, "sampleB")))
  expect_error(subsetImgData(es, "nope"),
               regexp = "nope subset does not exist")
  # an object without images gives none
  noImages <- makeImageSpe()
  imgData(noImages) <- NULL
  es <- createSubset(ExperimentSubset(noImages), "s1", cols = 1:2)
  expect_equal(nrow(subsetImgData(es, "s1")), 0L)
})

test_that("A subset can store its own spatialCoords", {
  es <- ExperimentSubset(makeImageSpe())
  es <- createSubset(es, "s1", cols = 3:6)
  mainCoords <- spatialCoords(es)
  shifted <- subsetSpatialCoords(es, "s1") + 100
  rownames(shifted) <- NULL

  # stored on the subset; the main object is unchanged
  subsetSpatialCoords(es, "s1") <- shifted
  expect_equal(unname(subsetSpatialCoords(es, "s1")), unname(shifted))
  expect_equal(spatialCoords(es, subsetName = "s1"),
               subsetSpatialCoords(es, "s1"))
  expect_equal(colnames(subsetSpatialCoords(es, "s1")), c("x", "y"))
  expect_equal(spatialCoords(es), mainCoords)

  # a subset made from it sees its coordinates, cut to its spots, also
  # when made from one of its assays
  es <- createSubset(es, "child", cols = 2:3, parentAssay = "s1")
  expect_equal(unname(subsetSpatialCoords(es, "child")),
               unname(shifted[2:3, ]))
  es <- setSubsetAssay(es, "s1", assay(es, "s1") * 2, "doubled")
  es <- createSubset(es, "fromAssay", cols = 4, parentAssay = "s1/doubled")
  expect_equal(unname(subsetSpatialCoords(es, "fromAssay")),
               unname(shifted[4, , drop = FALSE]))

  # the subset's own coordinates follow [ on the main object
  cut <- es[, 2:6]
  expect_equal(unname(subsetSpatialCoords(cut, "s1")), unname(shifted))
  withoutSpot3 <- es[, c(1, 2, 4, 5, 6)]
  expect_equal(unname(subsetSpatialCoords(withoutSpot3, "s1")),
               unname(shifted[2:4, ]))
  # and cbind(), where the first object's subsets keep their spots
  other <- ExperimentSubset(makeImageSpe())
  colnames(other) <- paste0("other", 1:6)
  # SpatialExperiment notes the shared sample_ids
  combined <- suppressMessages(cbind(es, other))
  expect_equal(unname(subsetSpatialCoords(combined, "s1")), unname(shifted))

  # renamed spots rename the coordinates
  renamed <- es
  subsetColnames(renamed, "s1") <- paste0("new", 1:4)
  expect_equal(rownames(subsetSpatialCoords(renamed, "s1")),
               paste0("new", 1:4))
  expect_equal(rownames(spatialCoords(getSubsetExperiment(renamed, "s1"))),
               paste0("new", 1:4))

  # getSubsetExperiment() carries them
  standalone <- getSubsetExperiment(es, "s1")
  expect_equal(unname(spatialCoords(standalone)), unname(shifted))

  # NULL goes back to the main object's coordinates
  subsetSpatialCoords(es, "s1") <- NULL
  expect_equal(subsetSpatialCoords(es, "s1"),
               mainCoords[3:6, , drop = FALSE])
  expect_equal(unname(subsetSpatialCoords(es, "child")),
               unname(mainCoords[4:5, ]))

  # rownames must be NULL or the subset's spot names, in order
  named <- shifted
  rownames(named) <- paste0("spot", 3:6)
  subsetSpatialCoords(es, "s1") <- named
  expect_equal(rownames(subsetSpatialCoords(es, "s1")),
               paste0("spot", 3:6))
  rownames(named) <- paste0("spot", c(4, 3, 5, 6))
  expect_error(subsetSpatialCoords(es, "s1") <- named,
               regexp = paste0("The rownames of 'value' must be NULL or ",
                               "the column names of subset 's1', in the ",
                               "same order."), fixed = TRUE)
})

test_that("subsetSpatialCoords<- checks value", {
  es <- ExperimentSubset(makeImageSpe())
  es <- createSubset(es, "s1", cols = 3:6)
  expect_error(subsetSpatialCoords(es, "s1") <- data.frame(x = 1:4),
               regexp = "'value' must be a numeric matrix or NULL.",
               fixed = TRUE)
  expect_error(subsetSpatialCoords(es, "s1") <- matrix("a", 4, 2),
               regexp = "'value' must be a numeric matrix or NULL.",
               fixed = TRUE)
  expect_error(subsetSpatialCoords(es, "s1") <- matrix(1, 4, 0),
               regexp = paste0("'value' must have one or more columns; use ",
                               "NULL to remove the subset's own ",
                               "coordinates."), fixed = TRUE)
  expect_error(subsetSpatialCoords(es, "s1") <- matrix(1, 3, 2),
               regexp = paste0("'value' must have one row for each of the ",
                               "4 spots in subset 's1'."), fixed = TRUE)
  expect_error(subsetSpatialCoords(es, "nope") <- matrix(1, 4, 2),
               regexp = "nope subset does not exist")
})

test_that("setSubsetExperiment stores changed spatialCoords only", {
  es <- ExperimentSubset(makeImageSpe())
  es <- createSubset(es, "s1", cols = 3:6)
  mainCoords <- spatialCoords(es)

  # unchanged coordinates are not stored: the subset still follows the
  # main object's
  standalone <- getSubsetExperiment(es, "s1")
  expect_no_message(es <- setSubsetExperiment(es, "s1", standalone))
  expect_equal(subsetSpatialCoords(es, "s1"),
               mainCoords[3:6, , drop = FALSE])
  doubled <- es
  spatialCoords(doubled) <- spatialCoords(doubled) * 2
  expect_equal(unname(subsetSpatialCoords(doubled, "s1")),
               unname(mainCoords[3:6, ] * 2))

  # changed coordinates are stored as the subset's own
  spatialCoords(standalone) <- spatialCoords(standalone) + 1
  expect_message(es <- setSubsetExperiment(es, "s1", standalone),
                 regexp = "Subset 's1' now stores its own spatialCoords.",
                 fixed = TRUE)
  expect_equal(unname(subsetSpatialCoords(es, "s1")),
               unname(mainCoords[3:6, ] + 1))
  expect_equal(spatialCoords(es), mainCoords)

  # also when the main object's coordinates have other rownames than its
  # spot names
  es <- createSubset(es, "s2", cols = 1:2)
  namedCoords <- mainCoords
  rownames(namedCoords) <- paste0("other", 1:6)
  spatialCoords(es) <- namedCoords
  standalone <- getSubsetExperiment(es, "s2")
  spatialCoords(standalone) <- spatialCoords(standalone) * 3
  expect_message(es <- setSubsetExperiment(es, "s2", standalone),
                 regexp = "Subset 's2' now stores its own spatialCoords.",
                 fixed = TRUE)
  expect_equal(unname(subsetSpatialCoords(es, "s2")),
               unname(mainCoords[1:2, ] * 3))
  expect_equal(rownames(subsetSpatialCoords(es, "s2")), c("spot1", "spot2"))
})

# A TreeSummarizedExperiment with tinyTree on both rows and columns, and a
# second tree with the same labels on other tips (#35)
makeTreeTse <- function() {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label,
                                   tinyTree$tip.label[1:6]))
  TreeSummarizedExperiment(assays = list(counts = counts),
                           rowTree = tinyTree, colTree = tinyTree)
}
makeOwnTree <- function(tse) {
  tree <- rowTree(tse)
  tree$tip.label <- rev(tree$tip.label)
  tree
}

test_that("A subset can store its own rowTree and colTree", {
  tse <- makeTreeTse()
  ownTree <- makeOwnTree(tse)
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 2:7, cols = 1:4)
  es <- createSubset(es, "s2", rows = 2:4, cols = 1:2, parentAssay = "s1")

  # without trees of their own, subsets use the main object's
  expect_identical(subsetRowTree(es, "s1"), rowTree(tse))
  expect_identical(subsetColTree(es, "s2"), colTree(tse))
  expect_equal(subsetRowLinks(es, "s1")$nodeNum, rowLinks(tse)$nodeNum[2:7])
  expect_equal(subsetColLinks(es, "s2")$nodeNum, colLinks(tse)$nodeNum[1:2])
  expect_null(subsetRowLinks(es, "s1", parentRowLinkData = FALSE))
  expect_null(subsetColLinks(es, "s2", parentColLinkData = FALSE))

  subsetRowTree(es, "s1") <- ownTree
  expect_identical(subsetRowTree(es, "s1"), ownTree)
  links <- subsetRowLinks(es, "s1")
  expect_equal(links$nodeLab, rownames(tse)[2:7])
  expect_equal(unname(links$nodeNum),
               match(rownames(tse)[2:7], ownTree$tip.label))
  expect_equal(rownames(links), rownames(tse)[2:7])
  expect_equal(subsetRowLinks(es, "s1", parentRowLinkData = FALSE), links)
  # the main object and the column tree are unchanged
  expect_identical(rowTree(es), rowTree(tse))
  expect_equal(rowLinks(es)$nodeNum, rowLinks(tse)$nodeNum)
  expect_identical(subsetColTree(es, "s1"), colTree(tse))

  # a subset made from s1 uses s1's tree
  expect_identical(subsetRowTree(es, "s2"), ownTree)
  expect_equal(subsetRowLinks(es, "s2")$nodeNum, links$nodeNum[2:4])
  expect_equal(subsetRowLinks(es, "s2", parentRowLinkData = FALSE)$nodeNum,
               links$nodeNum[2:4])
  sub <- getSubsetExperiment(es, "s2")
  expect_identical(rowTree(sub), ownTree)
  expect_equal(rowLinks(sub)$nodeNum, links$nodeNum[2:4])
  expect_equal(rownames(rowLinks(sub)), rownames(sub))
  expect_identical(colTree(sub), colTree(tse))

  # subsetting the main object keeps the subset's tree
  cut <- es[c(1, 3:10), ]
  expect_identical(subsetRowTree(cut, "s1"), ownTree)
  expect_equal(subsetRowLinks(cut, "s1")$nodeLab, rownames(tse)[3:7])
  # and so does combining it with another object
  other <- createSubset(ExperimentSubset(tse), "o1", rows = 1:3, cols = 1:2)
  otherTree <- rowTree(tse)
  otherTree$tip.label <- otherTree$tip.label[c(2:10, 1)]
  subsetRowTree(other, "o1") <- otherTree
  combined <- rbind(es, other)
  expect_identical(subsetRowTree(combined, "s1"), ownTree)
  expect_equal(subsetRowLinks(combined, "s1")$nodeNum, links$nodeNum)
  expect_identical(subsetRowTree(combined, "o1"), otherTree)
  combined <- cbind(es, other)
  expect_identical(subsetRowTree(combined, "s1"), ownTree)
  expect_equal(subsetRowLinks(combined, "s1")$nodeNum, links$nodeNum)
  expect_identical(subsetRowTree(combined, "o1"), otherTree)

  subsetColTree(es, "s1") <- ownTree
  expect_identical(subsetColTree(es, "s1"), ownTree)
  expect_equal(unname(subsetColLinks(es, "s1")$nodeNum),
               match(colnames(tse)[1:4], ownTree$tip.label))
  expect_identical(colTree(es), colTree(tse))
  cut <- es[, c(1, 3:6)]
  expect_identical(subsetColTree(cut, "s1"), ownTree)
  expect_equal(subsetColLinks(cut, "s1")$nodeLab, colnames(tse)[c(1, 3, 4)])
  subsetColTree(es, "s1") <- NULL
  expect_identical(subsetColTree(es, "s1"), colTree(tse))
  expect_null(subsetColLinks(es, "s1", parentColLinkData = FALSE))

  # NULL goes back to the main object's tree
  subsetRowTree(es, "s1") <- NULL
  expect_identical(subsetRowTree(es, "s1"), rowTree(tse))
  expect_equal(subsetRowLinks(es, "s1")$nodeNum, rowLinks(tse)$nodeNum[2:7])
  expect_identical(subsetRowTree(es, "s1", whichTree = "phylo"),
                   rowTree(tse))
})

test_that("subsetRowTree<- and subsetColTree<- check value", {
  tse <- makeTreeTse()
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 2:7, cols = 1:4)
  expect_error(subsetRowTree(es, "s1") <- list(),
               regexp = "'value' must be a phylo tree or NULL.", fixed = TRUE)
  expect_error(subsetColTree(es, "s1") <- "tree",
               regexp = "'value' must be a phylo tree or NULL.", fixed = TRUE)
  subsetColnames(es, "s1") <- paste0("col", 1:4)
  expect_error(subsetColTree(es, "s1") <- colTree(tse),
               regexp = paste0("Every column name of subset 's1' must be a ",
                               "node label of 'value'. Not found: col1, ",
                               "col2, col3, col4."), fixed = TRUE)
  expect_error(subsetColTree(es, "nope") <- colTree(tse),
               regexp = "nope subset does not exist")
  # a tree missing one of the rows is refused, not used to drop the row
  partTree <- rowTree(tse)
  partTree$tip.label[partTree$tip.label == rownames(tse)[3]] <- "other"
  expect_error(subsetRowTree(es, "s1") <- partTree,
               regexp = paste0("Every rowname of subset 's1' must be a node ",
                               "label of 'value'. Not found: ",
                               rownames(tse)[3], "."), fixed = TRUE)
  expect_equal(nrow(getSubsetAssay(es, "s1")), 6)
  # rows are linked by label, so each must label only one node
  repeatedTree <- rowTree(tse)
  repeatedTree$node.label[1] <- rownames(tse)[3]
  expect_error(subsetRowTree(es, "s1") <- repeatedTree,
               regexp = paste0("Each rowname of subset 's1' must be the label ",
                               "of only one node of 'value'. Repeated: ",
                               rownames(tse)[3], "."), fixed = TRUE)
  subsetRownames(es, "s1") <- paste0("row", 1:6)
  expect_error(subsetRowTree(es, "s1") <- rowTree(tse),
               regexp = "Not found: row1, row2, row3, row4, row5, row6.",
               fixed = TRUE)
  noNames <- TreeSummarizedExperiment(assays = list(counts = unname(
    assay(tse)
  )))
  noNames <- createSubset(ExperimentSubset(noNames), "s1", rows = 1:3)
  expect_error(subsetRowTree(noNames, "s1") <- rowTree(tse),
               regexp = paste0("Subset 's1' has no rownames to match to the ",
                               "node labels of 'value'."), fixed = TRUE)
  expect_error(subsetRowTree(es, "nope") <- rowTree(tse),
               regexp = "nope subset does not exist")
  expect_error(subsetRowLinks(es, "s1", parentRowLinkData = "TRUE"),
               regexp = "'parentRowLinkData' must be TRUE or FALSE.",
               fixed = TRUE)
  expect_error(subsetColLinks(es, "s1", parentColLinkData = NA),
               regexp = "'parentColLinkData' must be TRUE or FALSE.",
               fixed = TRUE)
  expect_error(subsetColTree(es, "nope"),
               regexp = "nope subset does not exist")
})

test_that("setSubsetExperiment stores changed trees only", {
  tse <- makeTreeTse()
  ownTree <- makeOwnTree(tse)
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 2:7, cols = 1:4)

  sub <- getSubsetExperiment(es, "s1")
  expect_no_message(es <- setSubsetExperiment(es, "s1", sub))
  expect_null(subsetRowLinks(es, "s1", parentRowLinkData = FALSE))

  rowTree(sub) <- ownTree
  expect_message(es <- setSubsetExperiment(es, "s1", sub),
                 "Subset 's1' now stores its own rowTree.", fixed = TRUE)
  expect_identical(subsetRowTree(es, "s1"), ownTree)
  expect_equal(subsetRowLinks(es, "s1", parentRowLinkData = FALSE)$nodeNum,
               rowLinks(sub)$nodeNum)
  expect_identical(rowTree(es), rowTree(tse))
  expect_null(subsetColLinks(es, "s1", parentColLinkData = FALSE))
  # the subset's own tree comes back unchanged
  expect_no_message(
    es <- setSubsetExperiment(es, "s1", getSubsetExperiment(es, "s1"))
  )

  sub <- getSubsetExperiment(es, "s1")
  colTree(sub) <- ownTree
  expect_message(es <- setSubsetExperiment(es, "s1", sub),
                 "Subset 's1' now stores its own colTree.", fixed = TRUE)
  expect_identical(subsetColTree(es, "s1"), ownTree)

  # rows renamed in the subset still link by node label
  subsetRownames(es, "s1") <- paste0("row", 1:6)
  subsetRowTree(es, "s1") <- NULL
  sub <- getSubsetExperiment(es, "s1")
  sub <- changeTree(sub, rowTree = ownTree,
                    rowNodeLab = rowLinks(sub)$nodeLab)
  expect_message(es <- setSubsetExperiment(es, "s1", sub),
                 "Subset 's1' now stores its own rowTree.", fixed = TRUE)
  links <- subsetRowLinks(es, "s1")
  expect_equal(links$nodeLab, rownames(tse)[2:7])
  expect_equal(rownames(links), paste0("row", 1:6))
  expect_identical(subsetRowTree(es, "s1"), ownTree)

  # a removed tree can't be stored, and the subset keeps its tree
  sub <- getSubsetExperiment(es, "s1")
  rowTree(sub) <- NULL
  expect_message(es <- setSubsetExperiment(es, "s1", sub),
                 paste0("Subset 's1' keeps its rowTree; a subset always ",
                        "uses its own tree, a parent's or the main ",
                        "object's."), fixed = TRUE)
  expect_identical(subsetRowTree(es, "s1"), ownTree)

  # an object with two row trees can't be stored
  subsetRowTree(es, "s1") <- NULL
  sub <- getSubsetExperiment(es, "s1")
  ownSub <- changeTree(sub, rowTree = ownTree,
                       rowNodeLab = rowLinks(sub)$nodeLab)
  twoTrees <- rbind(sub[1:3, ], ownSub[4:6, ])
  expect_error(setSubsetExperiment(es, "s1", twoTrees),
               regexp = paste0("Subset 's1' can store only a single rowTree ",
                               "with a node label for each of its rownames ",
                               "that labels only one node."), fixed = TRUE)
  expect_identical(subsetRowTree(es, "s1"), rowTree(tse))
})

test_that("setSubsetExperiment checks trees first and keeps a child linked", {
  tse <- makeTreeTse()
  ownTree <- makeOwnTree(tse)
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 2:7, cols = 1:4)
  # nothing is stored, or announced, when either tree can't be stored
  sub <- getSubsetExperiment(es, "s1")
  sub <- changeTree(sub, rowTree = ownTree,
                    rowNodeLab = rowLinks(sub)$nodeLab)
  twoColTrees <- cbind(sub[, 1:2],
                       changeTree(sub[, 3:4], colTree = ownTree,
                                  colNodeLab = colnames(sub)[3:4]))
  expect_no_message(
    expect_error(setSubsetExperiment(es, "s1", twoColTrees),
                 regexp = "can store only a single colTree", fixed = TRUE)
  )
  # nor a tree with a label on more than one node of those the rows use
  repeatedTree <- ownTree
  repeatedTree$node.label[1] <- rownames(sub)[2]
  repeatedSub <- suppressWarnings(
    changeTree(sub, rowTree = repeatedTree, rowNodeLab = rownames(sub))
  )
  expect_error(setSubsetExperiment(es, "s1", repeatedSub),
               regexp = paste0("Subset 's1' can store only a single rowTree ",
                               "with a node label for each of its rownames ",
                               "that labels only one node."), fixed = TRUE)

  # a subset made from s1 keeps using s1's tree through a round trip
  subsetRowTree(es, "s1") <- ownTree
  es <- createSubset(es, "s2", rows = 2:4, cols = 1:2, parentAssay = "s1")
  expect_no_message(
    es <- setSubsetExperiment(es, "s2", getSubsetExperiment(es, "s2"))
  )
  # s2 stored no tree of its own, so it follows s1 back to the main tree
  subsetRowTree(es, "s1") <- NULL
  expect_identical(subsetRowTree(es, "s2"), rowTree(tse))
})

test_that("setSubsetExperiment keeps following a main object's two trees", {
  tse <- makeTreeTse()
  ownTree <- makeOwnTree(tse)
  second <- changeTree(tse[6:10, ], rowTree = ownTree,
                       rowNodeLab = rownames(tse)[6:10])
  twoTrees <- rbind(tse[1:5, ], second)
  expect_length(rowTree(twoTrees, whichTree = NULL), 2)
  es <- ExperimentSubset(twoTrees)
  es <- createSubset(es, "s1", rows = 1:3)
  expect_no_message(
    es <- setSubsetExperiment(es, "s1", getSubsetExperiment(es, "s1"))
  )
  expect_null(subsetRowLinks(es, "s1", parentRowLinkData = FALSE))
  expect_identical(subsetRowTree(es, "s1", whichTree = 2), ownTree)
  # rows of the second tree first, so [ puts that tree first
  es <- createSubset(es, "s2", rows = c(8, 1))
  expect_no_message(
    es <- setSubsetExperiment(es, "s2", getSubsetExperiment(es, "s2"))
  )
  expect_null(subsetRowLinks(es, "s2", parentRowLinkData = FALSE))
})

test_that("Subset spatialData getters and setter are defunct", {
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(paste0("gene", 1:10),
                                   paste0("spot", 1:6)))
  spe <- SpatialExperiment(assays = list(counts = counts),
                           sample_id = rep(c("A", "B"), each = 3),
                           spatialCoords = cbind(x = 1:6, y = 1:6))
  # SpatialExperiment's own deprecation note is a message
  suppressMessages(spatialData(spe) <- DataFrame(region = letters[1:6]))
  es <- ExperimentSubset(spe)
  es <- createSubset(es, "s1", cols = 2:5)

  # the getters fail, pointing to subsetColData(), with no warning (#71)
  expect_warning(
    expect_error(
      subsetSpatialData(es, "s1", parentSpatialData = TRUE),
      "defunct.*subsetColData"
    ),
    NA
  )
  expect_warning(
    expect_error(
      spatialData(es, subsetName = "s1", parentSpatialData = TRUE),
      "defunct.*subsetColData"
    ),
    NA
  )
  expect_error(subsetSpatialData(es, "s1"), "defunct")
  expect_error(spatialData(es, subsetName = "s1"), "defunct")
  # before any check of subsetName, as for the setter
  for (bad in list("s9", NULL, NA, 1, c("s1", "s1"))) {
    info <- deparse(bad)
    expect_warning(
      expect_error(subsetSpatialData(es, bad), "defunct", info = info),
      NA
    )
    expect_warning(
      expect_error(spatialData(es, subsetName = bad), "defunct",
                   info = info),
      NA
    )
  }
  # the main object's spatialData is SpatialExperiment's, with no warning
  expect_warning(region <- suppressMessages(spatialData(es))$region, NA)
  expect_equal(region, letters[1:6])

  # the setter fails clearly, for both kinds of data frame
  expect_error(
    subsetSpatialData(es, "s1") <- data.frame(region = letters[1:4]),
    "defunct"
  )
  expect_error(
    subsetSpatialData(es, "s1") <- DataFrame(region = letters[1:4]),
    "defunct"
  )
  # and for a subset given by number
  expect_error(
    subsetSpatialData(es, 1) <- data.frame(region = letters[1:4]),
    "defunct"
  )
})

test_that("reducedDim with subsetName works without a type", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  pca <- matrix(1, nrow = 4, ncol = 2)
  reducedDim(es, "PCA", subsetName = "s1") <- pca
  expect_equal(dim(reducedDim(es, subsetName = "s1")), c(4L, 2L))
  # without a type, the setter replaces the first reducedDim
  reducedDim(es, subsetName = "s1") <- pca * 2
  expect_equal(unname(reducedDim(es, "PCA", subsetName = "s1")),
               pca * 2)
})

test_that("reducedDim on the main object works without a type", {
  # (#77) each class with reducedDims, getter and setter, no subsetName
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  objects <- list(
    sce = SingleCellExperiment(list(counts = counts)),
    spe = SpatialExperiment(assays = list(counts = counts),
                            spatialCoords = cbind(x = 1:6, y = 1:6)),
    tse = TreeSummarizedExperiment(assays = list(counts = counts),
                                   rowTree = tinyTree)
  )
  pca <- matrix(as.numeric(seq_len(12)), nrow = 6, ncol = 2)
  for (name in names(objects)) {
    es <- ExperimentSubset(objects[[name]])
    expect_s4_class(es, paste0("Subset", class(objects[[name]])))
    reducedDim(es, "PCA") <- pca
    reducedDim(es, "UMAP") <- pca * 10
    # without a type, the getter returns the first reducedDim
    expect_equal(unname(reducedDim(es)), pca, info = name)
    # without a type, the setter replaces the first reducedDim
    reducedDim(es) <- pca * 2
    expect_equal(reducedDimNames(es), c("PCA", "UMAP"),
                 info = name)
    expect_equal(unname(reducedDim(es, "PCA")), pca * 2,
                 info = name)
    expect_equal(unname(reducedDim(es, "UMAP")), pca * 10,
                 info = name)
  }
})

# (#26) a plain SCE, SpE and TreeSE with 10 genes and 6 cells
makeReducedDimObjects <- function() {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  list(
    sce = SingleCellExperiment(list(counts = counts)),
    spe = SpatialExperiment(assays = list(counts = counts),
                            spatialCoords = cbind(x = 1:6, y = 1:6)),
    tse = TreeSummarizedExperiment(assays = list(counts = counts),
                                   rowTree = tinyTree)
  )
}

test_that("reducedDims<- is SingleCellExperiment's generic", {
  # (#26) a package generic of the same name masked SCE's
  expect_equal(attr(ExperimentSubset::`reducedDims<-`, "package"),
               "SingleCellExperiment")
})

test_that("reducedDims<- takes withDimnames", {
  # (#26) the package generic had no withDimnames and no ...
  objects <- makeReducedDimObjects()
  pca <- matrix(as.numeric(seq_len(12)), nrow = 6, ncol = 2)
  subsetPca <- pca[2:4, ]
  for (name in names(objects)) {
    plain <- objects[[name]]
    expect_no_error(
      reducedDims(plain, withDimnames = FALSE) <- list(PCA = pca)
    )
    expect_equal(unname(reducedDim(plain, "PCA")), pca,
                 info = name)

    es <- ExperimentSubset(objects[[name]])
    es <- createSubset(es, "s1", rows = 1:5, cols = 2:4)
    expect_no_error(
      reducedDims(es, withDimnames = FALSE) <- list(PCA = pca)
    )
    expect_equal(unname(reducedDim(es, "PCA")), pca, info = name)
    expect_no_error(
      reducedDims(es, withDimnames = FALSE, subsetName = "s1") <-
        list(UMAP = subsetPca)
    )
    expect_equal(reducedDimNames(es, subsetName = "s1"), "UMAP",
                 info = name)
    expect_equal(
      unname(reducedDim(es, "UMAP", subsetName = "s1")), subsetPca,
      info = name
    )
    # the main object's reducedDims are unchanged
    expect_equal(reducedDimNames(es), "PCA", info = name)
  }
})

test_that("reducedDims<- needs subsetName by name", {
  # (#26) the old generic took subsetName second; that is now withDimnames
  objects <- makeReducedDimObjects()
  subsetPca <- matrix(as.numeric(seq_len(6)), nrow = 3, ncol = 2)
  for (name in names(objects)) {
    es <- ExperimentSubset(objects[[name]])
    es <- createSubset(es, "s1", rows = 1:5, cols = 2:4)
    expect_error(
      reducedDims(es, "s1") <- list(PCA = subsetPca),
      "name the subset with subsetName =", info = name
    )
    expect_equal(reducedDimNames(es, subsetName = "s1"),
                 character(0), info = name)
  }
})

test_that("reducedDims<- on a plain SCE ignores subsetName", {
  # (#26) as for altExps<-: SingleCellExperiment's method drops it
  sce <- makeReducedDimObjects()$sce
  pca <- matrix(as.numeric(seq_len(12)), nrow = 6, ncol = 2)
  reducedDims(sce, subsetName = "s1") <- list(PCA = pca)
  expect_equal(reducedDimNames(sce), "PCA")
  expect_equal(unname(reducedDim(sce, "PCA")), pca)
})

test_that("reducedDimNames() takes only subsetName, by name", {
  # (#82) other arguments, or a subset name by position, were dropped
  objects <- makeReducedDimObjects()
  mainPca <- matrix(as.numeric(seq_len(12)), nrow = 6, ncol = 2)
  subsetPca <- matrix(as.numeric(seq_len(6)), nrow = 3, ncol = 2)
  for (name in names(objects)) {
    es <- ExperimentSubset(objects[[name]])
    es <- createSubset(es, "s1", rows = 1:5, cols = 2:4)
    reducedDim(es, "MAIN") <- mainPca
    reducedDim(es, "PCA", subsetName = "s1") <- subsetPca
    expect_error(reducedDimNames(es, "s1"),
                 "name the subset with subsetName =", info = name)
    expect_error(reducedDimNames(es, foo = 1),
                 "takes only 'x' and 'subsetName'", info = name)
    expect_error(reducedDimNames(es, subsetName = "s1", foo = 1),
                 "takes only 'x' and 'subsetName'", info = name)
    expect_error(
      reducedDimNames(es, subsetName = "s1", subsetName = "s1"),
      "takes one 'subsetName'", info = name
    )
    # an empty name can't be given as subsetName =
    expect_error(reducedDimNames(es, character(0)),
                 "takes only 'x' and 'subsetName'", info = name)
    # calls without other arguments are unchanged
    expect_equal(reducedDimNames(es), "MAIN", info = name)
    expect_equal(reducedDimNames(es, subsetName = "s1"), "PCA",
                 info = name)
  }
  # a plain SCE has no subsets, so say that rather than how to name one
  sce <- objects$sce
  expect_error(reducedDimNames(sce, "s1"), "which has no subsets")
  expect_equal(reducedDimNames(sce), character(0))
})

test_that("subsetName on a plain SCE says it has no subsets", {
  # (#82) .isSubset() failed in subsetNames() dispatch for these objects
  sce <- makeReducedDimObjects()$sce
  reducedDim(sce, "PCA") <- matrix(as.numeric(seq_len(12)), nrow = 6)
  expect_error(reducedDimNames(sce, subsetName = "s1"),
               "which has no subsets")
  expect_error(reducedDimNames(sce, subsetName = "s1") <- "X",
               "which has no subsets")
  expect_error(reducedDimNames(sce, "s1") <- "X",
               "which has no subsets")
  # without subsetName, the main object is unchanged
  expect_equal(reducedDimNames(sce), "PCA")
})

test_that("reducedDims and their names check the subset name", {
  # (#26) each class's methods, not only the last file in Collate
  objects <- makeReducedDimObjects()
  subsetPca <- matrix(as.numeric(seq_len(6)), nrow = 3, ncol = 2)
  for (name in names(objects)) {
    es <- ExperimentSubset(objects[[name]])
    es <- createSubset(es, "s1", rows = 1:5, cols = 2:4)
    reducedDims(es, subsetName = "s1") <- list(PCA = subsetPca)
    reducedDimNames(es, subsetName = "s1") <- "renamed"
    expect_equal(reducedDimNames(es, subsetName = "s1"), "renamed",
                 info = name)
    expect_equal(reducedDimNames(es), character(0), info = name)
    expect_error(
      reducedDims(es, subsetName = "nope") <- list(PCA = subsetPca),
      "nope subset does not exist", info = name
    )
    expect_error(
      reducedDimNames(es, subsetName = "nope"),
      "nope subset does not exist", info = name
    )
    expect_error(
      reducedDimNames(es, subsetName = "nope") <- "renamed",
      "nope subset does not exist", info = name
    )
  }
})

test_that("Links of a subset keep its names", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  # a row tree only, so the main object has no column links
  tse <- TreeSummarizedExperiment(assays = list(counts = counts),
                                  rowTree = tinyTree)
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 2:5, cols = 1:3)
  links <- subsetRowLinks(es, "s1", parentRowLinkData = TRUE)
  expect_equal(rownames(links), tinyTree$tip.label[2:5])
  expect_null(subsetColLinks(es, "s1", parentColLinkData = TRUE))
})

test_that("withDimnames, withColData and use.names reach SCE", {
  # names set on the object, not on the stored matrix, so the arguments
  # change what comes back
  sce <- SingleCellExperiment(list(counts = matrix(1, 4, 3)))
  rownames(sce) <- paste0("gene", 1:4)
  colnames(sce) <- paste0("cell", 1:3)
  small <- ExperimentSubset(sce)
  expect_null(rownames(assay(small, "counts", withDimnames = FALSE)))
  # SingleCellExperiment keeps row names here; SummarizedExperiment drops them
  se <- SummarizedExperiment(list(counts = matrix(1, 4, 3)))
  rownames(se) <- paste0("gene", 1:4)
  seRowData <- rowData(ExperimentSubset(se), use.names = FALSE)
  expect_null(rownames(seRowData))

  es <- ExperimentSubset(sce_chcl)
  counts <- assay(es, "counts")
  # values with other dimnames are accepted when withDimnames = FALSE
  renamed <- counts
  rownames(renamed) <- paste0("other", seq_len(nrow(renamed)))
  expect_error(assay(es, "renamed", withDimnames = FALSE) <- renamed,
               NA)
  otherCells <- paste0("other", seq_len(ncol(es)))
  pca <- matrix(1, nrow = ncol(es), ncol = 2,
                dimnames = list(otherCells, NULL))
  expect_warning(reducedDim(es, "PCA", withDimnames = FALSE) <- pca,
                 NA)
  altCounts <- matrix(1, nrow = 2, ncol = ncol(es),
                      dimnames = list(NULL, otherCells))
  alt <- SingleCellExperiment(list(counts = altCounts))
  expect_warning(altExp(es, "alt", withDimnames = FALSE) <- alt, NA)
  altList <- list(alt = alt)
  expect_warning(altExps(es, withDimnames = FALSE) <- altList, NA)

  # and on a subset
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  subsetPca <- pca[1:4, ]
  expect_warning(reducedDim(es, "PCA", subsetName = "s1",
                            withDimnames = FALSE) <- subsetPca,
                 NA)
  storedPca <- reducedDim(es, "PCA", subsetName = "s1", withDimnames = FALSE)
  expect_equal(rownames(storedPca), otherCells[1:4])
})

test_that("Writing back parent rowData or colData stores no copies", {
  sce <- sce_chcl
  colData(sce)$batch <- rep(c("A", "B"), length.out = ncol(sce))
  rowData(sce)$symbol <- rownames(sce)
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)

  s1ColData <- colData(es, subsetName = "s1", parentColData = TRUE)
  s1ColData$score <- 1:4
  expect_message(colData(es, subsetName = "s1") <- s1ColData, NA)
  expect_equal(
    colnames(colData(es, subsetName = "s1", parentColData = FALSE)), "score"
  )
  withParent <- colData(es, subsetName = "s1", parentColData = TRUE)
  expect_equal(sum(colnames(withParent) == "batch"), 1L)

  # a column the user adds with a parent column's name needs unlink (#50)
  own <- colData(es, subsetName = "s1", parentColData = FALSE)
  own$batch <- letters[1:4]
  expect_error(colData(es, subsetName = "s1") <- own,
               "'batch' in subset 's1' is linked to", fixed = TRUE)
  expect_message(colData(es, subsetName = "s1", unlink = TRUE) <- own,
                 regexp = "batch")
  expect_equal(colData(es, subsetName = "s1")$batch, letters[1:4])

  s1RowData <- rowData(es, subsetName = "s1", parentRowData = TRUE)
  s1RowData$rank <- 5:1
  expect_message(rowData(es, subsetName = "s1") <- s1RowData, NA)
  expect_equal(
    colnames(rowData(es, subsetName = "s1", parentRowData = FALSE)), "rank"
  )
})

test_that("A subset's own column hides the main object's (#57)", {
  sce <- simSce
  colData(sce)$score <- 0
  colData(sce)$batch <- rep(c("A", "B"), length.out = ncol(sce))
  rowData(sce)$rank <- 0
  rowData(sce)$symbol <- rownames(sce)
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:8,
                     parentAssay = "counts")
  # different values: stored with unlink, which gives the message (#50)
  expect_message(
    colData(es, subsetName = "s1", unlink = TRUE) <- DataFrame(score = 1:8),
    regexp = "score.*colData of the main object"
  )
  expect_message(
    rowData(es, subsetName = "s1", unlink = TRUE) <- DataFrame(rank = 5:1),
    regexp = "rank.*rowData of the main object"
  )

  # one column, the subset's
  expect_message(
    s1ColData <- colData(es, subsetName = "s1", parentColData = TRUE),
    NA
  )
  expect_equal(colnames(s1ColData), c("batch", "score"))
  expect_equal(s1ColData$score, 1:8)
  expect_equal(s1ColData$batch, colData(sce)$batch[1:8])
  expect_message(
    s1RowData <- rowData(es, subsetName = "s1", parentRowData = TRUE),
    NA
  )
  expect_equal(colnames(s1RowData), c("symbol", "rank"))
  expect_equal(s1RowData$rank, 5:1)

  # writing back keeps the subset's values and leaves out the main object's
  ownCols <- function(es, subsetName) {
    colnames(colData(es, subsetName = subsetName, parentColData = FALSE))
  }
  ownRows <- function(es, subsetName) {
    colnames(rowData(es, subsetName = subsetName, parentRowData = FALSE))
  }
  expect_message(colData(es, subsetName = "s1") <- s1ColData, NA)
  expect_equal(ownCols(es, "s1"), "score")
  expect_equal(colData(es, subsetName = "s1")$score, 1:8)
  expect_equal(colData(es)$score, rep(0, ncol(sce)))
  expect_message(rowData(es, subsetName = "s1") <- s1RowData, NA)
  expect_equal(ownRows(es, "s1"), "rank")
  expect_equal(rowData(es, subsetName = "s1")$rank, 5:1)
  expect_equal(rowData(es)$rank, rep(0, nrow(sce)))

  # the extracted object has the same columns, and stores back the same way
  expect_message(s1 <- getSubsetExperiment(es, "s1"), NA)
  expect_equal(colnames(colData(s1)), c("batch", "score"))
  expect_equal(s1$score, 1:8)
  expect_equal(colnames(rowData(s1)), c("symbol", "rank"))
  expect_equal(rowData(s1)$rank, 5:1)
  expect_message(es <- setSubsetExperiment(es, "s1", s1), NA)
  expect_equal(ownCols(es, "s1"), "score")
  expect_equal(colData(es, subsetName = "s1")$score, 1:8)
  expect_equal(ownRows(es, "s1"), "rank")

  # a subset of a subset: its own column hides s1's and the main object's
  es <- createSubset(es, "s2", cols = 1:4, parentAssay = "s1")
  expect_equal(colData(es, subsetName = "s2")$score, 1:4)
  suppressMessages(
    colData(es, subsetName = "s2", unlink = TRUE) <- DataFrame(score = 11:14)
  )
  s2ColData <- colData(es, subsetName = "s2", parentColData = TRUE)
  expect_equal(colnames(s2ColData), c("batch", "score"))
  expect_equal(s2ColData$score, 11:14)

  # the subset's own can have the main object's values: still one column
  colData(es, subsetName = "s1") <- DataFrame(score = rep(0, 8))
  s1ColData <- colData(es, subsetName = "s1", parentColData = TRUE)
  expect_equal(colnames(s1ColData), c("batch", "score"))
  expect_equal(ownCols(es, "s1"), "score")
  rowData(es, subsetName = "s1") <- DataFrame(rank = rep(0, 5))
  s1RowData <- rowData(es, subsetName = "s1", parentRowData = TRUE)
  expect_equal(colnames(s1RowData), c("symbol", "rank"))

  # integer and double values that are equal count as the same (#50)
  colData(es, subsetName = "s1") <- NULL
  expect_message(
    colData(es, subsetName = "s1") <- DataFrame(score = rep(0L, 8)),
    NA
  )
  expect_equal(ownCols(es, "s1"), character(0))
})

test_that("A main object's repeated column name is checked (#57)", {
  sce <- simSce
  sameScores <- DataFrame(score = rep(0, ncol(sce)))
  otherScores <- DataFrame(score = rep(9, ncol(sce)))
  colData(sce) <- cbind(sameScores, otherScores)
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", cols = 1:8)
  # the second copy differs from the subset's column
  own <- DataFrame(score = rep(0, 8))
  expect_error(colData(es, subsetName = "s1") <- own,
               "'score' in subset 's1' is linked to", fixed = TRUE)
  expect_message(colData(es, subsetName = "s1", unlink = TRUE) <- own,
                 regexp = "score")
  s1ColData <- colData(es, subsetName = "s1", parentColData = TRUE)
  expect_equal(colnames(s1ColData), "score")
})

test_that("SpatialExperiment subsets have one sample_id (#57)", {
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(paste0("gene", 1:10),
                                   paste0("spot", 1:6)))
  spe <- SpatialExperiment(assays = list(counts = counts),
                           sample_id = rep(c("A", "B"), each = 3),
                           spatialCoords = cbind(x = 1:6, y = 1:6))
  es <- ExperimentSubset(spe)
  es <- createSubset(es, "s1", cols = 2:5)
  expect_message(
    s1ColData <- colData(es, subsetName = "s1", parentColData = TRUE),
    NA
  )
  expect_equal(sum(colnames(s1ColData) == "sample_id"), 1L)
  expect_equal(s1ColData$sample_id, c("A", "A", "B", "B"))
  s1 <- getSubsetExperiment(es, "s1")
  expect_equal(sum(colnames(colData(s1)) == "sample_id"), 1L)

  # the main object's current sample_id, not the copy createSubset() made
  colData(es)$sample_id <- rep(c("C", "D"), each = 3)
  expect_message(
    s1ColData <- colData(es, subsetName = "s1", parentColData = TRUE),
    NA
  )
  expect_equal(s1ColData$sample_id, c("C", "C", "D", "D"))
  s1 <- getSubsetExperiment(es, "s1")
  expect_equal(s1$sample_id, c("C", "C", "D", "D"))

  # writing back still works
  s1ColData$group <- letters[1:4]
  suppressMessages(colData(es, subsetName = "s1") <- s1ColData)
  expect_equal(colData(es, subsetName = "s1")$group, letters[1:4])
  s1$group <- letters[5:8]
  es <- suppressMessages(setSubsetExperiment(es, "s1", s1))
  expect_equal(colData(es, subsetName = "s1")$group, letters[5:8])
})

test_that("Subset data setters take NULL or a data.frame", {
  sce <- sce_chcl
  rowData(sce)$symbol <- rownames(sce)
  colData(sce)$batch <- rep(c("A", "B"), length.out = ncol(sce))
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)

  rowData(es, subsetName = "s1") <- data.frame(rank = 5:1)
  expect_equal(rowData(es, subsetName = "s1")$rank, 5:1)
  rowData(es, subsetName = "s1") <- NULL
  expect_equal(ncol(rowData(es, subsetName = "s1", parentRowData = FALSE)),
               0L)
  expect_equal(rowData(es)$symbol, rownames(sce))

  colData(es, subsetName = "s1") <- data.frame(group = letters[1:4])
  expect_equal(colData(es, subsetName = "s1")$group, letters[1:4])
  colData(es, subsetName = "s1") <- NULL
  expect_equal(ncol(colData(es, subsetName = "s1", parentColData = FALSE)),
               0L)
  expect_equal(subsetColnames(es, "s1"), colnames(sce)[1:4])
  expect_equal(colData(es)$batch, colData(sce)$batch)
  # the main object accepts only a DataFrame or NULL, as SummarizedExperiment
  expect_error(colData(es) <- data.frame(a = seq_len(ncol(es))),
               regexp = "DataFrame or NULL")

  # subsetRowData<- and subsetColData<- take the same values (#97)
  subsetRowData(es, "s1") <- DataFrame(rank = 5:1)
  fromDataFrame <- subsetRowData(es, "s1")
  subsetRowData(es, "s1") <- data.frame(rank = 5:1)
  expect_equal(subsetRowData(es, "s1"), fromDataFrame)
  expect_equal(subsetRowData(es, "s1")$rank, 5:1)
  expect_equal(subsetRownames(es, "s1"), rownames(sce)[1:5])
  subsetRowData(es, "s1") <- NULL
  expect_equal(ncol(subsetRowData(es, "s1", parentRowData = FALSE)), 0L)
  subsetColData(es, "s1") <- DataFrame(group = letters[1:4])
  fromDataFrame <- subsetColData(es, "s1")
  subsetColData(es, "s1") <- data.frame(group = letters[1:4])
  expect_equal(subsetColData(es, "s1"), fromDataFrame)
  expect_equal(subsetColData(es, "s1")$group, letters[1:4])
  expect_equal(subsetColnames(es, "s1"), colnames(sce)[1:4])
  subsetColData(es, "s1") <- NULL
  expect_equal(ncol(subsetColData(es, "s1", parentColData = FALSE)), 0L)
  valueMsg <- "'value' must be a DataFrame, a data.frame or NULL."
  expect_error(subsetRowData(es, "s1") <- 1:5, valueMsg,
               fixed = TRUE)
  expect_error(subsetColData(es, "s1") <- 1:4, valueMsg,
               fixed = TRUE)
  expect_error(rowData(es, subsetName = "s1") <- 1:5, valueMsg,
               fixed = TRUE)
})

test_that("colData<- rejects other values in every Subset class", {
  # (#99) other values failed at S4 dispatch, before the package's check
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  se <- SummarizedExperiment(list(counts = counts))
  objects <- list(
    se = se,
    rse = as(se, "RangedSummarizedExperiment"),
    sce = SingleCellExperiment(list(counts = counts)),
    tse = TreeSummarizedExperiment(assays = list(counts = counts),
                                   rowTree = tinyTree),
    spe = SpatialExperiment(assays = list(counts = counts),
                            spatialCoords = cbind(x = 1:6, y = 1:6))
  )
  subsetMsg <- "'value' must be a DataFrame, a data.frame or NULL."
  mainMsg <- "'value' must be a DataFrame or NULL."
  for (name in names(objects)) {
    es <- ExperimentSubset(objects[[name]])
    es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
    mainColData <- colData(es)
    expect_error(colData(es, subsetName = "s1") <- 1:4,
                 subsetMsg, fixed = TRUE, info = name)
    expect_error(colData(es, subsetName = "s1") <- "a",
                 subsetMsg, fixed = TRUE, info = name)
    expect_error(colData(es) <- seq_len(ncol(es)),
                 mainMsg, fixed = TRUE, info = name)
    # a DataFrame or NULL with subsetName still sets the subset's colData,
    # not the main object's
    colData(es, subsetName = "s1") <- DataFrame(group = letters[1:4])
    expect_equal(colData(es, subsetName = "s1")$group,
                 letters[1:4], info = name)
    expect_equal(colData(es), mainColData, info = name)
    colData(es, subsetName = "s1") <- NULL
    # a SpatialExperiment subset keeps its sample_id column
    keptColumns <- if (name == "spe") "sample_id" else character(0)
    expect_equal(colnames(colData(es, subsetName = "s1")),
                 keptColumns, info = name)
    expect_equal(colData(es), mainColData, info = name)
    # a data.frame with subsetName sets the subset's colData too
    colData(es, subsetName = "s1") <- data.frame(group = letters[5:8])
    expect_equal(colData(es, subsetName = "s1")$group,
                 letters[5:8], info = name)
    expect_equal(colData(es), mainColData, info = name)
  }
})

test_that("altExps and reducedDims of a subset pass arguments on", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  cells <- subsetColnames(es, "s1")
  colData(es, subsetName = "s1") <- DataFrame(group = letters[1:4],
                                              row.names = cells)
  altCounts <- matrix(1, nrow = 2, ncol = 4, dimnames = list(NULL, cells))
  altExp(es, "alt", subsetName = "s1") <-
    SingleCellExperiment(list(counts = altCounts))
  withGroup <- altExps(es, subsetName = "s1", withColData = TRUE)
  expect_equal(colData(withGroup$alt)$group, letters[1:4])
  withoutGroup <- altExps(es, subsetName = "s1")
  expect_null(colData(withoutGroup$alt)$group)

  pca <- matrix(1, nrow = 4, ncol = 2,
                dimnames = list(paste0("other", 1:4), NULL))
  reducedDim(es, "PCA", subsetName = "s1", withDimnames = FALSE) <- pca
  storedPcas <- reducedDims(es, subsetName = "s1", withDimnames = FALSE)
  expect_equal(rownames(storedPcas$PCA), paste0("other", 1:4))
})

test_that("Subset getters use renamed names", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  tse <- TreeSummarizedExperiment(assays = list(counts = counts),
                                  rowTree = tinyTree)
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 2:5, cols = 1:3)
  subsetRownames(es, "s1") <- paste0("g", 1:4)
  links <- subsetRowLinks(es, "s1", parentRowLinkData = TRUE)
  expect_equal(rownames(links), paste0("g", 1:4))
})

test_that("subsetParent lists each parent up to the main assay", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:10, cols = 1:10)
  es <- createSubset(es, "s2", rows = 1:5, cols = 1:5, parentAssay = "s1")
  expect_equal(subsetParent(es, "s2"), list("s1", "counts"))
  es <- setSubsetAssay(es, "s1", assay(es, "s1"), "stored")
  expect_equal(subsetParent(es, "s1/stored"), list("s1", "counts"))
  es <- createSubset(es, "s3", rows = 1:2, cols = 1:2,
                     parentAssay = "s1/stored")
  expect_equal(subsetParent(es, "s3"),
               list("s1/stored", "s1", "counts"))
})

test_that("Subsets see their parent's assays as linked views", {
  es <- ExperimentSubset(sce_chcl)
  assay(es, "logcounts") <- log1p(assay(es, "counts"))
  es <- createSubset(es, "filtered", rows = 1:20, cols = 1:10)
  es <- createSubset(es, "tcells", rows = 1:5, cols = 2:4,
                     parentAssay = "filtered")
  mainLog <- as.matrix(assay(es, "logcounts"))

  # a main assay is linked into every subset under the same name
  filteredLog <- as.matrix(assay(es, "filtered/logcounts"))
  expect_equal(filteredLog, mainLog[1:20, 1:10])
  tcellLog <- as.matrix(assay(es, "tcells", subsetAssayName = "logcounts"))
  expect_equal(tcellLog, mainLog[1:5, 2:4])
  expect_equal(subsetAssayNames(es, "tcells"),
               c("counts", "logcounts"))

  # an assay stored in filtered is linked into tcells
  filteredScaled <- filteredLog * 2
  es <- setSubsetAssay(es, "filtered", filteredScaled, "scaled")
  tcellView <- as.matrix(assay(es, "tcells/scaled"))
  expect_equal(tcellView, filteredScaled[1:5, 2:4])

  # storing over a linked name needs unlink = TRUE
  tcellScaled <- tcellLog + 1
  expect_error(setSubsetAssay(es, "tcells", tcellScaled, "scaled"),
               regexp = "linked to 'filtered/scaled'")
  expect_message(
    es <- setSubsetAssay(es, "tcells", tcellScaled, "scaled", unlink = TRUE),
    regexp = paste0("Subset 'tcells' now stores its own 'scaled', ",
                    "unlinked from 'filtered/scaled'."),
    fixed = TRUE
  )
  expect_equal(as.matrix(assay(es, "tcells/scaled")), tcellScaled)
  # the parent's assay is unchanged
  expect_equal(as.matrix(assay(es, "filtered/scaled")),
               filteredScaled)
  # a subset of tcells sees tcells' own scaled
  es <- createSubset(es, "cd4", rows = 1:2, cols = 1:2,
                     parentAssay = "tcells")
  expect_equal(as.matrix(assay(es, "cd4/scaled")),
               tcellScaled[1:2, 1:2])
  # main assays are linked too
  filteredCounts <- as.matrix(assay(es, "filtered"))
  counts <- filteredCounts
  expect_error(setSubsetAssay(es, "filtered", counts, "logcounts"),
               regexp = "linked to the main assay 'logcounts'")
})

test_that("Sibling subsets can store the same assay name", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  es <- createSubset(es, "s2", rows = 6:10, cols = 5:8)
  s1Norm <- as.matrix(assay(es, "s1")) + 1
  s2Norm <- as.matrix(assay(es, "s2")) + 2
  es <- setSubsetAssay(es, "s1", s1Norm, "norm")
  es <- setSubsetAssay(es, "s2", s2Norm, "norm")

  # a qualified name or subsetAssayName picks one
  expect_equal(as.matrix(assay(es, "s1/norm")), s1Norm)
  s2Stored <- assay(es, "s2", subsetAssayName = "norm")
  expect_equal(as.matrix(s2Stored), s2Norm)
  s1Stored <- getSubsetAssay(es, "s1", subsetAssayName = "norm")
  expect_equal(as.matrix(s1Stored), s1Norm)
  expect_equal(as.matrix(getSubsetAssay(es, "s2/norm")), s2Norm)
  # a bare name means a main assay or a subset
  expect_error(assay(es, "norm"),
               regexp = "stored in subset 's1', 's2'")
  es <- setSubsetAssay(es, "s1", s1Norm, "onlyInS1")
  expect_error(assay(es, "onlyInS1"), regexp = "s1/onlyInS1")
  expect_error(createSubset(es, "s3", 1:2, parentAssay = "norm"),
               regexp = "stored in subset")

  # a qualified parentAssay makes a subset of that stored assay
  es <- createSubset(es, "s3", rows = 1:2, cols = 1:2,
                     parentAssay = "s2/norm")
  expect_equal(subsetRownames(es, "s3"), rownames(sce_chcl)[6:7])
  expect_equal(as.matrix(assay(es, "s3")), s2Norm[1:2, 1:2])
  expect_equal(subsetParent(es, "s3"),
               list("s2/norm", "s2", "counts"))
  expect_true("s2/norm" %in% subsetAssayNames(es))

  # a later sibling storing "norm" doesn't change what s3 points to
  es <- createSubset(es, "s4", rows = 11:15, cols = 9:12)
  es <- setSubsetAssay(es, "s4", as.matrix(assay(es, "s4")), "norm")
  expect_equal(as.matrix(assay(es, "s3")), s2Norm[1:2, 1:2])

  # assay<- with a qualified name stores into that subset
  assay(es, "s1/extra") <- s1Norm
  expect_equal(as.matrix(assay(es, "s1", subsetAssayName = "extra")),
               s1Norm)
})

test_that("A subset's own assay is used by it and its descendants", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "P", rows = 1:5, cols = 1:4)
  es <- createSubset(es, "Q", rows = 1:5, cols = 1:4)
  mainCounts <- as.matrix(assay(es, "counts"))
  pCounts <- as.matrix(assay(es, "P")) + 100
  expect_message(
    es <- setSubsetAssay(es, "P", pCounts, "counts", unlink = TRUE),
    regexp = paste0("Subset 'P' now stores its own 'counts', unlinked ",
                    "from the main assay 'counts'."),
    fixed = TRUE
  )
  # P's primary assay is now its own counts
  expect_equal(as.matrix(assay(es, "P")), pCounts)
  es <- createSubset(es, "C", rows = 1:2, cols = 1:2, parentAssay = "P")
  expect_equal(as.matrix(assay(es, "C")), pCounts[1:2, 1:2])
  expect_equal(as.matrix(assay(es, "C/counts")), pCounts[1:2, 1:2])
  # each name is listed once, own or linked
  expect_equal(subsetAssayNames(es, "C"), assayNames(es))
  # the sibling Q still sees the main counts
  expect_equal(as.matrix(assay(es, "Q")), mainCounts[1:5, 1:4])
})

test_that("assay<- stores linked names only with unlink = TRUE", {
  es <- ExperimentSubset(sce_chcl)
  assay(es, "logcounts") <- log1p(assay(es, "counts"))
  es <- createSubset(es, "filtered", rows = 1:20, cols = 1:10)
  filteredLog <- as.matrix(assay(es, "filtered/logcounts"))
  expect_error(assay(es, "filtered/logcounts") <- filteredLog,
               regexp = "unlink = TRUE")
  expect_no_message(
    expect_error(
      assay(es, "filtered", subsetAssayName = "logcounts") <- filteredLog,
      regexp = "unlink = TRUE"
    )
  )
  expect_message(
    assay(es, "filtered/logcounts", unlink = TRUE) <- filteredLog + 1,
    regexp = paste0("Subset 'filtered' now stores its own 'logcounts', ",
                    "unlinked from the main assay 'logcounts'."),
    fixed = TRUE
  )
  expect_equal(as.matrix(assay(es, "filtered/logcounts")),
               filteredLog + 1)
  plusTwo <- filteredLog + 2
  suppressMessages(assay(es, "filtered", subsetAssayName = "logcounts",
                         unlink = TRUE) <- plusTwo)
  expect_equal(as.matrix(assay(es, "filtered/logcounts")),
               filteredLog + 2)
  expect_output(show(es), "filtered/logcounts")

  # a subset can be made from an assay its parent only links to
  es <- createSubset(es, "fromLinked", rows = 1:3, cols = 1:3,
                     parentAssay = "filtered/counts")
  mainCounts <- as.matrix(assay(es, "counts"))
  expect_equal(as.matrix(assay(es, "fromLinked")),
               mainCounts[1:3, 1:3])
  linkedView <- assay(es, "filtered/counts", withDimnames = FALSE)
  expect_equal(dim(linkedView), c(20L, 10L))

  # arguments that don't fit the call are errors
  expect_error(assay(es, "filtered/x", subsetAssayName = "y") <-
                 filteredLog, regexp = "already names")
  expect_error(assay(es, "counts", unlink = TRUE) <- mainCounts,
               regexp = "only applies")
  expect_error(setSubsetAssay(es, "filtered", filteredLog, ""),
               regexp = "non-empty")
})

test_that("Saved objects whose subsets record bare parents work", {
  # build a subset the way older versions recorded it, with a bare parent
  .subsets <- ExperimentSubset:::.subsets
  `.subsets<-` <- ExperimentSubset:::`.subsets<-`
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  stored <- as.matrix(assay(es, "s1")) + 1
  es <- setSubsetAssay(es, "s1", stored, "stored")
  es <- createSubset(es, "child", rows = 1:2, cols = 1:2,
                     parentAssay = "s1/stored")
  child <- .subsets(es)[["child"]]
  makeAssaySubset <- ExperimentSubset:::AssaySubset
  childRows <- ExperimentSubset:::.rowIndices(child)
  childCols <- ExperimentSubset:::.colIndices(child)
  childData <- ExperimentSubset:::.internalAssay(child)
  oldChild <- makeAssaySubset(subsetName = "child", rowIndices = childRows,
                              colIndices = childCols, parentAssay = "stored",
                              internalAssay = childData)
  subsetList <- .subsets(es)
  subsetList[["child"]] <- oldChild
  .subsets(es) <- subsetList

  expect_equal(as.matrix(assay(es, "child")), stored[1:2, 1:2])
  expect_equal(subsetParent(es, "child"),
               list("stored", "s1", "counts"))
  # the old parent is qualified first, so a new subset can have its assay's
  # name (#153)
  named <- createSubset(es, "stored", rows = 10:20, cols = 10:20)
  expect_equal(as.matrix(assay(named, "child")), stored[1:2, 1:2])
  expect_equal(subsetParent(named, "child"),
               list("s1/stored", "s1", "counts"))
  # a subset of another name qualifies it too
  es <- createSubset(es, "other", rows = 10:20, cols = 10:20)
  expect_equal(as.matrix(assay(es, "child")), stored[1:2, 1:2])
  expect_equal(subsetParent(es, "child"),
               list("s1/stored", "s1", "counts"))
})

test_that("getSubsetAssay reads stored assays in SE and RSE", {
  counts <- matrix(as.numeric(1:20), nrow = 4,
                   dimnames = list(paste0("g", 1:4), paste0("c", 1:5)))
  se <- SummarizedExperiment(list(counts = counts))
  rse <- as(se, "RangedSummarizedExperiment")
  for (object in list(se, rse)) {
    es <- ExperimentSubset(object)
    expect_true(is(es, paste0("Subset", class(object))))
    es <- createSubset(es, "s1", rows = 1:2, cols = 1:3)
    doubled <- counts[1:2, 1:3] * 2
    es <- setSubsetAssay(es, "s1", doubled, "doubled")
    s1Doubled <- getSubsetAssay(es, "s1", subsetAssayName = "doubled")
    expect_equal(as.matrix(s1Doubled), doubled)
  }
})

test_that("Qualified names that don't exist give clear errors", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  s1Counts <- as.matrix(assay(es, "s1"))
  expect_error(assay(es, "s1/none"), regexp = "s1/none")
  expect_error(assay(es, "s1/a/b"), regexp = "s1/a/b")
  expect_error(assay(es, "nope/counts"), regexp = "nope/counts")
  expect_error(assay(es, "s1", subsetAssayName = c("a", "b")),
               regexp = "subsetAssayName")
  # subsetAssayName with an i that isn't a subset name gives the same
  # reason as the setter, not that the subset doesn't exist (#76)
  expect_error(assay(es, "s1/counts", subsetAssayName = "x"),
               regexp = "already names")
  expect_error(assay(es, "counts", subsetAssayName = "x"),
               regexp = "not a subset")
  # a "/" name that isn't "subset/assay" for an existing subset, as for
  # the setter
  expect_error(assay(es, "nope/counts", subsetAssayName = "x"),
               regexp = "existing subset")
  # split at the first "/", as only an assay's name can have one (#153)
  expect_error(assay(es, "s1/a/b", subsetAssayName = "x"),
               regexp = "already names")
  # getSubsetAssay() names its own argument, subsetName, not assay()'s i
  expect_error(getSubsetAssay(es, "counts", subsetAssayName = "x"),
               regexp = "'subsetName' must be")
  expect_error(assay(es, "nope/extra") <- s1Counts,
               regexp = "existing subset")
  expect_error(subsetParent(es, "counts"),
               regexp = "does not exist")
})

test_that("Subset and stored assay names can't contain a slash", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  s1Counts <- as.matrix(assay(es, "s1"))
  expect_error(createSubset(es, "a/b", rows = 1:2), regexp = "/")
  expect_error(setSubsetAssay(es, "s1", s1Counts, "a/b"),
               regexp = "/")
})

test_that("Parent lookups follow .assay() for ambiguous names", {
  sce <- sce_chcl
  colData(sce)$cellIndex <- seq_len(ncol(sce))
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 101:200, cols = 501:600)
  es <- createSubset(es, "t1", rows = 1:10, cols = 1:10)
  # two subsets store an assay named "dup", so a plain "dup" is ambiguous
  # and the parent is named with a qualified name (#2)
  es <- setSubsetAssay(es, "s1", assay(es, "s1"), "dup")
  es <- setSubsetAssay(es, "t1", assay(es, "t1"), "dup")
  expect_error(createSubset(es, "s5", 2:3, 2:3, parentAssay = "dup"),
               regexp = "stored in subset")
  es <- createSubset(es, "s5", rows = 2:3, cols = 2:3, parentAssay = "t1/dup")
  expect_equal(subsetRownames(es, "s5"), rownames(assay(es, "s5")))
  expect_equal(subsetRownames(es, "s5"), rownames(sce)[2:3])

  # renaming the main assay must not break subsets made from it
  assayNames(es)[1] <- "raw"
  t1ColData <- colData(es, subsetName = "t1", parentColData = TRUE)
  expect_equal(t1ColData$cellIndex, 1:10)
})

test_that("Subsets with one row or column keep their dimensions", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "oneRow", rows = 5, cols = 1:10)
  es <- createSubset(es, "oneCol", rows = 1:10, cols = 5)
  expect_equal(dim(assay(es, "oneRow")), c(1L, 10L))
  expect_equal(dim(assay(es, "oneCol")), c(10L, 1L))
  # a subset made from a one-row subset
  es <- createSubset(es, "child", rows = 1, cols = 1:3, parentAssay = "oneRow")
  expect_equal(dim(assay(es, "child")), c(1L, 3L))
})

test_that("setSubsetAssay keeps the subset's row and column names", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:4)
  genes <- subsetRownames(es, "s1")
  cells <- subsetColnames(es, "s1")
  counts <- as.matrix(assay(es, "s1"))

  # input without names: the subset keeps its names, and so does the assay
  es <- setSubsetAssay(es, "s1", unname(counts), "unnamed")
  expect_equal(subsetRownames(es, "s1"), genes)
  expect_equal(subsetColnames(es, "s1"), cells)
  expect_equal(dimnames(assay(es, "s1/unnamed")), list(genes, cells))

  # input with the same names is accepted
  es <- setSubsetAssay(es, "s1", counts, "named")
  expect_equal(subsetColnames(es, "s1"), cells)

  # input with reordered or different names is rejected
  reordered <- counts[, c(2, 1, 3, 4)]
  expect_error(setSubsetAssay(es, "s1", reordered, "reordered"),
               regexp = "inputMatrix")
  renamed <- counts
  rownames(renamed) <- paste0("other", 1:5)
  expect_error(setSubsetAssay(es, "s1", renamed, "renamed"),
               regexp = "inputMatrix")
  # assay<- says it stored the assay only after setSubsetAssay() succeeds
  expect_no_message(
    expect_error(assay(es, "s1", subsetAssayName = "x") <- reordered,
                 regexp = "inputMatrix")
  )
  expect_equal(subsetColnames(es, "s1"), cells)
  expect_message(assay(es, "s1", subsetAssayName = "viaAssay") <- counts,
                 regexp = "Storing assay inside subset 's1'.", fixed = TRUE)
  expect_equal(assay(es, "s1/viaAssay"), counts)

  # a matrix of the wrong size gets a dimension error, not a names error
  expect_error(setSubsetAssay(es, "s1", counts[1:3, ], "small"),
               regexp = "same dimensions")

  # after renaming the subset's cells, its assay round-trips
  subsetColnames(es, "s1") <- paste0("cell", 1:4)
  s1Counts <- assay(es, "s1")
  expect_equal(colnames(s1Counts), paste0("cell", 1:4))
  es <- setSubsetAssay(es, "s1", s1Counts, "roundTrip")
  roundTrip <- assay(es, "s1/roundTrip")
  expect_equal(colnames(roundTrip), paste0("cell", 1:4))

  # assay<- says it stored the assay after saying it unlinked it
  storeMessages <- capture_messages(
    assay(es, "s1", subsetAssayName = "counts", unlink = TRUE) <-
      s1Counts + 1
  )
  expect_equal(storeMessages, c(
    paste0("Subset 's1' now stores its own 'counts', unlinked from the ",
           "main assay 'counts'.\n"),
    "Storing assay inside subset 's1'.\n"
  ))
})

test_that("A subset of a subset round-trips through setSubsetAssay", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "p", rows = 5:8, cols = 3:6)
  es <- createSubset(es, "child", rows = 1:2, cols = 1:2, parentAssay = "p")
  childCounts <- assay(es, "child")
  expect_equal(rownames(childCounts), rownames(sce_chcl)[5:6])
  expect_equal(colnames(childCounts), colnames(sce_chcl)[3:4])
  es <- setSubsetAssay(es, "child", childCounts, "copy")
  childCopy <- assay(es, "child/copy")
  expect_equal(dimnames(childCopy), dimnames(childCounts))
})

test_that("A subset of an object without names takes the input's", {
  sce <- SingleCellExperiment(list(counts = matrix(1, 6, 5)))
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 1:3, cols = 1:2)
  counts <- matrix(2, 3, 2, dimnames = list(paste0("g", 1:3), c("a", "b")))
  es <- setSubsetAssay(es, "s1", counts, "named")
  expect_equal(subsetRownames(es, "s1"), paste0("g", 1:3))
  expect_equal(subsetColnames(es, "s1"), c("a", "b"))
})

test_that("Spaces are removed from a new subset's name", {
  es <- ExperimentSubset(sce_chcl)
  spaced <- "my subset"
  expect_warning(es <- createSubset(es, spaced, 1:5, 1:5),
                 regexp = "Removing spaces")
  expect_equal(subsetNames(es), "mysubset")
  expect_equal(subsetDim(es, "mysubset"), c(5L, 5L))
  es <- setSubsetAssay(es, "mysubset", assay(es, "mysubset"), "stored")
  expect_equal(subsetParent(es, "mysubset/stored"),
               list("mysubset", "counts"))
  # the cleaned name can't overwrite an existing subset
  expect_error(suppressWarnings(createSubset(es, spaced, 1:2, 1:2)),
               regexp = "'mysubset' is already a subset name.",
               fixed = TRUE)
})

test_that("createSubset rejects invalid rows and cols", {
  es <- ExperimentSubset(sce_chcl)
  expect_error(createSubset(es, "s1", rows = -1),
               regexp = "positive whole numbers")
  expect_error(createSubset(es, "s1", rows = c(0, 1, 2)),
               regexp = "positive whole numbers")
  expect_error(createSubset(es, "s1", cols = 1.5),
               regexp = "positive whole numbers")
  expect_error(createSubset(es, "s1", rows = c(1, 1)),
               regexp = "duplicates")
  expect_error(createSubset(es, "s1", cols = c(2, 3, 2)),
               regexp = "duplicates")
  sameGene <- rownames(sce_chcl)[c(1, 1)]
  expect_error(createSubset(es, "s1", rows = sameGene),
               regexp = "duplicates")
  expect_error(createSubset(es, "s1", rows = integer(0)),
               regexp = "at least one")

  # names given for an assay without row or column names
  unnamedSce <- SingleCellExperiment(list(counts = matrix(1, 6, 5)))
  unnamed <- ExperimentSubset(unnamedSce)
  expect_error(createSubset(unnamed, "s1", rows = c("a", "b")),
               regexp = "no row names")
  expect_error(createSubset(unnamed, "s1", cols = "a"),
               regexp = "no column names")
})

test_that("createSubset rejects invalid names", {
  es <- ExperimentSubset(sce_chcl)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:5)
  es <- setSubsetAssay(es, "s1", assay(es, "s1"), "stored")

  expect_error(createSubset(es, c("a", "b"), rows = 1:2),
               regexp = "subsetName")
  expect_error(createSubset(es, NA_character_, rows = 1:2),
               regexp = "subsetName")
  expect_error(createSubset(es, "", rows = 1:2),
               regexp = "subsetName")
  # spaces are removed first, so a name of only spaces is empty
  expect_error(suppressWarnings(createSubset(es, "  ", rows = 1:2)),
               regexp = "subsetName")
  # a subset can't share its name with an assay
  expect_error(createSubset(es, "counts", rows = 1:2),
               regexp = "already an assay name")
  # a stored assay is named "s1/stored", so a subset may be called "stored"
  es <- createSubset(es, "stored", rows = 1:2)
  expect_true("stored" %in% subsetNames(es))
  twoParents <- c("counts", "s1")
  expect_error(createSubset(es, "s2", 1:2, parentAssay = twoParents),
               regexp = "parentAssay")
})

test_that("ExperimentSubset checks the subset argument and lists", {
  withNA <- list(subsetName = "s1", rows = 1:10, cols = NA, parentAssay = NA)
  expect_error(ExperimentSubset(sce_chcl, subset = withNA),
               regexp = "'subset'")
  expect_error(ExperimentSubset(list(matrix(1, 3, 3))),
               regexp = "unnamed assays")

  # leaving out cols and parentAssay keeps all columns and the first assay
  es <- ExperimentSubset(sce_chcl, subset = list(subsetName = "s1",
                                                 rows = 1:10))
  expect_equal(subsetDim(es, "s1"), c(10L, ncol(sce_chcl)))
})

test_that("Unknown subset names give a clear error", {
  es <- ExperimentSubset(sce_chcl)
  # no subsets yet
  expect_error(assay(es, "nope"), regexp = "nope")
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:5)
  expect_error(assay(es, "nope"), regexp = "nope")
  expect_error(getSubsetAssay(es, "nope"), regexp = "nope")
  expect_error(subsetDim(es, "nope"),
               regexp = "nope subset does not exist")
  expect_equal(
    tryCatch(subsetParent(es, "nope"), error = conditionMessage),
    paste0("nope subset does not exist. 'subsetName' must be the name of ",
           "a subset or a \"subset/assay\".")
  )
  expect_error(subsetColnames(es, "nope"),
               regexp = "nope subset does not exist")
  expect_error(subsetRownames(es, "nope"),
               regexp = "nope subset does not exist")
  expect_error(subsetColnames(es, "nope") <- letters[1:5],
               regexp = "nope subset does not exist")
  expect_error(subsetRownames(es, "nope") <- letters[1:5],
               regexp = "nope subset does not exist")
  expect_error(reducedDims(es, subsetName = "nope") <- list(),
               regexp = "nope subset does not exist")
})

test_that("assay<- stores into a subset chosen by its name", {
  es <- ExperimentSubset(sce_chcl)
  # a subset with the same dimensions as the main assay
  es <- createSubset(es, "all")
  counts <- assay(es, "counts")
  suppressMessages(assay(es, "all", subsetAssayName = "copy") <- counts)
  expect_true("all/copy" %in% subsetAssayNames(es))
  expect_false("all" %in% assayNames(es))

  es <- createSubset(es, "s1", rows = 1:5, cols = 1:5)
  expect_error(assay(es, "s1") <- assay(es, "s1"),
               regexp = "is needed to store")
  # subsetAssayName with a name that is not a subset
  s1Counts <- assay(es, "s1")
  expect_error(assay(es, "s1typo", subsetAssayName = "n") <- s1Counts,
               regexp = "not a subset")
})

test_that("Testing createSubset with multiple paramter options", {
  es <- ExperimentSubset(sce_chcl)
  expect_equal(
    tryCatch(createSubset(es, "subset1", rows = 1:5, cols = 1:5,
                          parentAssay = "none"),
             error = conditionMessage),
    paste0("'parentAssay' must be NULL or name an assay, a subset or a ",
           "\"subset/assay\"; 'none' is none of these.")
  )

  #colnames
  es <- createSubset(es, "subset1",
                     rows = c(10, 11, 50, 56, 98, 99, 102, 105, 109, 200),
                     cols = c("CTGCTGTCAGGGTATG", "CAGTCCTTCGGTTAAC"),
                     parentAssay = "counts")
  namedCols <- c("CTGCTGTCAGGGTATG", "CAGTCCTTCGGTTAAC")
  expect_equal(subsetNames(es), "subset1")
  expectSubsetOf(es, "subset1",
                 rows = c(10, 11, 50, 56, 98, 99, 102, 105, 109, 200),
                 cols = match(namedCols, colnames(es)))

  #null rows and null cols
  es <- createSubset(es, "subset2", parentAssay = "counts")
  expect_equal(subsetNames(es), c("subset1", "subset2"))
  expectSubsetOf(es, "subset2", rows = seq_len(nrow(es)),
                 cols = seq_len(ncol(es)))

  # rows or columns given by names that the parent doesn't have
  expect_error(
    createSubset(es, "subset22", rows = c("as", "asd", "asd"),
                 cols = namedCols, parentAssay = "counts"),
    regexp = "Selected rows not available in the specified assay."
  )
  expect_error(
    createSubset(es, "subset22", cols = c("CTGTG", "CAGTCC"),
                 parentAssay = "counts"),
    regexp = "Selected columns not available in the specified assay."
  )
})

test_that("Completing test coverage, move this into relevant places later", {
  es <- ExperimentSubset(sce_chcl)
  expect_warning(
    es <- createSubset(es, "subset 1", rows = c(1:5), cols = (1:5)),
    "Removing spaces from the specified subsetName."
  )
  expect_equal(subsetNames(es), "subset1")

  # a named list of assays gives a SubsetSingleCellExperiment of them
  es <- ExperimentSubset(list(counts = assay(sce_chcl, "counts")))
  expect_s4_class(es, "SubsetSingleCellExperiment")
  expect_equal(assayNames(es), "counts")
  expect_equal(assay(es, "counts"), assay(sce_chcl, "counts"))
  expect_equal(subsetCount(es), 0)
})
# Takes a subset out as a standalone experiment and puts it back unchanged
checkExperimentRoundTrip <- function(object) {
  object$batch <- rep(c("a", "b"), 3)
  es <- ExperimentSubset(object)
  es <- createSubset(es, "s1", rows = 2:5, cols = 2:5)
  sub <- getSubsetExperiment(es, "s1")
  expect_equal(class(sub), class(object))
  expect_equal(dim(sub), c(4L, 4L))
  expect_equal(rownames(sub), subsetRownames(es, "s1"))
  expect_equal(colnames(sub), subsetColnames(es, "s1"))
  expect_equal(as.matrix(assay(sub, "counts")),
               as.matrix(assay(es, "s1")))
  expect_equal(sub$batch, object$batch[2:5])
  # unchanged linked assays and parent columns are not stored
  ownColumns <- colnames(subsetColData(es, "s1", FALSE))
  es <- setSubsetExperiment(es, "s1", sub)
  expect_equal(subsetAssayNames(es), "s1")
  expect_equal(colnames(subsetColData(es, "s1", FALSE)),
               ownColumns)
  invisible(sub)
}

test_that("Subset experiments round-trip for every class", {
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(paste0("gene", 1:10),
                                   paste0("cell", 1:6)))
  se <- SummarizedExperiment(list(counts = counts))
  checkExperimentRoundTrip(se)
  checkExperimentRoundTrip(as(se, "RangedSummarizedExperiment"))
  checkExperimentRoundTrip(SingleCellExperiment(list(counts = counts)))

  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  treeCounts <- counts
  rownames(treeCounts) <- tinyTree$tip.label
  tse <- TreeSummarizedExperiment(assays = list(counts = treeCounts),
                                  rowTree = tinyTree)
  treeSub <- checkExperimentRoundTrip(tse)
  # the tree and links come from the main object
  expect_false(is.null(rowTree(treeSub)))
  expect_equal(rowLinks(treeSub)$nodeLab, rowLinks(tse)$nodeLab[2:5])

  coords <- cbind(x = as.numeric(1:6), y = as.numeric(1:6) * 10)
  spe <- SpatialExperiment(assays = list(counts = counts),
                           sample_id = rep(c("A", "B"), each = 3),
                           spatialCoords = coords)
  spatialSub <- checkExperimentRoundTrip(spe)
  expect_equal(unname(spatialCoords(spatialSub)),
               unname(coords[2:5, ]))
  expect_equal(spatialSub$sample_id, spe$sample_id[2:5])
})

test_that("setSubsetExperiment stores what a tool added", {
  sce <- simSce
  sce$batch <- rep(c("a", "b"), 60)
  rowData(sce)$symbol <- toupper(rownames(sce))
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  sub <- getSubsetExperiment(es, "s1")
  # parent columns are included
  expect_equal(sub$batch, sce$batch[1:10])
  expect_equal(rowData(sub)$symbol, rowData(sce)$symbol[1:20])

  scaled <- as.matrix(assay(sub, "counts")) / 2
  assay(sub, "scaled") <- scaled
  pca <- matrix(as.numeric(1:20), nrow = 10,
                dimnames = list(colnames(sub), c("PC1", "PC2")))
  reducedDim(sub, "PCA") <- pca
  sub$cluster <- rep(1:2, 5)
  rowData(sub)$variable <- rep(c(TRUE, FALSE), 10)
  metadata(sub)$note <- "clustered"
  es <- setSubsetExperiment(es, "s1", sub)

  expect_equal(subsetAssayNames(es), c("s1", "s1/scaled"))
  expect_equal(as.matrix(assay(es, "s1/scaled")), scaled)
  expect_equal(reducedDim(es, "PCA", subsetName = "s1"), pca)
  expect_equal(
    colnames(colData(es, subsetName = "s1", parentColData = FALSE)), "cluster"
  )
  expect_equal(colData(es, subsetName = "s1")$cluster, rep(1:2, 5))
  expect_equal(
    colnames(rowData(es, subsetName = "s1", parentRowData = FALSE)), "variable"
  )
  expect_equal(metadata(es, subsetName = "s1")$note, "clustered")
  # the main object is unchanged
  expect_equal(colnames(colData(es)), "batch")
  expect_equal(assayNames(es), "counts")

  # without parent data only the subset's own columns come back
  own <- getSubsetExperiment(es, "s1", parentData = FALSE)
  expect_equal(colnames(colData(own)), "cluster")
  expect_equal(colnames(rowData(own)), "variable")
  expect_equal(assayNames(own), c("counts", "scaled"))
})

test_that("setSubsetExperiment replaces the subset's own data", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  sub <- getSubsetExperiment(es, "s1")
  assay(sub, "scaled") <- as.matrix(assay(sub, "counts")) / 2
  reducedDim(sub, "PCA") <- matrix(0, nrow = 10, ncol = 2)
  es <- setSubsetExperiment(es, "s1", sub)
  # what is removed from value is removed from the subset
  sub <- getSubsetExperiment(es, "s1")
  assay(sub, "scaled") <- NULL
  reducedDim(sub, "PCA") <- NULL
  es <- setSubsetExperiment(es, "s1", sub)
  expect_equal(subsetAssayNames(es), "s1")
  expect_equal(reducedDimNames(es, subsetName = "s1"), character(0))
})

test_that("Changed linked assays are stored only with unlink", {
  sce <- simSce
  logcounts(sce) <- log1p(counts(sce))
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  sub <- getSubsetExperiment(es, "s1")
  expect_equal(assayNames(sub), c("counts", "logcounts"))
  # unchanged, so not copied
  es <- setSubsetExperiment(es, "s1", sub)
  expect_equal(subsetAssayNames(es), "s1")

  changed <- as.matrix(logcounts(sub)) * 2
  logcounts(sub) <- changed
  expect_error(setSubsetExperiment(es, "s1", sub),
               regexp = "logcounts.*unlink = TRUE")
  expect_message(
    es <- setSubsetExperiment(es, "s1", sub, unlink = TRUE),
    regexp = paste0("Subset 's1' now stores its own 'logcounts', ",
                    "unlinked from the main assay 'logcounts'."),
    fixed = TRUE
  )
  expect_equal(subsetAssayNames(es), c("s1", "s1/logcounts"))
  expect_equal(as.matrix(assay(es, "s1/logcounts")), changed)
  # the main object's logcounts is unchanged
  expect_equal(assay(es, "logcounts"), logcounts(sce))
})

test_that("setSubsetExperiment checks value against the subset", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  sub <- getSubsetExperiment(es, "s1")
  expect_error(setSubsetExperiment(es, "s1", sub[1:5, ]),
               regexp = "dimensions")
  expect_error(setSubsetExperiment(es, "s1", sub[, 10:1]),
               regexp = "colnames")
  expect_error(setSubsetExperiment(es, "s1", sub[20:1, ]),
               regexp = "rownames")
  expect_error(setSubsetExperiment(es, "none", sub),
               regexp = "none")
  expect_error(getSubsetExperiment(es, "none"), regexp = "none")
  se <- SummarizedExperiment(list(counts = counts(sub)))
  expect_error(setSubsetExperiment(es, "s1", se),
               regexp = "SingleCellExperiment")
  # an SCE for a SummarizedExperiment main object
  seEs <- ExperimentSubset(SummarizedExperiment(list(counts = simCounts)))
  seEs <- createSubset(seEs, "s1", rows = 1:20, cols = 1:10)
  expect_error(setSubsetExperiment(seEs, "s1", sub),
               regexp = "must be a SummarizedExperiment")
  bad <- sub
  assay(bad, "a/b") <- counts(sub)
  expect_error(setSubsetExperiment(es, "s1", bad), regexp = "/")
})

test_that("Subset experiments of subsets use the subset's assays", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  scaled <- as.matrix(assay(es, "s1")) / 2
  es <- setSubsetAssay(es, "s1", scaled, "scaled")
  es <- createSubset(es, "s2", rows = 1:5, cols = 1:4,
                     parentAssay = "s1/scaled")
  sub <- getSubsetExperiment(es, "s2")
  # the subset's primary assay comes first
  expect_equal(assayNames(sub), c("scaled", "counts"))
  expect_equal(as.matrix(assay(sub, "scaled")), scaled[1:5, 1:4])
  expect_equal(as.matrix(assay(sub)), as.matrix(assay(es, "s2")))
  es <- setSubsetExperiment(es, "s2", sub)
  expect_equal(subsetAssayNames(es), c("s1", "s2", "s1/scaled"))
  # s1's scaled can't be dropped while s2 is made from it
  s1 <- getSubsetExperiment(es, "s1")
  assay(s1, "scaled") <- NULL
  expect_error(setSubsetExperiment(es, "s1", s1),
               paste0("Assay 'scaled' of subset 's1' is the parent assay ",
                      "of subset 's2'."), fixed = TRUE)
  expect_equal(as.matrix(assay(es, "s2")), scaled[1:5, 1:4])
})

test_that("setSubsetExperiment keeps assays that descendants use", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  scaled <- as.matrix(assay(es, "s1")) / 2
  es <- setSubsetAssay(es, "s1", scaled, "scaled")
  # child reaches s1's scaled through another subset
  es <- createSubset(es, "child", rows = 1:10, cols = 1:8, parentAssay = "s1")
  es <- createSubset(es, "grandchild", rows = 1:5, cols = 1:4,
                     parentAssay = "child/scaled")
  s1 <- getSubsetExperiment(es, "s1")
  assay(s1, "scaled") <- NULL
  expect_error(setSubsetExperiment(es, "s1", s1),
               paste0("Assay 'scaled' of subset 's1' is the parent assay ",
                      "of subset 'grandchild'."), fixed = TRUE)

  # a subset made from s1 uses s1's own counts, stored with unlink = TRUE
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  ownCounts <- as.matrix(assay(es, "s1")) * 100
  expect_message(
    es <- setSubsetAssay(es, "s1", ownCounts, "counts", unlink = TRUE),
    regexp = paste0("Subset 's1' now stores its own 'counts', unlinked ",
                    "from the main assay 'counts'."),
    fixed = TRUE
  )
  es <- createSubset(es, "child", rows = 1:5, cols = 1:4, parentAssay = "s1")
  s1 <- getSubsetExperiment(es, "s1")
  assay(s1, "counts") <- NULL
  expect_error(setSubsetExperiment(es, "s1", s1),
               paste0("Assay 'counts' of subset 's1' is the parent assay ",
                      "of subset 'child'."), fixed = TRUE)
  expect_equal(as.matrix(assay(es, "child")), ownCounts[1:5, 1:4])
})

test_that("Subset experiments keep names a subset was given", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  tse <- TreeSummarizedExperiment(assays = list(counts = counts),
                                  rowTree = tinyTree)
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 1:5, cols = 2:5)
  subsetRownames(es, "s1") <- paste0("row", 1:5)
  subsetColnames(es, "s1") <- paste0("col", 1:4)
  sub <- getSubsetExperiment(es, "s1")
  expect_equal(rownames(sub), paste0("row", 1:5))
  expect_equal(colnames(sub), paste0("col", 1:4))
  expect_equal(rowLinks(sub)$nodeLab, tinyTree$tip.label[1:5])
  es <- setSubsetExperiment(es, "s1", sub)
  expect_equal(subsetRownames(es, "s1"), paste0("row", 1:5))
})

test_that("setSubsetExperiment needs the subset's names on value", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  sub <- getSubsetExperiment(es, "s1")
  noColnames <- sub
  colnames(noColnames) <- NULL
  expect_error(setSubsetExperiment(es, "s1", noColnames),
               regexp = "colnames")
  noRownames <- sub
  rownames(noRownames) <- NULL
  expect_error(setSubsetExperiment(es, "s1", noRownames),
               regexp = "rownames")
})

test_that("Linked assays with the same values count as unchanged", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:20, cols = 1:10)
  sub <- getSubsetExperiment(es, "s1")
  # integer counts become double with the same values
  counts(sub) <- counts(sub) + 0
  expect_type(counts(sub), "double")
  es <- setSubsetExperiment(es, "s1", sub)
  expect_equal(subsetAssayNames(es), "s1")
})

# A 10 x 20 object with subsets "s1" (rows 1:5, cols 1:8), "s2" (rows 6:10,
# cols 9:20) and "s1a" (rows 2:4, cols 3:6 of s1), where s1 stores
# "doubled", a colData column "tag" and a reducedDim "PCA"
bracketExample <- function() {
  counts <- matrix(as.numeric(seq_len(200)), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  es <- ExperimentSubset(SingleCellExperiment(list(counts = counts)))
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:8)
  es <- createSubset(es, "s2", rows = 6:10, cols = 9:20)
  es <- createSubset(es, "s1a", rows = 2:4, cols = 3:6, parentAssay = "s1")
  es <- setSubsetAssay(es, "s1", counts[1:5, 1:8] * 2, "doubled")
  colData(es, subsetName = "s1")$tag <- paste0("t", 1:8)
  pca <- matrix(as.numeric(1:16), nrow = 8,
                dimnames = list(paste0("c", 1:8), c("PC1", "PC2")))
  reducedDim(es, "PCA", subsetName = "s1") <- pca
  list(es = es, counts = counts, pca = pca)
}

test_that("[ keeps the rows of subsets that remain (#4)", {
  example <- bracketExample()
  es <- example$es
  counts <- example$counts

  kept <- es[3:10, ]
  expect_equal(as.matrix(assay(kept, "s1")), counts[3:5, 1:8])
  expect_equal(as.matrix(assay(kept, "s1/doubled")),
               counts[3:5, 1:8] * 2)
  expect_equal(as.matrix(assay(kept, "s1a")), counts[3:4, 3:6])
  expect_equal(as.matrix(assay(kept, "s2")), counts[6:10, 9:20])
  expect_equal(subsetRownames(kept, "s1"), paste0("g", 3:5))

  # logical, negative and name subscripts select the same rows
  rowsKept <- rep(c(FALSE, TRUE), c(2, 8))
  expect_equal(assay(es[rowsKept, ], "s1a"), assay(kept, "s1a"))
  expect_equal(assay(es[-(1:2), ], "s1a"), assay(kept, "s1a"))
  expect_equal(assay(es[paste0("g", 3:10), ], "s1a"),
               assay(kept, "s1a"))

  # with no subscripts nothing changes
  expect_equal(es[, ], es)

  # a subset keeps its own order when the main object is reordered
  reversed <- es[10:1, ]
  expect_equal(as.matrix(assay(reversed, "s1")), counts[1:5, 1:8])
  expect_equal(as.matrix(assay(reversed, "s1a")), counts[2:4, 3:6])
  expect_equal(as.matrix(assay(reversed[1:3, ], "s1")),
               counts[character(0), 1:8, drop = FALSE])
})

test_that("[ keeps the columns of subsets that remain (#4)", {
  example <- bracketExample()
  es <- example$es
  counts <- example$counts

  kept <- es[, c(2, 5, 9, 10)]
  expect_equal(as.matrix(assay(kept, "s1")), counts[1:5, c(2, 5)])
  expect_equal(as.matrix(assay(kept, "s1/doubled")),
               counts[1:5, c(2, 5)] * 2)
  expect_equal(as.matrix(assay(kept, "s1a")),
               counts[2:4, 5, drop = FALSE])
  expect_equal(as.matrix(assay(kept, "s2")), counts[6:10, 9:10])
  expect_equal(colData(kept, subsetName = "s1")$tag, c("t2", "t5"))
  expect_equal(reducedDim(kept, "PCA", subsetName = "s1"),
               example$pca[c(2, 5), ])

  both <- es[3:10, c(2, 5, 9, 10)]
  expect_equal(as.matrix(assay(both, "s1")), counts[3:5, c(2, 5)])
  expect_equal(subsetDim(both, "s1a"), c(2L, 1L))
})

test_that("[ keeps subsets left with no rows or columns (#4)", {
  example <- bracketExample()
  es <- example$es

  firstRows <- es[1:4, ]
  expect_equal(subsetNames(firstRows), subsetNames(es))
  expect_equal(dim(assay(firstRows, "s2")), c(0L, 12L))
  expect_equal(subsetDim(firstRows, "s2"), c(0L, 12L))
  expect_equal(dim(assay(firstRows, "s1a")), c(3L, 4L))

  lastCols <- es[, 9:20]
  expect_equal(dim(assay(lastCols, "s1")), c(5L, 0L))
  expect_equal(dim(assay(lastCols, "s1a")), c(3L, 0L))
  expect_equal(dim(assay(lastCols, "s2")), c(5L, 12L))
})

test_that("[ remaps subsets in every Subset class (#4)", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  se <- SummarizedExperiment(list(counts = counts))
  experiments <- list(
    se,
    as(se, "RangedSummarizedExperiment"),
    TreeSummarizedExperiment(assays = list(counts = counts),
                             rowTree = tinyTree),
    SpatialExperiment(assays = list(counts = counts),
                      sample_id = rep(c("A", "B"), each = 3),
                      spatialCoords = cbind(x = 1:6, y = 1:6))
  )
  for (experiment in experiments) {
    es <- ExperimentSubset(experiment)
    es <- createSubset(es, "s1", rows = 2:5, cols = 1:3)
    kept <- es[3:10, 2:6]
    expect_s4_class(kept, class(es))
    expect_equal(as.matrix(assay(kept, "s1")), counts[3:5, 2:3])
    # spatial coordinates of the subset follow its columns
    if (is(experiment, "SpatialExperiment"))
      expect_equal(unname(subsetSpatialCoords(kept, "s1")[, "x"]),
                   c(2, 3))
  }
})

test_that("[ keeps one copy of repeated rows in subsets (#4)", {
  example <- bracketExample()
  repeated <- example$es[c(3, 3, 4, 1), ]
  expect_equal(subsetRownames(repeated, "s1"),
               paste0("g", c(1, 3, 4)))
  expect_equal(as.matrix(assay(repeated, "s1")),
               example$counts[c(1, 3, 4), 1:8])
  expect_equal(as.matrix(assay(repeated, "s1a")),
               example$counts[3:4, 3:6])
})

test_that("[ remaps subsets made from a stored assay (#4)", {
  example <- bracketExample()
  es <- createSubset(example$es, "fromDoubled", rows = 2:5, cols = 1:4,
                     parentAssay = "s1/doubled")
  kept <- es[3:10, 2:20]
  expect_equal(as.matrix(assay(kept, "fromDoubled")),
               example$counts[3:5, 2:4] * 2)
})

test_that("createSubset says when the parent is empty (#68)", {
  example <- bracketExample()
  es <- example$es

  noRows <- es[6:10, ]
  expect_error(createSubset(noRows, "child", parentAssay = "s1"),
               "Parent 's1' has no rows")
  expect_error(createSubset(noRows, "child", rows = 1,
                            parentAssay = "s1"),
               "Parent 's1' has no rows")
  expect_error(createSubset(noRows, "child", rows = "g1",
                            parentAssay = "s1"),
               "Parent 's1' has no rows")

  noCols <- es[, 9:20]
  expect_error(createSubset(noCols, "child", parentAssay = "s1"),
               "Parent 's1' has no columns")
  expect_error(createSubset(noCols, "child", cols = 1,
                            parentAssay = "s1"),
               "Parent 's1' has no columns")
})

# Two objects to combine, each with a subset; the second also has a subset
# of its subset, an assay and a colData column stored in its subset. For
# cbind() they share rows, for rbind() they share columns
combineExample <- function(along) {
  counts1 <- matrix(as.numeric(seq_len(200)), nrow = 10,
                    dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  counts2 <- counts1 * 100
  if (along == "cols")
    colnames(counts2) <- paste0("d", 1:20)
  else
    rownames(counts2) <- paste0("h", 1:10)
  es1 <- ExperimentSubset(SingleCellExperiment(list(counts = counts1)))
  es1 <- createSubset(es1, "s1", rows = 1:5, cols = 1:8)
  es2 <- ExperimentSubset(SingleCellExperiment(list(counts = counts2)))
  es2 <- createSubset(es2, "s2", rows = 6:10, cols = 9:20)
  es2 <- createSubset(es2, "s2a", rows = 2:4, cols = 3:6, parentAssay = "s2")
  es2 <- setSubsetAssay(es2, "s2", counts2[6:10, 9:20] * 2, "doubled")
  colData(es2, subsetName = "s2")$tag <- paste0("t", 1:12)
  es2 <- createSubset(es2, "s2d", rows = 1:2, cols = 1:3,
                      parentAssay = "s2/doubled")
  list(es1 = es1, es2 = es2, counts1 = counts1, counts2 = counts2)
}

test_that("cbind keeps the subsets of every object (#67)", {
  example <- combineExample("cols")
  counts1 <- example$counts1
  counts2 <- example$counts2

  combined <- cbind(example$es1, example$es2)
  expect_equal(subsetNames(combined), c("s1", "s2", "s2a", "s2d"))
  expect_equal(as.matrix(assay(combined, "s1")), counts1[1:5, 1:8])
  expect_equal(as.matrix(assay(combined, "s2")),
               counts2[6:10, 9:20])
  expect_equal(subsetColnames(combined, "s2"), paste0("d", 9:20))
  # the subset's own assay and colData, and the subset of the subset
  expect_equal(as.matrix(assay(combined, "s2/doubled")),
               counts2[6:10, 9:20] * 2)
  expect_equal(colData(combined, subsetName = "s2")$tag,
               paste0("t", 1:12))
  expect_equal(as.matrix(assay(combined, "s2a")),
               counts2[7:9, 11:14])
  # a subset made from an assay stored in a subset
  expect_equal(as.matrix(assay(combined, "s2d")),
               counts2[6:7, 9:11] * 2)
})

test_that("rbind keeps the subsets of every object (#67)", {
  example <- combineExample("rows")
  counts1 <- example$counts1
  counts2 <- example$counts2

  combined <- rbind(example$es1, example$es2)
  expect_equal(subsetNames(combined), c("s1", "s2", "s2a", "s2d"))
  expect_equal(as.matrix(assay(combined, "s1")), counts1[1:5, 1:8])
  expect_equal(as.matrix(assay(combined, "s2")),
               counts2[6:10, 9:20])
  expect_equal(subsetRownames(combined, "s2"), paste0("h", 6:10))
  expect_equal(as.matrix(assay(combined, "s2/doubled")),
               counts2[6:10, 9:20] * 2)
  expect_equal(colData(combined, subsetName = "s2")$tag,
               paste0("t", 1:12))
  expect_equal(as.matrix(assay(combined, "s2a")),
               counts2[7:9, 11:14])
  expect_equal(as.matrix(assay(combined, "s2d")),
               counts2[6:7, 9:11] * 2)
})

test_that("cbind counts objects without subsets (#67)", {
  example <- combineExample("cols")
  counts3 <- example$counts1 * 10000
  colnames(counts3) <- paste0("e", 1:20)
  noSubsets <- ExperimentSubset(SingleCellExperiment(list(counts = counts3)))

  combined <- cbind(example$es1, noSubsets, example$es2)
  expect_equal(dim(combined), c(10L, 60L))
  expect_equal(as.matrix(assay(combined, "s2")),
               example$counts2[6:10, 9:20])
  expect_equal(as.matrix(assay(combined, "s2a")),
               example$counts2[7:9, 11:14])
})

test_that("cbind and rbind stop on repeated subset names (#67)", {
  example <- combineExample("cols")
  expect_error(cbind(example$es1, example$es1),
               "unique.*'s1' is in more than one.*different names")
  rowsExample <- combineExample("rows")
  expect_error(rbind(rowsExample$es2, rowsExample$es2),
               "'s2', 's2a', 's2d' are in more than one")
})

test_that("cbind and rbind stop when names don't line up (#67)", {
  example <- combineExample("cols")
  # the second object's genes in the opposite order
  reversed <- example$es2[10:1, ]
  expect_error(cbind(example$es1, reversed),
               "same rows.*object 2")
  rowsExample <- combineExample("rows")
  reversed <- rowsExample$es2[, 20:1]
  # rbind() of the class the objects extend already checks the columns
  expect_error(rbind(rowsExample$es1, reversed),
               "same colnames")
})

test_that("cbind updates the sample_id of spatial subsets (#67)", {
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(paste0("gene", 1:10),
                                   paste0("spot", 1:6)))
  counts2 <- counts * 100
  colnames(counts2) <- paste0("other", 1:6)
  # both objects use samples A and B, which cbind renames
  spe1 <- SpatialExperiment(assays = list(counts = counts),
                            sample_id = rep(c("A", "B"), each = 3),
                            spatialCoords = cbind(x = 1:6, y = 1:6))
  spe2 <- SpatialExperiment(assays = list(counts = counts2),
                            sample_id = rep(c("A", "B"), each = 3),
                            spatialCoords = cbind(x = 1:6, y = 1:6))
  es1 <- createSubset(ExperimentSubset(spe1), "s1", cols = 2:4)
  es2 <- createSubset(ExperimentSubset(spe2), "s2", cols = 3:5)
  es2 <- createSubset(es2, "s2a", cols = 2:3, parentAssay = "s2")
  combined <- suppressMessages(cbind(es1, es2))
  for (name in c("s1", "s2", "s2a")) {
    rootCols <- match(subsetColnames(combined, name), colnames(combined))
    expect_equal(subsetColData(combined, name)$sample_id,
                 combined$sample_id[rootCols])
  }
  expect_false(identical(combined$sample_id[9:10],
                         spe2$sample_id[3:4]))
})

test_that("All Subset classes keep subsets in cbind, rbind (#67)", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(tinyTree$tip.label, paste0("cell", 1:6)))
  counts2 <- counts * 100
  colnames(counts2) <- paste0("other", 1:6)
  makeExperiments <- function(counts, samples) {
    se <- SummarizedExperiment(list(counts = counts))
    list(
      se,
      as(se, "RangedSummarizedExperiment"),
      TreeSummarizedExperiment(assays = list(counts = counts),
                               rowTree = tinyTree),
      SpatialExperiment(assays = list(counts = counts),
                        sample_id = rep(samples, each = 3),
                        spatialCoords = cbind(x = 1:6, y = 1:6))
    )
  }
  first <- makeExperiments(counts, c("A", "B"))
  second <- makeExperiments(counts2, c("C", "D"))
  # for rbind, the same columns and samples, and the same rows of the tree
  third <- makeExperiments(counts * 100, c("A", "B"))
  for (k in seq_along(first)) {
    es1 <- createSubset(ExperimentSubset(first[[k]]), "s1",
                        rows = 2:5, cols = 1:3)
    es2 <- createSubset(ExperimentSubset(second[[k]]), "s2",
                        rows = 6:10, cols = 4:6)
    combined <- cbind(es1, es2)
    expect_s4_class(combined, class(es1))
    expect_equal(subsetNames(combined), c("s1", "s2"))
    expect_equal(as.matrix(assay(combined, "s2")),
                 counts2[6:10, 4:6])

    es3 <- createSubset(ExperimentSubset(third[[k]]), "s3",
                        rows = 6:10, cols = 4:6)
    stacked <- rbind(es1, es3)
    expect_s4_class(stacked, class(es1))
    expect_equal(subsetNames(stacked), c("s1", "s3"))
    expect_equal(as.matrix(assay(stacked, "s3")),
                 counts[6:10, 4:6] * 100)
  }
})

# Two objects for combineCols() (along = "cols") or combineRows() ("rows"),
# as in combineExample(), but they share only some rows (or columns), in a
# different order, so matching by name differs from matching by position
unionExample <- function(along) {
  example <- combineExample(along)
  counts2 <- example$counts2
  if (along == "cols")
    rownames(counts2) <- c(paste0("h", 1:4), paste0("g", 10:5))
  else
    colnames(counts2) <- c(paste0("e", 1:8), paste0("c", 20:9))
  es2 <- ExperimentSubset(SingleCellExperiment(list(counts = counts2)))
  es2 <- createSubset(es2, "s2", rows = 1:6, cols = 9:20)
  es2 <- createSubset(es2, "s2a", rows = 2:4, cols = 3:6, parentAssay = "s2")
  es2 <- setSubsetAssay(es2, "s2", counts2[1:6, 9:20] * 2, "doubled")
  colData(es2, subsetName = "s2")$tag <- paste0("t", 1:12)
  es2 <- createSubset(es2, "s2d", rows = 1:2, cols = 1:3,
                      parentAssay = "s2/doubled")
  list(es1 = example$es1, es2 = es2, counts1 = example$counts1,
       counts2 = counts2)
}

# Checks that combined holds the subsets of unionExample()'s objects
expectUnionSubsets <- function(combined, example) {
  counts1 <- example$counts1
  counts2 <- example$counts2
  expect_equal(subsetNames(combined), c("s1", "s2", "s2a", "s2d"))
  expect_equal(as.matrix(assay(combined, "s1")), counts1[1:5, 1:8])
  expect_equal(as.matrix(assay(combined, "s2")),
               counts2[1:6, 9:20])
  expect_equal(subsetRownames(combined, "s2"),
               rownames(counts2)[1:6])
  expect_equal(subsetColnames(combined, "s2"),
               colnames(counts2)[9:20])
  # the subset's own assay and colData, and the subset of the subset
  expect_equal(as.matrix(assay(combined, "s2/doubled")),
               counts2[1:6, 9:20] * 2)
  expect_equal(colData(combined, subsetName = "s2")$tag,
               paste0("t", 1:12))
  expect_equal(as.matrix(assay(combined, "s2a")),
               counts2[2:4, 11:14])
  # a subset made from an assay stored in a subset
  expect_equal(as.matrix(assay(combined, "s2d")),
               counts2[1:2, 9:11] * 2)
}

test_that("combineCols keeps the subsets of every object (#73)", {
  example <- unionExample("cols")
  combined <- combineCols(example$es1, example$es2)
  expect_s4_class(combined, "SubsetSingleCellExperiment")
  expect_equal(nrow(combined), 14L)
  expectUnionSubsets(combined, example)
})

test_that("combineRows keeps the subsets of every object (#73)", {
  example <- unionExample("rows")
  combined <- combineRows(example$es1, example$es2)
  # combineRows() of SingleCellExperiment returns the class it extends
  expect_s4_class(combined, "SubsetRangedSummarizedExperiment")
  expect_equal(ncol(combined), 28L)
  expectUnionSubsets(combined, example)
})

test_that("combineCols, combineRows match by position (#73)", {
  example <- unionExample("cols")
  # the rows have different names, so the parent method warns that it
  # keeps the first object's rowRanges
  combined <- suppressWarnings(combineCols(example$es1, example$es2,
                                           use.names = FALSE))
  expect_equal(nrow(combined), 10L)
  # the rows keep their positions and take the first object's names
  expect_equal(subsetRownames(combined, "s2"),
               rownames(example$counts1)[1:6])
  expect_equal(unname(as.matrix(assay(combined, "s2"))),
               unname(example$counts2[1:6, 9:20]))

  example <- unionExample("rows")
  combined <- combineRows(example$es1, example$es2, use.names = FALSE)
  expect_equal(ncol(combined), 20L)
  expect_equal(subsetColnames(combined, "s2"),
               colnames(example$counts1)[9:20])
  expect_equal(unname(as.matrix(assay(combined, "s2"))),
               unname(example$counts2[1:6, 9:20]))
})

test_that("combineCols counts objects without subsets (#73)", {
  example <- unionExample("cols")
  counts3 <- example$counts1 * 10000
  rownames(counts3) <- paste0("k", 1:10)
  colnames(counts3) <- paste0("e", 1:20)
  noSubsets <- ExperimentSubset(SingleCellExperiment(list(counts = counts3)))

  combined <- combineCols(example$es1, noSubsets, example$es2)
  expect_equal(dim(combined), c(24L, 60L))
  expectUnionSubsets(combined, example)
  # a plain object, not converted with ExperimentSubset()
  plain <- SingleCellExperiment(list(counts = counts3))
  combined <- combineCols(example$es1, plain, example$es2)
  expect_equal(dim(combined), c(24L, 60L))
  expectUnionSubsets(combined, example)
})

test_that("combineCols, combineRows stop on repeated names (#73)", {
  example <- unionExample("cols")
  expect_error(combineCols(example$es1, example$es1),
               "unique.*'s1' is in more than one.*different names")
  rowsExample <- unionExample("rows")
  expect_error(combineRows(rowsExample$es2, rowsExample$es2),
               "'s2', 's2a', 's2d' are in more than one")
})

test_that("All Subset classes keep subsets in combineCols (#73)", {
  data("tinyTree", package = "TreeSummarizedExperiment",
       envir = environment())
  genes <- tinyTree$tip.label
  counts <- matrix(as.numeric(seq_len(60)), nrow = 10,
                   dimnames = list(genes, paste0("cell", 1:6)))
  # the second object shares 6 genes, in reverse order, and has 4 others
  counts2 <- counts * 100
  rownames(counts2) <- c(paste0("other", 1:4), rev(genes[5:10]))
  colnames(counts2) <- paste0("more", 1:6)
  # for combineRows, 3 shared cells in reverse order, and 3 others
  counts3 <- counts * 10000
  rownames(counts3) <- paste0("feature", 1:10)
  colnames(counts3) <- c(paste0("cell", 6:4), paste0("new", 1:3))
  makeExperiments <- function(counts, samples) {
    se <- SummarizedExperiment(list(counts = counts))
    list(
      se,
      as(se, "RangedSummarizedExperiment"),
      SingleCellExperiment(list(counts = counts)),
      TreeSummarizedExperiment(assays = list(counts = counts)),
      SpatialExperiment(assays = list(counts = counts),
                        sample_id = samples,
                        spatialCoords = cbind(x = 1:6, y = 1:6))
    )
  }
  first <- makeExperiments(counts, rep(c("A", "B"), each = 3))
  second <- makeExperiments(counts2, rep(c("C", "D"), each = 3))
  third <- makeExperiments(counts3, c("B", "B", "B", "E", "E", "E"))
  colsClass <- c("SubsetSummarizedExperiment",
                 "SubsetRangedSummarizedExperiment",
                 "SubsetSingleCellExperiment",
                 "SubsetSingleCellExperiment",
                 "SubsetSingleCellExperiment")
  rowsClass <- c("SubsetSummarizedExperiment",
                 rep("SubsetRangedSummarizedExperiment", 4))
  for (k in seq_along(first)) {
    es1 <- createSubset(ExperimentSubset(first[[k]]), "s1",
                        rows = 2:5, cols = 1:3)
    es2 <- createSubset(ExperimentSubset(second[[k]]), "s2",
                        rows = 1:6, cols = 4:6)
    combined <- combineCols(es1, es2)
    expect_s4_class(combined, colsClass[k])
    expect_equal(subsetNames(combined), c("s1", "s2"))
    expect_equal(as.matrix(assay(combined, "s1")), counts[2:5, 1:3])
    expect_equal(as.matrix(assay(combined, "s2")),
                 counts2[1:6, 4:6])
    for (name in subsetNames(combined)) {
      subset <- ExperimentSubset:::.subsets(combined)[[name]]
      internal <- ExperimentSubset:::.internalAssay(subset)
      expect_equal(class(internal)[1],
                   sub("Subset", "", colsClass[k]))
    }

    es3 <- createSubset(ExperimentSubset(third[[k]]), "s3",
                        rows = 6:10, cols = 1:4)
    stacked <- combineRows(es1, es3)
    expect_s4_class(stacked, rowsClass[k])
    expect_equal(subsetNames(stacked), c("s1", "s3"))
    expect_equal(as.matrix(assay(stacked, "s1")), counts[2:5, 1:3])
    expect_equal(as.matrix(assay(stacked, "s3")),
                 counts3[6:10, 1:4])
    for (name in subsetNames(stacked)) {
      subset <- ExperimentSubset:::.subsets(stacked)[[name]]
      internal <- ExperimentSubset:::.internalAssay(subset)
      expect_equal(class(internal)[1],
                   sub("Subset", "", rowsClass[k]))
    }
  }
})

test_that("Combining keeps names set with subsetRownames<- (#73)", {
  example <- combineExample("cols")
  es2 <- example$es2
  subsetRownames(es2, "s2") <- paste0("renamed", 1:5)
  combined <- cbind(example$es1, es2)
  expect_equal(subsetRownames(combined, "s2"),
               paste0("renamed", 1:5))

  example <- unionExample("cols")
  es2 <- example$es2
  ownNames <- c("custom", rownames(example$counts2)[2:6])
  subsetRownames(es2, "s2") <- ownNames
  combined <- combineCols(example$es1, es2)
  expect_equal(subsetRownames(combined, "s2"), ownNames)
  # matched by position, the renamed row keeps its name and the others
  # take the first object's
  combined <- suppressWarnings(combineCols(example$es1, es2,
                                           use.names = FALSE))
  expect_equal(subsetRownames(combined, "s2"),
               c("custom", rownames(example$counts1)[2:6]))

  example <- unionExample("rows")
  es2 <- example$es2
  subsetColnames(es2, "s2") <- c("custom", colnames(example$counts2)[10:20])
  combined <- combineRows(example$es1, es2, use.names = FALSE)
  expect_equal(subsetColnames(combined, "s2"),
               c("custom", colnames(example$counts1)[10:20]))
})

test_that("Combining stops on a subset named as an assay (#73)", {
  example <- unionExample("cols")
  # the second object has a main assay named as the first object's subset
  es2 <- example$es2
  assay(es2, "s1") <- assay(es2, "counts") * 2
  expect_error(combineCols(example$es1, es2),
               "'s1' is a subset in one object and an assay")
  example <- unionExample("rows")
  es1 <- example$es1
  assay(es1, "s2") <- assay(es1, "counts") * 2
  expect_error(combineRows(es1, example$es2),
               "'s2' is a subset in one object and an assay")
})

test_that("use.names = FALSE names subsets of unnamed data (#73)", {
  example <- unionExample("cols")
  # the second object's genes have no names
  counts2 <- unname(example$counts2)
  colnames(counts2) <- paste0("d", 1:20)
  es2 <- ExperimentSubset(SingleCellExperiment(list(counts = counts2)))
  es2 <- createSubset(es2, "s2", rows = 1:6, cols = 9:20)
  combined <- suppressWarnings(combineCols(example$es1, es2,
                                           use.names = FALSE))
  expect_equal(subsetRownames(combined, "s2"),
               rownames(example$counts1)[1:6])

  # the first object's genes have no names, so the result takes the
  # second object's, and the subset keeps them
  counts1 <- unname(example$counts1)
  colnames(counts1) <- paste0("c", 1:20)
  es1 <- ExperimentSubset(SingleCellExperiment(list(counts = counts1)))
  combined <- suppressWarnings(combineCols(es1, example$es2,
                                           use.names = FALSE))
  expect_equal(subsetRownames(combined, "s2"),
               rownames(combined)[1:6])
})

test_that("Combining allows a subset named as its own assay (#73)", {
  # an object saved before createSubset() checked names, with a subset
  # named as one of its own assays
  example <- unionExample("cols")
  es1 <- example$es1
  assay(es1, "extra") <- assay(es1, "counts") * 2
  s1 <- ExperimentSubset:::.subsets(es1)[["s1"]]
  legacy <- ExperimentSubset:::AssaySubset(
    subsetName = "extra",
    rowIndices = ExperimentSubset:::.rowIndices(s1),
    colIndices = ExperimentSubset:::.colIndices(s1),
    parentAssay = "counts",
    internalAssay = ExperimentSubset:::.internalAssay(s1)
  )
  subsets <- ExperimentSubset:::.subsets(es1)
  subsets[["extra"]] <- legacy
  ExperimentSubset:::.subsets(es1) <- subsets
  combined <- combineCols(es1, example$es2)
  expect_true("extra" %in% subsetNames(combined))
})

test_that("A subsetName that isn't one string gives a clear error", {
  # (#83) NULL, NA or several names failed inside .isSubset() with base R
  # errors that didn't name subsetName
  es <- ExperimentSubset(makeReducedDimObjects()$spe)
  es <- createSubset(es, "s1", rows = 1:5, cols = 2:4)
  es <- createSubset(es, "s2", rows = 1:5, cols = 2:4)
  msg <- "'subsetName' must be one subset name"
  pca <- matrix(as.numeric(seq_len(6)), nrow = 3)
  badValues <- list(NULL, c("s1", "s2"), NA, NA_character_)
  for (bad in badValues) {
    info <- deparse(bad)
    # methods that take subsetName through ...
    expect_error(metadata(es, subsetName = bad), msg, info = info)
    expect_error(metadata(es, subsetName = bad) <- list(),
                 msg, info = info)
    expect_error(altExp(es, subsetName = bad), msg, info = info)
    expect_error(altExp(es, "a", subsetName = bad) <- es,
                 msg, info = info)
    expect_error(altExps(es, subsetName = bad), msg, info = info)
    expect_error(altExps(es, subsetName = bad) <- list(),
                 msg, info = info)
    expect_error(altExpNames(es, subsetName = bad), msg,
                 info = info)
    expect_error(altExpNames(es, subsetName = bad) <- character(0),
                 msg, info = info)
    expect_error(reducedDim(es, subsetName = bad), msg, info = info)
    expect_error(reducedDim(es, "PCA", subsetName = bad) <- pca,
                 msg, info = info)
    expect_error(reducedDims(es, subsetName = bad), msg,
                 info = info)
    expect_error(reducedDims(es, subsetName = bad) <- list(),
                 msg, info = info)
    expect_error(reducedDimNames(es, subsetName = bad), msg,
                 info = info)
    expect_error(reducedDimNames(es, subsetName = bad) <- "X",
                 msg, info = info)
    expect_error(rowData(es, subsetName = bad), msg, info = info)
    expect_error(rowData(es, subsetName = bad) <- DataFrame(),
                 msg, info = info)
    expect_error(colData(es, subsetName = bad), msg, info = info)
    expect_error(colData(es, subsetName = bad) <- DataFrame(),
                 msg, info = info)
    expect_error(spatialCoords(es, subsetName = bad), msg,
                 info = info)
  }
  # NULL is subsetAssayNames()'s default, which lists every subset
  expect_true(all(c("s1", "s2") %in%
                    subsetAssayNames(es, subsetName = NULL)))
  for (bad in badValues[-1]) {
    info <- deparse(bad)
    expect_error(subsetAssayNames(es, subsetName = bad), msg,
                 info = info)
  }
  # (#97) these dispatched on subsetName = "character", so NULL, NA or a
  # number failed with "unable to find an inherited method"
  for (bad in c(badValues, list(1L))) {
    info <- deparse(bad)
    expect_error(subsetDim(es, bad), msg, info = info)
    expect_error(getSubsetAssay(es, bad), msg, info = info)
    expect_error(getSubsetAssay(es, bad, subsetAssayName = "x"),
                 msg, info = info)
    expect_error(subsetColData(es, bad) <- DataFrame(),
                 msg, info = info)
    expect_error(subsetRowData(es, bad) <- DataFrame(),
                 msg, info = info)
    expect_error(subsetColnames(es, bad), msg, info = info)
    expect_error(subsetColnames(es, bad) <- letters[1:3],
                 msg, info = info)
    expect_error(subsetRownames(es, bad), msg, info = info)
    expect_error(subsetRownames(es, bad) <- letters[1:5],
                 msg, info = info)
    expect_error(subsetColData(es, bad), msg, info = info)
    expect_error(subsetRowData(es, bad), msg, info = info)
    expect_error(getSubsetExperiment(es, bad), msg, info = info)
    expect_error(setSubsetExperiment(es, bad, es), msg,
                 info = info)
    expect_error(subsetSpatialCoords(es, bad), msg, info = info)
    expect_error(setSubsetAssay(es, bad, pca, "a"), msg,
                 info = info)
  }
  # subsetParent() dispatches on x only, so it gets every bad value
  for (bad in badValues) {
    expect_error(subsetParent(es, bad), msg, info = deparse(bad))
  }
  # the links of a TreeSummarizedExperiment subset (#97)
  tes <- ExperimentSubset(makeReducedDimObjects()$tse)
  tes <- createSubset(tes, "s1", rows = 1:5, cols = 2:4)
  for (bad in c(badValues, list(1L))) {
    info <- deparse(bad)
    expect_error(subsetRowLinks(tes, bad), msg, info = info)
    expect_error(subsetColLinks(tes, bad), msg, info = info)
  }
  # on an object without subsets, that comes first, whatever subsetName is
  sce <- makeReducedDimObjects()$sce
  expect_error(reducedDimNames(sce, subsetName = NULL),
               "which has no subsets")
  expect_error(reducedDimNames(sce, subsetName = NULL) <- "X",
               "which has no subsets")
  expect_error(reducedDimNames(sce, NA_character_),
               "which has no subsets")
})

test_that("An i that isn't one string gives a clear error (#85)", {
  # assay() and assay<- used i in if() without checking it, and
  # getSubsetAssay() without subsetAssayName passed subsetName on to them
  objects <- makeReducedDimObjects()
  se <- SummarizedExperiment(assays = list(counts = assay(objects$sce)))
  objects$se <- se
  objects$rse <- as(se, "RangedSummarizedExperiment")
  iMsg <- "'i' must be one name of an assay, a subset or a \"subset/assay\""
  subsetNameMsg <- "'subsetName' must be one subset name"
  m <- matrix(0, nrow = 5, ncol = 3)
  for (name in names(objects)) {
    es <- ExperimentSubset(objects[[name]])
    es <- createSubset(es, "s1", rows = 1:5, cols = 2:4)
    es <- createSubset(es, "s2", rows = 1:5, cols = 2:4)
    for (bad in list(c("s1", "s2"), c("counts", "s1"), NA_character_)) {
      info <- paste(name, deparse(bad))
      expect_error(assay(es, bad), iMsg, info = info)
      expect_error(assay(es, bad) <- m, iMsg, info = info)
      expect_error(getSubsetAssay(es, bad), subsetNameMsg,
                   info = info)
    }
    # an NA subsetAssayName became "s1/NA" and said that isn't an assay
    expect_error(
      assay(es, "s1", subsetAssayName = NA_character_),
      "'subsetAssayName' must be a single character string", info = name
    )
    # a numeric i still goes to the main object's assays
    expect_equal(assay(es, 1), assay(es, "counts"), info = name)
  }
})

test_that("ExperimentSubset() keeps an ExperimentSubset (#89)", {
  counts <- matrix(seq_len(60), nrow = 6,
                   dimnames = list(paste0("gene", 1:6), paste0("cell", 1:10)))
  inputs <- list(
    se = SummarizedExperiment(assays = list(counts = counts)),
    rse = as(SummarizedExperiment(assays = list(counts = counts)),
             "RangedSummarizedExperiment"),
    sce = SingleCellExperiment(assays = list(counts = counts)),
    tse = TreeSummarizedExperiment(assays = list(counts = counts)),
    spe = SpatialExperiment(assays = list(counts = counts))
  )
  for (name in names(inputs)) {
    es <- ExperimentSubset(inputs[[name]])
    expect_identical(ExperimentSubset(es), es, info = name)
  }

  # subset = still creates a subset on it
  es <- ExperimentSubset(inputs$sce)
  withSubset <- ExperimentSubset(es, subset = list(subsetName = "s1",
                                                   rows = 1:3,
                                                   cols = 1:4))
  expect_equal(subsetNames(withSubset), "s1")
  expect_equal(subsetDim(withSubset, subsetName = "s1"), c(3, 4))
})

test_that("Subset* subclasses store the base class (#89)", {
  setClass("Issue89SubsetSce", contains = "SubsetSingleCellExperiment")
  on.exit(removeClass("Issue89SubsetSce"), add = TRUE)
  counts <- matrix(seq_len(60), nrow = 6,
                   dimnames = list(paste0("gene", 1:6), paste0("cell", 1:10)))
  es <- ExperimentSubset(list(counts = counts))
  mine <- new("Issue89SubsetSce", es)

  # ExperimentSubset() returns it as is
  expect_identical(ExperimentSubset(mine), mine)

  # createSubset() stores a SingleCellExperiment, not the subclass
  mine <- createSubset(mine, "s1", rows = 1:3, cols = 1:4)
  stored <- getSubsetExperiment(mine, "s1")
  expect_equal(as.character(class(stored)), "SingleCellExperiment")

  # cbind() keeps the subsets, still stored as SingleCellExperiment
  other <- es
  colnames(other) <- paste0("other", 1:10)
  other <- createSubset(other, "s2", cols = 1:2)
  other <- new("Issue89SubsetSce", other)
  combined <- cbind(mine, other)
  expect_equal(subsetNames(combined), c("s1", "s2"))
  for (name in c("s1", "s2")) {
    stored <- getSubsetExperiment(combined, name)
    expect_equal(as.character(class(stored)),
                 "SingleCellExperiment", info = name)
  }

  # so do rbind() and combineCols()
  below <- es
  rownames(below) <- paste0("other", 1:6)
  below <- createSubset(below, "s3", rows = 1:2)
  below <- new("Issue89SubsetSce", below)
  combinations <- list(rbind = rbind(mine, below),
                       combineCols = combineCols(mine, other))
  for (how in names(combinations)) {
    combined <- combinations[[how]]
    for (name in subsetNames(combined)) {
      stored <- getSubsetExperiment(combined, name)
      expect_equal(as.character(class(stored)),
                   "SingleCellExperiment",
                   info = paste(how, name))
    }
  }
  expect_equal(subsetNames(combinations$rbind), c("s1", "s3"))
  expect_equal(subsetNames(combinations$combineCols),
               c("s1", "s2"))
})

test_that("ExperimentSubset() converts subclasses (#89)", {
  setClass("Issue89Sce", contains = "SingleCellExperiment",
           slots = c(extra = "character"))
  on.exit(removeClass("Issue89Sce"), add = TRUE)
  counts <- matrix(seq_len(60), nrow = 6,
                   dimnames = list(paste0("gene", 1:6), paste0("cell", 1:10)))
  sce <- SingleCellExperiment(assays = list(counts = counts))
  mine <- new("Issue89Sce", sce, extra = "dropped")

  # converted as a SingleCellExperiment, with a warning
  expect_warning(
    es <- ExperimentSubset(mine),
    regexp = "'x' is an object of class Issue89Sce, a subclass of"
  )
  expect_equal(as.character(class(es)),
               "SubsetSingleCellExperiment")
  expect_equal(assay(es, "counts"), counts)

  # subset = still creates a subset
  subset <- list(subsetName = "s1", rows = 1:3)
  expect_warning(es <- ExperimentSubset(mine, subset = subset),
                 regexp = "Issue89Sce")
  expect_equal(subsetNames(es), "s1")
})

test_that("ExperimentSubset() rejects an unsupported x (#89)", {
  counts <- matrix(seq_len(60), nrow = 6)
  expect_error(ExperimentSubset(counts),
               regexp = "'x' must be a SummarizedExperiment")
})

test_that("unlink can name the assays to unlink (#59)", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:8)
  assay(es, "decontXcounts") <- simCounts * 0.5
  sub <- getSubsetExperiment(es, "s1")
  ownDecontX <- as.matrix(assay(sub, "counts")) * 0.9
  assay(sub, "decontXcounts") <- ownDecontX
  # a changed counts not named in unlink is an error, as with FALSE
  changedCounts <- sub
  assay(changedCounts, "counts") <- as.matrix(assay(sub, "counts")) + 1L
  # and says nothing about decontXcounts, which is not stored either
  messages <- capture_messages(expect_error(
    setSubsetExperiment(es, "s1", changedCounts, unlink = "decontXcounts"),
    regexp = "unlink = c(\"decontXcounts\", \"counts\")", fixed = TRUE
  ))
  expect_length(messages, 0)
  # only the named assay is unlinked, with a message saying so
  messages <- capture_messages(
    es2 <- setSubsetExperiment(es, "s1", sub, unlink = "decontXcounts")
  )
  expect_length(messages, 1)
  expect_match(messages, "'s1' now stores its own 'decontXcounts'")
  expect_equal(subsetAssayNames(es2, "s1"),
               c("counts", "decontXcounts"))
  # s1 stores only decontXcounts; counts stays linked
  expect_equal(subsetAssayNames(es2),
               c("s1", "s1/decontXcounts"))
  expect_equal(as.matrix(assay(es2, "s1/decontXcounts")),
               ownDecontX)
  expect_equal(as.matrix(assay(es2, "s1/counts")),
               simCounts[1:5, 1:8])
  expect_equal(assay(es2, "decontXcounts"), simCounts * 0.5)
  # names that are not linked or not changed are ignored
  messages <- capture_messages(
    es3 <- setSubsetExperiment(es, "s1", sub,
                               unlink = c("decontXcounts", "counts", "other"))
  )
  expect_length(messages, 1)
  expect_equal(subsetAssayNames(es3),
               c("s1", "s1/decontXcounts"))
  expect_equal(as.matrix(assay(es3, "s1/counts")),
               simCounts[1:5, 1:8])
  expect_equal(as.matrix(assay(es3, "s1/decontXcounts")),
               ownDecontX)
  # character(0) unlinks nothing, as FALSE
  expect_error(
    setSubsetExperiment(es, "s1", sub, unlink = character(0)),
    regexp = "'decontXcounts' in subset 's1' is linked"
  )
  # every changed linked assay unlink doesn't allow is named at once
  assay(changedCounts, "decontXcounts") <- ownDecontX + 1
  expect_error(
    setSubsetExperiment(es, "s1", changedCounts, unlink = c(a = "other")),
    regexp = paste0("'counts' in subset 's1' is linked to the main assay ",
                    "'counts' and 'decontXcounts' to the main assay ",
                    "'decontXcounts'. Set unlink = TRUE or unlink = ",
                    "c(\"other\", \"counts\", \"decontXcounts\") to store ",
                    "separate 'counts' and 'decontXcounts'"),
    fixed = TRUE
  )
  # an error after the unlink check stores nothing and says nothing
  badName <- sub
  assay(badName, "a/b") <- ownDecontX
  messages <- capture_messages(expect_error(
    setSubsetExperiment(es, "s1", badName, unlink = TRUE),
    regexp = "can't contain '/'"
  ))
  expect_length(messages, 0)
})

test_that("unlink = TRUE says which assays it unlinks (#59)", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:8)
  assay(es, "decontXcounts") <- simCounts * 0.5
  sub <- getSubsetExperiment(es, "s1")
  assay(sub, "decontXcounts") <- as.matrix(assay(sub, "counts")) * 0.9
  assay(sub, "counts") <- as.matrix(assay(sub, "counts")) + 1L
  messages <- capture_messages(
    es <- setSubsetExperiment(es, "s1", sub, unlink = TRUE)
  )
  countsMessage <- "'s1' now stores its own 'counts', unlinked from the main"
  expect_true(any(grepl(countsMessage, messages)))
  decontXMessage <- "'s1' now stores its own 'decontXcounts'"
  expect_true(any(grepl(decontXMessage, messages)))
  # storing an own assay again unlinks nothing, so says nothing
  expect_silent(
    es <- setSubsetExperiment(es, "s1", sub, unlink = TRUE)
  )
  # a subset made from s1 names s1's assay as the source
  es <- createSubset(es, "child", rows = 1:2, cols = 1:2, parentAssay = "s1")
  expect_message(
    es <- setSubsetAssay(es, "child", matrix(0, 2, 2), "counts",
                         unlink = TRUE),
    regexp = "'child' now stores its own 'counts', unlinked from 's1/counts'"
  )
})

test_that("setSubsetAssay and assay<- take unlink names (#59)", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:8)
  own <- simCounts[1:5, 1:8] + 1
  expect_error(
    setSubsetAssay(es, "s1", own, "counts", unlink = "decontXcounts"),
    regexp = "unlink = c(\"decontXcounts\", \"counts\")", fixed = TRUE
  )
  expect_message(
    es2 <- setSubsetAssay(es, "s1", own, "counts", unlink = "counts"),
    regexp = "'s1' now stores its own 'counts'"
  )
  expect_equal(as.matrix(assay(es2, "s1/counts")), own)
  expect_error(
    assay(es, "s1/counts", unlink = "decontXcounts") <- own,
    regexp = "is linked"
  )
  expect_message(assay(es, "s1/counts", unlink = "counts") <- own,
                 regexp = "now stores its own 'counts'")
  expect_equal(as.matrix(assay(es, "s1/counts")), own)
  # on a main assay, unlink names are an error, as TRUE is
  expect_error(
    assay(es, "counts", unlink = "counts") <- simCounts,
    regexp = "only applies"
  )
  # character(0) unlinks nothing, so is allowed there, as FALSE is
  assay(es, "counts", unlink = character(0)) <- simCounts + 1
  expect_equal(assay(es, "counts"), simCounts + 1)
})

test_that("An invalid unlink is an error (#59)", {
  es <- ExperimentSubset(simSce)
  es <- createSubset(es, "s1", rows = 1:5, cols = 1:8)
  sub <- getSubsetExperiment(es, "s1")
  own <- simCounts[1:5, 1:8] + 1
  msg <- "'unlink' must be TRUE, FALSE or a character vector of assay names"
  for (bad in list(NA, c(TRUE, FALSE), 1, NA_character_, c("counts", ""))) {
    expect_error(setSubsetExperiment(es, "s1", sub, unlink = bad),
                 regexp = msg, fixed = TRUE)
    expect_error(setSubsetAssay(es, "s1", own, "x", unlink = bad),
                 regexp = msg, fixed = TRUE)
    expect_error(assay(es, "s1/x", unlink = bad) <- own,
                 regexp = msg, fixed = TRUE)
  }
})

# An object with 10 genes, 20 cells and an altExp "ADT" of 2 proteins,
# with a subset "s1" of the first 5 genes and 8 cells, as in #58
adtCounts <- matrix(seq_len(40), 2, 20,
                    dimnames = list(c("p1", "p2"), paste0("c", 1:20)))
makeAdtFixture <- function(class = "SingleCellExperiment") {
  counts <- matrix(seq_len(200) %% 7, 10, 20,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  constructor <- match.fun(class)
  object <- constructor(assays = list(counts = counts))
  altExp(object, "ADT") <- SummarizedExperiment(list(counts = adtCounts))
  es <- ExperimentSubset(object)
  createSubset(es, "s1", rows = 1:5, cols = 1:8, parentAssay = "counts")
}
# The part of an altExp a subset stores itself, NULL if none
ownAltExp <- function(es, subsetName, name) {
  internal <- ExperimentSubset:::.internalAssay(
    ExperimentSubset:::.subsets(es)[[subsetName]]
  )
  if (!name %in% altExpNames(internal))
    return(NULL)
  altExp(internal, name, withDimnames = FALSE)
}

test_that("A subset sees the main object's altExps (#58)", {
  es <- makeAdtFixture()
  expect_equal(altExpNames(es, subsetName = "s1"), "ADT")
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(dim(adt), c(2L, 8L))
  expect_equal(colnames(adt), paste0("c", 1:8))
  expect_equal(assay(adt, "counts"), adtCounts[, 1:8])
  # by position and in altExps(), in the same order
  expect_equal(
    assay(altExp(es, 1, subsetName = "s1"), "counts"), adtCounts[, 1:8]
  )
  expect_equal(
    assay(altExp(es, subsetName = "s1"), "counts"), adtCounts[, 1:8]
  )
  expect_equal(names(altExps(es, subsetName = "s1")), "ADT")
  # and in getSubsetExperiment()
  sub <- getSubsetExperiment(es, "s1")
  expect_equal(altExpNames(sub), "ADT")
  expect_equal(assay(altExp(sub, "ADT"), "counts"),
               adtCounts[, 1:8])
  # a view: a later change to the main object's altExp shows in the subset
  altExp(es, "ADT") <- SummarizedExperiment(list(counts = adtCounts * 2L))
  expect_equal(
    assay(altExp(es, "ADT", subsetName = "s1"), "counts"),
    adtCounts[, 1:8] * 2L
  )
  # the subset's own altExps come after the linked ones
  spikes <- SummarizedExperiment(
    list(counts = matrix(1L, 3, 8, dimnames = list(NULL, paste0("c", 1:8))))
  )
  altExp(es, "spikes", subsetName = "s1") <- spikes
  expect_equal(altExpNames(es, subsetName = "s1"),
               c("ADT", "spikes"))
  expect_equal(nrow(altExp(es, 2, subsetName = "s1")), 3L)
  # an altExp the subset doesn't see gives SingleCellExperiment's error
  expect_error(altExp(es, "none", subsetName = "s1"),
               regexp = "'none' not in 'altExpNames")
  expect_error(altExp(es, 3, subsetName = "s1"))
  none <- createSubset(ExperimentSubset(simSce), "s", cols = 1:3)
  expect_error(altExp(none, subsetName = "s"),
               regexp = "no available entries")
})

test_that("withColData and withDimnames work on a subset's altExps (#58)", {
  es <- makeAdtFixture()
  colData(es, subsetName = "s1") <- S4Vectors::DataFrame(group = letters[1:8])
  adt <- altExp(es, "ADT", subsetName = "s1", withColData = TRUE)
  expect_equal(adt$group, letters[1:8])
  # the subset's colData columns are dropped again when stored
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  altExp(es, "ADT", subsetName = "s1", withColData = TRUE) <- adt
  expect_equal(ncol(colData(ownAltExp(es, "s1", "ADT"))), 0L)
  # a value with other colnames is accepted only without withDimnames
  renamed <- adt
  colnames(renamed) <- paste0("x", 1:8)
  expect_warning(altExp(es, "ADT", subsetName = "s1") <- renamed,
                 regexp = "are not the same as")
  altExp(es, "ADT", subsetName = "s1", withDimnames = FALSE) <- renamed
  expect_equal(colnames(altExp(es, "ADT", subsetName = "s1")),
               paste0("c", 1:8))
})

test_that("A subset stores only the altExp assays it adds (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  messages <- capture_messages(
    altExp(es, "ADT", subsetName = "s1") <- adt
  )
  expect_length(messages, 0)
  expect_equal(
    assayNames(altExp(es, "ADT", subsetName = "s1")),
    c("counts", "decontPro")
  )
  expect_equal(assayNames(altExp(es, "ADT")), "counts")
  expect_equal(assayNames(ownAltExp(es, "s1", "ADT")),
               "decontPro")
  # counts stays linked
  altExp(es, "ADT") <- SummarizedExperiment(list(counts = adtCounts + 1L))
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(assay(adt, "counts"), adtCounts[, 1:8] + 1L)
  expect_equal(assay(adt, "decontPro"), adtCounts[, 1:8] / 2)
  # storing what the subset sees stores nothing
  es <- makeAdtFixture()
  altExp(es, "ADT", subsetName = "s1") <- altExp(es, "ADT", subsetName = "s1")
  expect_null(ownAltExp(es, "s1", "ADT"))
})

test_that("A changed linked altExp assay needs unlink (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "counts") <- assay(adt, "counts") + 100L
  messages <- capture_messages(expect_error(
    altExp(es, "ADT", subsetName = "s1") <- adt,
    regexp = paste0("'ADT/counts' in subset 's1' is linked to the main ",
                    "altExp 'ADT'. Set unlink = TRUE or unlink = ",
                    "\"ADT/counts\" to store a separate 'ADT/counts'"),
    fixed = TRUE
  ))
  expect_length(messages, 0)
  expect_null(ownAltExp(es, "s1", "ADT"))
  # a bare name is a main assay, not the altExp's
  expect_error(
    altExp(es, "ADT", subsetName = "s1", unlink = "counts") <- adt,
    regexp = "'ADT/counts' in subset 's1' is linked", fixed = TRUE
  )
  for (unlink in list(TRUE, "ADT/counts")) {
    es2 <- es
    messages <- capture_messages(
      altExp(es2, "ADT", subsetName = "s1", unlink = unlink) <- adt
    )
    expect_equal(
      messages,
      paste0("Subset 's1' now stores its own 'ADT/counts', unlinked from ",
             "the main altExp 'ADT'.\n")
    )
    expect_equal(
      assay(altExp(es2, "ADT", subsetName = "s1"), "counts"),
      adtCounts[, 1:8] + 100L
    )
    expect_equal(assay(altExp(es2, "ADT"), "counts"), adtCounts)
  }
  # also through altExps<-
  expect_error(
    altExps(es, subsetName = "s1") <- list(ADT = adt),
    regexp = "'ADT/counts' in subset 's1' is linked", fixed = TRUE
  )
  # unlink only applies in a subset
  expect_error(
    altExp(es, "ADT", unlink = TRUE) <- altExp(es, "ADT"),
    regexp = "'unlink' only applies when storing in a subset.", fixed = TRUE
  )
  expect_error(
    altExp(es, "ADT", subsetName = "s1", unlink = NA) <- adt,
    regexp = "'unlink' must be TRUE, FALSE", fixed = TRUE
  )
})

test_that("An altExp of another shape replaces the linked one (#58)", {
  es <- makeAdtFixture()
  small <- SummarizedExperiment(list(
    counts = matrix(1L, 1, 8, dimnames = list("p9", paste0("c", 1:8)))
  ))
  expect_error(
    altExp(es, "ADT", subsetName = "s1") <- small,
    regexp = "'ADT/counts' in subset 's1' is linked", fixed = TRUE
  )
  suppressMessages(
    altExp(es, "ADT", subsetName = "s1", unlink = "ADT/counts") <- small
  )
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(rownames(adt), "p9")
  expect_equal(assayNames(adt), "counts")
  expect_equal(assay(altExp(es, "ADT"), "counts"), adtCounts)
})

test_that("A subset's altExp rowData and metadata replace linked ones (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  rowData(adt)$target <- c("CD3", "CD4")
  metadata(adt)$decontPro <- list(iterations = 10)
  altExp(es, "ADT", subsetName = "s1") <- adt
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(rowData(adt)$target, c("CD3", "CD4"))
  expect_equal(metadata(adt)$decontPro, list(iterations = 10))
  expect_equal(ncol(rowData(altExp(es, "ADT"))), 0L)
  own <- ownAltExp(es, "s1", "ADT")
  expect_length(assayNames(own), 0)
  expect_equal(colnames(rowData(own)), "target")
})

test_that("A chained subset sees altExps through its parent (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  altExp(es, "ADT", subsetName = "s1") <- adt
  spikes <- SummarizedExperiment(
    list(counts = matrix(seq_len(24), 3, 8,
                         dimnames = list(NULL, paste0("c", 1:8))))
  )
  altExp(es, "spikes", subsetName = "s1") <- spikes
  es <- createSubset(es, "s2", cols = 3:5, parentAssay = "s1")
  expect_equal(altExpNames(es, subsetName = "s2"),
               c("ADT", "spikes"))
  view <- altExp(es, "ADT", subsetName = "s2")
  expect_equal(colnames(view), paste0("c", 3:5))
  expect_equal(assay(view, "counts"), adtCounts[, 3:5])
  expect_equal(assay(view, "decontPro"), adtCounts[, 3:5] / 2)
  expect_equal(
    as.vector(assay(altExp(es, "spikes", subsetName = "s2"), "counts")),
    as.vector(matrix(seq_len(24), 3, 8)[, 3:5])
  )
  # a change to an assay of the parent subset names where it is stored
  assay(view, "decontPro") <- assay(view, "decontPro") + 1
  expect_error(
    altExp(es, "ADT", subsetName = "s2") <- view,
    regexp = paste0("'ADT/decontPro' in subset 's2' is linked to altExp ",
                    "'ADT' of subset 's1'"),
    fixed = TRUE
  )
  messages <- capture_messages(
    altExp(es, "ADT", subsetName = "s2", unlink = TRUE) <- view
  )
  expect_equal(
    messages,
    paste0("Subset 's2' now stores its own 'ADT/decontPro', unlinked from ",
           "altExp 'ADT' of subset 's1'.\n")
  )
})

test_that("A subset removes and renames only its own altExps (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  altExp(es, "ADT", subsetName = "s1") <- adt
  # NULL removes the subset's part; the linked altExp shows again
  altExp(es, "ADT", subsetName = "s1") <- NULL
  expect_null(ownAltExp(es, "s1", "ADT"))
  expect_equal(altExpNames(es, subsetName = "s1"), "ADT")
  expect_equal(assayNames(altExp(es, "ADT", subsetName = "s1")),
               "counts")
  # altExps<- can't remove a linked altExp
  spikes <- SummarizedExperiment(
    list(counts = matrix(1L, 3, 8, dimnames = list(NULL, paste0("c", 1:8))))
  )
  altExps(es, subsetName = "s1") <- list(spikes = spikes)
  expect_equal(altExpNames(es, subsetName = "s1"),
               c("ADT", "spikes"))
  altExps(es, subsetName = "s1") <- list()
  expect_equal(altExpNames(es, subsetName = "s1"), "ADT")
  # renaming: the subset's own altExps only
  altExp(es, "spikes", subsetName = "s1") <- spikes
  altExpNames(es, subsetName = "s1") <- c("ADT", "ercc")
  expect_equal(altExpNames(es, subsetName = "s1"),
               c("ADT", "ercc"))
  expect_equal(altExpNames(es), "ADT")
  expect_error(
    altExpNames(es, subsetName = "s1") <- c("protein", "ercc"),
    regexp = paste0("Subset 's1' can't rename 'ADT', which is linked to ",
                    "the main altExp 'ADT'."),
    fixed = TRUE
  )
  # names must differ, so an own altExp can't take a linked name, which
  # would hide the linked altExp without unlink
  expect_error(
    altExpNames(es, subsetName = "s1") <- c("ADT", "ADT"),
    regexp = "one different name for each of the 2 altExps", fixed = TRUE
  )
  expect_error(
    altExpNames(es, subsetName = "s1") <- c("ADT", NA),
    regexp = "one different name for each of the 2 altExps", fixed = TRUE
  )
  expect_error(
    altExpNames(es, subsetName = "s1") <- c("ADT", "ercc", "x"),
    regexp = "one different name for each of the 2 altExps", fixed = TRUE
  )
  expect_equal(altExpNames(es, subsetName = "s1"),
               c("ADT", "ercc"))
})

test_that("altExpNames<- rejects values that aren't character", {
  # (#105) other values failed at S4 dispatch, before the package's check
  valueMsg <- "'value' must be a character vector of altExp names."
  classes <- c("SingleCellExperiment", "TreeSummarizedExperiment",
               "SpatialExperiment")
  for (class in classes) {
    es <- makeAdtFixture(class)
    # a factor of the right length, NULL and a number
    expect_error(
      altExpNames(es, subsetName = "s1") <- factor("protein"),
      valueMsg, fixed = TRUE, info = class
    )
    expect_error(altExpNames(es, subsetName = "s1") <- NULL,
                 valueMsg, fixed = TRUE, info = class)
    expect_error(altExpNames(es, subsetName = "s1") <- 1L,
                 valueMsg, fixed = TRUE, info = class)
    expect_error(altExpNames(es) <- factor("protein"),
                 valueMsg, fixed = TRUE, info = class)
    expect_error(altExpNames(es) <- NULL,
                 valueMsg, fixed = TRUE, info = class)
    expect_error(altExpNames(es) <- 1L,
                 valueMsg, fixed = TRUE, info = class)
    # nothing was renamed
    expect_equal(altExpNames(es), "ADT", info = class)
    expect_equal(altExpNames(es, subsetName = "s1"), "ADT",
                 info = class)
    # a character value still renames the main altExp
    altExpNames(es) <- "protein"
    expect_equal(altExpNames(es), "protein", info = class)
    expect_equal(altExpNames(es, subsetName = "s1"), "protein",
                 info = class)
  }
})

test_that("Writes after an unlink don't need unlink again (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "counts") <- assay(adt, "counts") + 100L
  suppressMessages(altExp(es, "ADT", subsetName = "s1", unlink = TRUE) <- adt)
  # s1's own counts is no longer linked
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  messages <- capture_messages(
    altExp(es, "ADT", subsetName = "s1") <- adt
  )
  expect_length(messages, 0)
  expect_equal(assayNames(ownAltExp(es, "s1", "ADT")),
               c("counts", "decontPro"))
  spikes <- SummarizedExperiment(
    list(counts = matrix(1L, 3, 8, dimnames = list(NULL, paste0("c", 1:8))))
  )
  messages <- capture_messages(
    altExp(es, "spikes", subsetName = "s1") <- spikes
  )
  expect_length(messages, 0)
  messages <- capture_messages(
    es2 <- setSubsetExperiment(es, "s1", getSubsetExperiment(es, "s1"))
  )
  expect_length(messages, 0)
  expect_equal(
    assay(altExp(es2, "ADT", subsetName = "s1"), "counts"),
    adtCounts[, 1:8] + 100L
  )
  # also after storing an altExp of another shape
  es <- makeAdtFixture()
  small <- SummarizedExperiment(list(
    counts = matrix(1L, 1, 8, dimnames = list("p9", paste0("c", 1:8)))
  ))
  suppressMessages(altExp(es, "ADT", subsetName = "s1", unlink = TRUE) <- small)
  assay(small, "counts") <- assay(small, "counts") + 1L
  messages <- capture_messages(
    altExp(es, "ADT", subsetName = "s1") <- small
  )
  expect_length(messages, 0)
  expect_equal(
    as.vector(assay(altExp(es, "ADT", subsetName = "s1"), "counts")),
    rep(2L, 8)
  )
})

test_that("A subset's altExp reducedDims replace the linked ones (#58)", {
  es <- makeAdtFixture()
  adtSce <- SingleCellExperiment(list(counts = adtCounts))
  reducedDim(adtSce, "PCA") <- matrix(seq_len(40), 20, 2)
  altExp(es, "ADT") <- adtSce
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(unname(reducedDim(adt, "PCA")),
               matrix(seq_len(40), 20, 2)[1:8, ])
  # storing the same reducedDims stores nothing
  altExp(es, "ADT", subsetName = "s1") <- adt
  expect_null(ownAltExp(es, "s1", "ADT"))
  reducedDim(adt, "PCA") <- matrix(0, 8, 2)
  metadata(adt)$note <- "own"
  altExp(es, "ADT", subsetName = "s1") <- adt
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(unname(reducedDim(adt, "PCA")), matrix(0, 8, 2))
  expect_equal(metadata(adt)$note, "own")
  expect_equal(unname(reducedDim(altExp(es, "ADT"), "PCA")),
               matrix(seq_len(40), 20, 2))
  expect_length(assayNames(ownAltExp(es, "s1", "ADT")), 0)
  # an altExp without reducedDims shows the linked ones and stores nothing
  es <- makeAdtFixture()
  altExp(es, "ADT") <- adtSce
  adt <- altExp(es, "ADT", subsetName = "s1")
  reducedDims(adt) <- list()
  altExp(es, "ADT", subsetName = "s1") <- adt
  expect_null(ownAltExp(es, "s1", "ADT"))
})

test_that("A rename carries what subsets store along (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  altExp(es, "ADT", subsetName = "s1") <- adt
  es <- createSubset(es, "s2", cols = 1:3, parentAssay = "s1")
  adt <- altExp(es, "ADT", subsetName = "s2")
  assay(adt, "zero") <- assay(adt, "counts") * 0L
  altExp(es, "ADT", subsetName = "s2") <- adt
  altExpNames(es) <- "protein"
  expect_equal(altExpNames(es, subsetName = "s1"), "protein")
  expect_equal(
    assayNames(altExp(es, "protein", subsetName = "s2")),
    c("counts", "decontPro", "zero")
  )
  # a parent subset's own altExp: its children's parts follow it
  spikes <- SummarizedExperiment(
    list(counts = matrix(1L, 3, 8, dimnames = list(NULL, paste0("c", 1:8))))
  )
  altExp(es, "spikes", subsetName = "s1") <- spikes
  child <- altExp(es, "spikes", subsetName = "s2")
  assay(child, "logcounts") <- log1p(assay(child, "counts"))
  altExp(es, "spikes", subsetName = "s2") <- child
  altExpNames(es, subsetName = "s1") <- c("protein", "ercc")
  expect_equal(altExpNames(es, subsetName = "s2"),
               c("protein", "ercc"))
  expect_equal(assayNames(altExp(es, "ercc", subsetName = "s2")),
               c("counts", "logcounts"))
  # a rename onto a name a child already stores is an error
  other <- SummarizedExperiment(
    list(counts = matrix(1L, 1, 3, dimnames = list(NULL, paste0("c", 1:3))))
  )
  altExp(es, "other", subsetName = "s2") <- other
  expect_error(
    altExpNames(es, subsetName = "s1") <- c("protein", "other"),
    regexp = "Subset 's2' already stores an altExp called 'other'.",
    fixed = TRUE
  )
  # also when the subset stores only the new name, an altExp of its own
  es <- makeAdtFixture()
  own <- SummarizedExperiment(
    list(counts = matrix(1L, 2, 8, dimnames = list(c("p1", "p2"),
                                                   paste0("c", 1:8))))
  )
  altExp(es, "X", subsetName = "s1") <- own
  expect_error(
    altExpNames(es) <- "X",
    regexp = "Subset 's1' already stores an altExp called 'X'.",
    fixed = TRUE
  )
  expect_equal(altExpNames(es), "ADT")
})

test_that("A subset's whole altExp stays whole (#58)", {
  es <- makeAdtFixture()
  twoRows <- function(value, assays = "counts") {
    m <- matrix(value, 2, 20, dimnames = list(c("r1", "r2"),
                                              paste0("c", 1:20)))
    SummarizedExperiment(stats::setNames(rep(list(m), length(assays)),
                                         assays))
  }
  own <- twoRows(5L)[, 1:8]
  suppressMessages(altExp(es, "ADT", subsetName = "s1", unlink = TRUE) <- own)
  # the main ADT takes the same rows: s1's ADT still replaces it
  expect_warning(
    altExp(es, "ADT") <- twoRows(1L, c("counts", "other")), regexp = NA
  )
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(assayNames(adt), "counts")
  expect_equal(as.vector(assay(adt, "counts")), rep(5L, 16))
  # and is kept when the main ADT is reshaped
  expect_warning(
    altExp(es, "ADT") <- SummarizedExperiment(list(counts = adtCounts)),
    regexp = NA
  )
  expect_equal(rownames(altExp(es, "ADT", subsetName = "s1")),
               c("r1", "r2"))
  # and stays whole through later writes of other altExps and round trips
  altExp(es, "ADT") <- twoRows(1L, c("counts", "other"))
  altExp(es, "B", subsetName = "s1") <- own
  es <- setSubsetExperiment(es, "s1", getSubsetExperiment(es, "s1"))
  expect_equal(assayNames(altExp(es, "ADT", subsetName = "s1")),
               "counts")
  expect_warning(
    altExp(es, "ADT") <- SummarizedExperiment(list(counts = adtCounts)),
    regexp = NA
  )
  expect_equal(rownames(altExp(es, "ADT", subsetName = "s1")),
               c("r1", "r2"))
  # an altExp the main object adds under a name s1 already stores is
  # hidden by s1's
  altExp(es, "X", subsetName = "s1") <- own
  altExp(es, "X") <- twoRows(1L, c("counts", "other"))
  expect_equal(assayNames(altExp(es, "X", subsetName = "s1")),
               "counts")
})

test_that("Objects saved before pieces were recorded read as before (#58)", {
  es <- makeAdtFixture()
  # a full copy stored as earlier versions did, with no record of pieces
  subsets <- ExperimentSubset:::.subsets(es)
  internal <- ExperimentSubset:::.internalAssay(subsets[["s1"]])
  copy <- SummarizedExperiment(list(counts = adtCounts[, 1:8] + 5L))
  altExp(internal, "ADT") <- copy
  subsets[["s1"]] <- ExperimentSubset:::`.internalAssay<-`(
    subsets[["s1"]], value = internal
  )
  es <- ExperimentSubset:::`.subsets<-`(es, value = subsets)
  altExp(es, "ADT") <- SummarizedExperiment(
    list(counts = adtCounts, other = adtCounts * 2L)
  )
  # the copy's counts hide the main ADT's, whose other assay shows too
  adt <- altExp(es, "ADT", subsetName = "s1")
  expect_equal(assayNames(adt), c("counts", "other"))
  expect_equal(assay(adt, "counts"), adtCounts[, 1:8] + 5L)
})

test_that("combineCols carries what subsets store along (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  altExp(es, "ADT", subsetName = "s1") <- adt
  # a plain object of 3 cells whose ADT has the given proteins
  makeOther <- function(proteins) {
    counts <- matrix(1L, 10, 3, dimnames = list(paste0("g", 1:10),
                                                paste0("n", 1:3)))
    other <- SingleCellExperiment(list(counts = counts))
    altExp(other, "ADT") <- SummarizedExperiment(list(
      counts = matrix(1L, length(proteins), 3,
                      dimnames = list(proteins, paste0("n", 1:3)))
    ))
    other
  }
  # the same proteins: nothing changes
  expect_warning(
    out <- combineCols(es, makeOther(c("p1", "p2"))), regexp = NA
  )
  expect_equal(assayNames(altExp(out, "ADT", subsetName = "s1")),
               c("counts", "decontPro"))
  # a third protein: ADT gets another row, and s1's part is dropped
  expect_warning(
    out <- combineCols(es, makeOther(c("p1", "p2", "p3"))),
    regexp = "Dropped what subset 's1' stored in altExp 'ADT'", fixed = TRUE
  )
  expect_equal(dim(altExp(out, "ADT", subsetName = "s1")),
               c(3L, 8L))
  expect_equal(assayNames(altExp(out, "ADT", subsetName = "s1")),
               "counts")
})

test_that("Removing or reshaping an altExp drops what subsets added (#58)", {
  es <- makeAdtFixture()
  adt <- altExp(es, "ADT", subsetName = "s1")
  assay(adt, "decontPro") <- assay(adt, "counts") / 2
  altExp(es, "ADT", subsetName = "s1") <- adt
  # new values keep the subset's part
  expect_warning(
    altExp(es, "ADT") <- SummarizedExperiment(list(counts = adtCounts + 1L)),
    regexp = NA
  )
  expect_equal(assayNames(altExp(es, "ADT", subsetName = "s1")),
               c("counts", "decontPro"))
  dropped <- paste0("Dropped what subset 's1' stored in altExp 'ADT': the ",
                    "altExp it added to was removed, or now has other rows ",
                    "or another class.")
  # other rows
  es2 <- es
  expect_warning(altExp(es2, "ADT") <- altExp(es2, "ADT")[1, ],
                 regexp = dropped, fixed = TRUE)
  expect_null(ownAltExp(es2, "s1", "ADT"))
  expect_equal(dim(altExp(es2, "ADT", subsetName = "s1")),
               c(1L, 8L))
  # removed, one or all
  es2 <- es
  expect_warning(altExp(es2, "ADT") <- NULL,
                 regexp = dropped, fixed = TRUE)
  expect_length(altExpNames(es2, subsetName = "s1"), 0)
  es2 <- es
  expect_warning(altExps(es2) <- list(),
                 regexp = dropped, fixed = TRUE)
  expect_length(altExpNames(es2, subsetName = "s1"), 0)
  # a whole altExp of the subset's own is kept
  es3 <- makeAdtFixture()
  small <- SummarizedExperiment(list(
    counts = matrix(1L, 1, 8, dimnames = list("p9", paste0("c", 1:8)))
  ))
  suppressMessages(
    altExp(es3, "ADT", subsetName = "s1", unlink = TRUE) <- small
  )
  expect_warning(altExp(es3, "ADT") <- NULL, regexp = NA)
  expect_equal(rownames(altExp(es3, "ADT", subsetName = "s1")),
               "p9")
  # a parent subset's change reaches its children, also through
  # setSubsetExperiment()
  es4 <- makeAdtFixture()
  es4 <- createSubset(es4, "s2", cols = 1:3, parentAssay = "s1")
  adt <- altExp(es4, "ADT", subsetName = "s2")
  assay(adt, "zero") <- assay(adt, "counts") * 0L
  altExp(es4, "ADT", subsetName = "s2") <- adt
  expect_warning(
    suppressMessages(
      altExp(es4, "ADT", subsetName = "s1", unlink = TRUE) <- small
    ),
    regexp = "Dropped what subset 's2' stored in altExp 'ADT'", fixed = TRUE
  )
  es5 <- makeAdtFixture()
  spikes <- SummarizedExperiment(
    list(counts = matrix(1L, 3, 8, dimnames = list(NULL, paste0("c", 1:8))))
  )
  altExp(es5, "spikes", subsetName = "s1") <- spikes
  es5 <- createSubset(es5, "s2", cols = 1:3, parentAssay = "s1")
  child <- altExp(es5, "spikes", subsetName = "s2")
  assay(child, "logcounts") <- log1p(assay(child, "counts"))
  altExp(es5, "spikes", subsetName = "s2") <- child
  sub <- getSubsetExperiment(es5, "s1")
  altExp(sub, "spikes") <- NULL
  expect_warning(
    es5 <- setSubsetExperiment(es5, "s1", sub),
    regexp = "Dropped what subset 's2' stored in altExp 'spikes'",
    fixed = TRUE
  )
  expect_equal(altExpNames(es5, subsetName = "s2"), "ADT")
})

test_that("setSubsetExperiment stores only changed altExp assays (#58)", {
  es <- makeAdtFixture()
  sub <- getSubsetExperiment(es, "s1")
  # a round trip stores no copy of ADT
  es2 <- setSubsetExperiment(es, "s1", sub)
  expect_null(ownAltExp(es2, "s1", "ADT"))
  expect_equal(altExpNames(es2, subsetName = "s1"), "ADT")
  # a new assay in ADT is stored without unlink
  assay(altExp(sub, "ADT"), "decontPro") <- adtCounts[, 1:8] / 2
  es2 <- setSubsetExperiment(es, "s1", sub)
  expect_equal(assayNames(ownAltExp(es2, "s1", "ADT")),
               "decontPro")
  # changed linked assays, main and altExp, are named in one error
  changed <- sub
  assay(changed, "counts") <- as.matrix(assay(changed, "counts")) + 1
  assay(altExp(changed, "ADT"), "counts") <- adtCounts[, 1:8] + 1L
  messages <- capture_messages(expect_error(
    setSubsetExperiment(es, "s1", changed),
    regexp = paste0("'counts' in subset 's1' is linked to the main assay ",
                    "'counts' and 'ADT/counts' to the main altExp 'ADT'. ",
                    "Set unlink = TRUE or unlink = c(\"counts\", ",
                    "\"ADT/counts\")"),
    fixed = TRUE
  ))
  expect_length(messages, 0)
  expect_error(
    setSubsetExperiment(es, "s1", changed, unlink = "counts"),
    regexp = "'ADT/counts' in subset 's1' is linked", fixed = TRUE
  )
  messages <- capture_messages(
    es2 <- setSubsetExperiment(es, "s1", changed, unlink = TRUE)
  )
  expect_length(messages, 2)
  expect_match(messages[2], "its own 'ADT/counts'", fixed = TRUE)
  expect_equal(
    assay(altExp(es2, "ADT", subsetName = "s1"), "counts"),
    adtCounts[, 1:8] + 1L
  )
})

test_that("TreeSE and SpatialExperiment subsets see altExps (#58)", {
  for (class in c("TreeSummarizedExperiment", "SpatialExperiment")) {
    es <- makeAdtFixture(class)
    expect_equal(altExpNames(es, subsetName = "s1"), "ADT",
                 info = class)
    expect_equal(
      assay(altExp(es, "ADT", subsetName = "s1"), "counts"),
      adtCounts[, 1:8], info = class
    )
    sub <- getSubsetExperiment(es, "s1")
    expect_equal(altExpNames(sub), "ADT", info = class)
  }
})

test_that("createSubset() doesn't build the parent assay (#36)", {
  es <- bracketExample()$es
  # by name and by position, from a main assay, a subset, an assay stored
  # in a subset, and a subset of a subset
  cases <- list(
    fromMain = list(rows = c("g2", "g4"), cols = 3:5,
                    parentAssay = "counts"),
    fromSubset = list(rows = 2:3, cols = c("c2", "c5"), parentAssay = "s1"),
    fromStored = list(rows = c("g1", "g3"), cols = 1:2,
                      parentAssay = "s1/doubled"),
    fromChained = list(rows = 1:2, cols = c("c4", "c6"),
                       parentAssay = "s1a")
  )
  makeAll <- function(es) {
    for (name in names(cases))
      es <- do.call(createSubset, c(list(es, name), cases[[name]]))
    es
  }
  expected <- makeAll(es)
  local_mocked_bindings(
    .assay = function(...) stop("createSubset() built the parent assay.")
  )
  actual <- makeAll(es)
  subsets <- ExperimentSubset:::.subsets
  expect_identical(subsets(actual), subsets(expected))
})

test_that("createSubset() matches row names stored only on the assay (#36)", {
  counts <- matrix(as.numeric(seq_len(200)), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  es <- ExperimentSubset(SingleCellExperiment(list(counts = counts)))
  # the object loses its row names, but the stored assay keeps them
  rownames(es) <- NULL
  es <- createSubset(es, "s1", rows = 2:6)
  expect_null(subsetRownames(es, "s1"))
  byName <- createSubset(es, "child", rows = c("g3", "g5"),
                         parentAssay = "s1")
  byPosition <- createSubset(es, "child", rows = c(2L, 4L),
                             parentAssay = "s1")
  subsets <- ExperimentSubset:::.subsets
  expect_identical(subsets(byName), subsets(byPosition))
})

test_that("createSubset() needs a named first assay or parentAssay (#36)", {
  counts <- matrix(as.numeric(1:20), nrow = 4)
  noName <- paste("'parentAssay' is needed: 'x' has no named first assay",
                  "to make the subset from.")
  # no assays, unnamed assays, and an unnamed first assay
  for (value in list(list(), list(counts), list(counts, counts = counts))) {
    # unnamed assays only in an object saved before they were refused (#124)
    sce <- SingleCellExperiment(list(counts = counts))
    assays(sce, withDimnames = FALSE) <- value
    es <- savedEs(sce)
    expect_error(createSubset(es, "s1", rows = 1:2), noName, fixed = TRUE,
                 info = paste(length(value), "assays"))
  }
})

test_that("createSubset() stops when a parent subset lost its assay (#36)", {
  es <- bracketExample()$es
  # s1 made from an assay that is gone: removing it stops (#122) and a
  # rename is followed (#126), so set the parent directly
  es <- setParent(es, "s1", "raw")
  expect_error(createSubset(es, "child", rows = 1:2, parentAssay = "s1"),
               "'raw' is not an assay of subset 's1'.", fixed = TRUE)

  # a subset from before parents were recorded reads its own "counts";
  # s2 stores none
  es <- bracketExample()$es
  subsets <- ExperimentSubset:::.subsets(es)
  s2 <- subsets[["s2"]]
  subsets[["s2"]] <- ExperimentSubset:::AssaySubset(
    subsetName = "s2",
    rowIndices = ExperimentSubset:::.rowIndices(s2),
    colIndices = ExperimentSubset:::.colIndices(s2),
    parentAssay = NULL,
    internalAssay = ExperimentSubset:::.internalAssay(s2)
  )
  es <- ExperimentSubset:::`.subsets<-`(es, subsets)
  expect_error(assay(es, "s2"))
  expect_error(createSubset(es, "child", rows = 1:2, parentAssay = "s2"),
               "'counts' is not an assay of subset 's2'.", fixed = TRUE)
})

test_that("A parent cycle stops instead of hanging (#36)", {
  es <- bracketExample()$es
  # s1a is made from s1; make s1 point back to s1a
  subsets <- ExperimentSubset:::.subsets(es)
  s1 <- subsets[["s1"]]
  subsets[["s1"]] <- ExperimentSubset:::AssaySubset(
    subsetName = "s1",
    rowIndices = ExperimentSubset:::.rowIndices(s1),
    colIndices = ExperimentSubset:::.colIndices(s1),
    parentAssay = "s1a",
    internalAssay = ExperimentSubset:::.internalAssay(s1)
  )
  es <- ExperimentSubset:::`.subsets<-`(es, subsets)
  cycle <- "does not lead to a main assay"
  expect_error(subsetParent(es, "s1a"), cycle)
  expect_error(subsetParent(es, "s1/doubled"), cycle)
  expect_error(assay(es, "s1a"), cycle)
  expect_error(createSubset(es, "child", rows = 1, parentAssay = "s1a"),
               cycle)
})

# Subsets whose parent goes away (#122) -------------------------------------

# A SingleCellExperiment with counts and logcounts and four subsets: s,
# made from counts, with its own assay scaled; t, made from s/scaled; u,
# made from s; and w, made from logcounts (#122)
makeParentEs <- function() {
  m <- matrix(as.numeric(1:40), nrow = 4,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  es <- ExperimentSubset(SingleCellExperiment(list(counts = m,
                                                   logcounts = log1p(m))))
  es <- createSubset(es, "s", rows = 1:3, cols = 2:7, parentAssay = "counts")
  es <- setSubsetAssay(es, "s", assay(es, "s") * 2, "scaled")
  es <- createSubset(es, "t", rows = 1:2, cols = 1:3,
                     parentAssay = "s/scaled")
  es <- createSubset(es, "u", rows = 2:3, cols = 2:4, parentAssay = "s")
  createSubset(es, "w", rows = 1:2, cols = 1:2, parentAssay = "logcounts")
}

# The assays each subset of es sees, by subset and assay, in name order
subsetViews <- function(es, names = subsetNames(es)) {
  views <- lapply(names, function(name) {
    seen <- sort(subsetAssayNames(es, name))
    out <- lapply(seen, function(a) getSubsetAssay(es, name, a))
    names(out) <- seen
    out
  })
  names(views) <- names
  views
}

dependentsHint <- function(n) {
  if (n == 1)
    return(paste0(" Use dependents = \"keep\" to keep it, with its own copy ",
                  "of that data, or dependents = \"remove\" to remove it ",
                  "and the subsets made from it."))
  paste0(" Use dependents = \"keep\" to keep them, with their own copy of ",
         "that data, or dependents = \"remove\" to remove them and the ",
         "subsets made from them.")
}

# Subsets made from an altExp (#92) ----------------------------------------

# A small CITE-seq-like object: 10 genes and 20 cells, with an altExp
# "ADT" of 4 proteins, the last an isotype control, and a rowData column.
# Subset "clean" holds cells 3 to 14; with cleanClr, its ADT stores its
# own "clr". adt picks the class of ADT
makeAdtEs <- function(cleanClr = TRUE, adt = c("sce", "se")) {
  adt <- match.arg(adt)
  set.seed(2)
  counts <- matrix(rpois(200, lambda = 5), nrow = 10,
                   dimnames = list(paste0("gene", 1:10),
                                   paste0("cell", 1:20)))
  adtCounts <- matrix(rpois(80, lambda = 20), nrow = 4,
                      dimnames = list(c("CD3", "CD4", "CD8", "Isotype"),
                                      colnames(counts)))
  if (adt == "sce") {
    adtObject <- SingleCellExperiment(list(counts = adtCounts))
  } else {
    adtObject <- SummarizedExperiment(list(counts = adtCounts))
  }
  rowData(adtObject)$isotype <- c(FALSE, FALSE, FALSE, TRUE)
  es <- ExperimentSubset(list(counts = counts))
  es$batch <- rep(c("a", "b"), 10)
  altExp(es, "ADT") <- adtObject
  es <- createSubset(es, "clean", cols = 3:14)
  if (cleanClr) {
    cleanAdt <- altExp(es, "ADT", subsetName = "clean")
    assay(cleanAdt, "clr") <- log1p(assay(cleanAdt, "counts"))
    altExp(es, "ADT", subsetName = "clean") <- cleanAdt
  }
  es
}

test_that("createSubset(altExp =) makes a subset of the main altExp (#92)", {
  es <- makeAdtEs()
  adtCounts <- assay(altExp(es, "ADT"), "counts")
  es <- createSubset(es, "adt", rows = c("CD3", "CD8"), cols = 2:5,
                     altExp = "ADT")
  expect_equal(subsetDim(es, "adt"), c(2L, 4L))
  expect_equal(subsetRownames(es, "adt"), c("CD3", "CD8"))
  expect_equal(subsetColnames(es, "adt"), paste0("cell", 2:5))
  expect_equal(assay(es, "adt"), adtCounts[c("CD3", "CD8"), 2:5])
  expect_equal(subsetAssayNames(es, "adt"), "counts")
  expect_equal(subsetParent(es, "adt"), list("ADT/counts"))
  # rows by position, the default parentAssay: ADT's first assay
  es <- createSubset(es, "adt2", rows = 1:2, altExp = "ADT")
  expect_equal(assay(es, "adt2"), adtCounts[1:2, ])
  expect_equal(subsetParent(es, "adt2"), list("ADT/counts"))
  # the main object and its other subsets don't change
  expect_equal(dim(es), c(10L, 20L))
  expect_equal(assay(es, "clean"), assay(es, "counts")[, 3:14])
})

test_that("createSubset(altExp =) starts from a subset's view (#92)", {
  es <- makeAdtEs()
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean/clr", altExp = "ADT")
  expect_equal(assay(es, "clean.antibodies"), assay(cleanAdt, "clr")[1:3, ])
  expect_equal(assay(es, "clean.antibodies/counts"),
               assay(cleanAdt, "counts")[1:3, ])
  expect_equal(subsetAssayNames(es, "clean.antibodies"), c("counts", "clr"))
  expect_equal(subsetColnames(es, "clean.antibodies"), paste0("cell", 3:14))
  expect_equal(subsetParent(es, "clean.antibodies"),
               list("clean/ADT/clr", "clean", "counts"))
  # cols are relative to clean; "clean" alone is its first ADT assay,
  # recorded explicitly
  es <- createSubset(es, "two", rows = c("CD4", "CD8"), cols = c(1, 3),
                     parentAssay = "clean", altExp = "ADT")
  expect_equal(subsetColnames(es, "two"), c("cell3", "cell5"))
  expect_equal(assay(es, "two"),
               assay(cleanAdt, "counts")[c("CD4", "CD8"), c(1, 3)])
  expect_equal(subsetParent(es, "two"),
               list("clean/ADT/counts", "clean", "counts"))
})

test_that("createSubset(altExp =) checks its arguments (#92)", {
  es <- makeAdtEs()
  se <- ExperimentSubset(SummarizedExperiment(
    list(counts = assay(es, "counts"))
  ))
  expect_error(createSubset(se, "a", altExp = "ADT"),
               paste0("'altExp' needs an object with altExps, such as a ",
                      "SubsetSingleCellExperiment; 'x' is a ",
                      "SubsetSummarizedExperiment."), fixed = TRUE)
  expect_error(createSubset(es, "a", altExp = c("ADT", "ADT")),
               "'altExp' must be NULL or a single, non-empty character",
               fixed = TRUE)
  expect_error(createSubset(es, "a", altExp = "HTO"),
               "'HTO' is not an altExp of the main object.", fixed = TRUE)
  expect_error(createSubset(es, "a", parentAssay = "clean", altExp = "HTO"),
               "'HTO' is not an altExp of subset 'clean'.", fixed = TRUE)
  expect_error(createSubset(es, "a", parentAssay = "clr", altExp = "ADT"),
               "'clr' is not an assay of altExp 'ADT'.", fixed = TRUE)
  expect_error(createSubset(es, "a", parentAssay = "clean/nope",
                            altExp = "ADT"),
               "'nope' is not an assay of altExp 'ADT' of subset 'clean'.",
               fixed = TRUE)
  expect_error(createSubset(es, "a", rows = "CD99", altExp = "ADT"),
               "Selected rows not available in the specified assay.",
               fixed = TRUE)
  es <- createSubset(es, "adt", rows = 1:2, altExp = "ADT")
  expect_error(createSubset(es, "a", parentAssay = "adt", altExp = "ADT"),
               paste0("Subset 'adt' is made from altExp 'ADT', so a subset ",
                      "of it can't use 'altExp'; leave 'altExp' out to ",
                      "subset its rows."), fixed = TRUE)
  expect_equal(subsetNames(es), c("clean", "adt"))
})

test_that("A subset made from an altExp stores its own data (#92)", {
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean/clr", altExp = "ADT")
  scaled <- assay(es, "clean.antibodies") * 2
  es <- setSubsetAssay(es, "clean.antibodies", scaled, "scaled")
  expect_equal(subsetAssayNames(es, "clean.antibodies"),
               c("counts", "clr", "scaled"))
  expect_equal(assay(es, "clean.antibodies/scaled"), scaled)
  # a linked assay needs unlink, and messages name where it is linked from
  expect_error(setSubsetAssay(es, "clean.antibodies", scaled, "clr"),
               paste0("'clr' in subset 'clean.antibodies' is linked to ",
                      "altExp 'ADT' of subset 'clean'."), fixed = TRUE)
  expect_error(setSubsetAssay(es, "clean.antibodies", scaled, "counts"),
               "is linked to the main altExp 'ADT'.", fixed = TRUE)
  expect_message(
    unlinked <- setSubsetAssay(es, "clean.antibodies", scaled, "clr",
                               unlink = TRUE),
    "unlinked from altExp 'ADT' of subset 'clean'.", fixed = TRUE
  )
  expect_equal(assay(unlinked, "clean.antibodies"), scaled)
  expect_equal(assay(altExp(unlinked, "ADT", subsetName = "clean"), "clr"),
               assay(altExp(es, "ADT", subsetName = "clean"), "clr"))
  # a PCA of its cells
  pca <- matrix(seq_len(24), nrow = 12)
  reducedDim(es, "PCA", subsetName = "clean.antibodies") <- pca
  expect_equal(reducedDimNames(es, subsetName = "clean.antibodies"), "PCA")
  expect_equal(unname(reducedDim(es, "PCA", subsetName = "clean.antibodies")),
               pca)
  # a subset of a SummarizedExperiment altExp can't hold one
  seEs <- makeAdtEs(cleanClr = FALSE, adt = "se")
  seEs <- createSubset(seEs, "adt", rows = 1:2, altExp = "ADT")
  expect_s4_class(getSubsetExperiment(seEs, "adt"), "SummarizedExperiment")
  expect_false(is(getSubsetExperiment(seEs, "adt"), "SingleCellExperiment"))
  expect_error(reducedDim(seEs, "PCA", subsetName = "adt") <-
                 matrix(seq_len(40), nrow = 20), "reducedDim")
})

test_that("Subsets made from an altExp-rooted subset index its rows (#92)", {
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean/clr", altExp = "ADT")
  es <- createSubset(es, "cd", rows = 2:3, cols = 1:4,
                     parentAssay = "clean.antibodies")
  expect_equal(assay(es, "cd"), assay(es, "clean.antibodies")[2:3, 1:4])
  expect_equal(subsetRownames(es, "cd"), c("CD4", "CD8"))
  expect_equal(subsetColnames(es, "cd"), paste0("cell", 3:6))
  expect_equal(subsetParent(es, "cd"),
               list("clean.antibodies", "clean/ADT/clr", "clean", "counts"))
  es <- createSubset(es, "cdCounts", rows = 1,
                     parentAssay = "clean.antibodies/counts")
  expect_equal(assay(es, "cdCounts"),
               assay(es, "clean.antibodies/counts")[1, , drop = FALSE])
  out <- getSubsetExperiment(es, "cd")
  expect_s4_class(out, "SingleCellExperiment")
  expect_equal(dim(out), c(2L, 4L))
  expect_equal(rowData(out)$isotype, c(FALSE, FALSE))
})

test_that("rowData, colData and getSubsetExperiment() of an altExp subset", {
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = c(1, 4),
                     parentAssay = "clean/clr", altExp = "ADT")
  rows <- rowData(es, subsetName = "clean.antibodies", parentRowData = TRUE)
  expect_equal(rows$isotype, c(FALSE, TRUE))
  expect_equal(rownames(rows), c("CD3", "Isotype"))
  ownRows <- rowData(es, subsetName = "clean.antibodies",
                     parentRowData = FALSE)
  expect_equal(ncol(ownRows), 0)
  cols <- colData(es, subsetName = "clean.antibodies", parentColData = TRUE)
  expect_equal(cols$batch, es$batch[3:14])

  out <- getSubsetExperiment(es, "clean.antibodies")
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")
  expect_s4_class(out, "SingleCellExperiment")
  expect_equal(dim(out), c(2L, 12L))
  expect_equal(assayNames(out), c("clr", "counts"))
  expect_equal(assay(out, "clr"), assay(cleanAdt, "clr")[c(1, 4), ])
  expect_equal(rowData(out)$isotype, c(FALSE, TRUE))
  expect_equal(out$batch, es$batch[3:14])
  expect_equal(altExpNames(out), character(0))

  # a tool adds an assay and a PCA; the linked assays stay linked
  assay(out, "scaled") <- assay(out, "clr") * 2
  reducedDim(out, "PCA") <- matrix(seq_len(24), nrow = 12)
  es <- setSubsetExperiment(es, "clean.antibodies", out)
  expect_equal(subsetAssayNames(es, "clean.antibodies"),
               c("counts", "clr", "scaled"))
  stored <- ExperimentSubset:::.subsets(es)[["clean.antibodies"]]
  expect_equal(assayNames(ExperimentSubset:::.internalAssay(stored)),
               "scaled")
  expect_equal(reducedDimNames(es, subsetName = "clean.antibodies"), "PCA")
})

test_that("A subset made from an altExp sees only altExps below it (#92)", {
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean/clr", altExp = "ADT")
  expect_equal(altExpNames(es, subsetName = "clean"), "ADT")
  expect_equal(altExpNames(es, subsetName = "clean.antibodies"),
               character(0))
  extra <- SummarizedExperiment(list(counts = matrix(1, 2, 12)))
  colnames(extra) <- subsetColnames(es, "clean.antibodies")
  altExp(es, "extra", subsetName = "clean.antibodies") <- extra
  es <- createSubset(es, "cd", rows = 1:2, parentAssay = "clean.antibodies")
  expect_equal(altExpNames(es, subsetName = "clean.antibodies"), "extra")
  expect_equal(altExpNames(es, subsetName = "cd"), "extra")
  expect_equal(dim(altExp(es, "extra", subsetName = "cd")), c(2L, 12L))
})

test_that("subsetSummary() shows the altExp a subset was made from (#92)", {
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean/clr", altExp = "ADT")
  expect_output(subsetSummary(es),
                "clean.antibodies +3, 12 +clean/ADT/clr -> clean -> counts")
})

test_that("x[i, j] cuts the cells of an altExp subset, not its rows (#92)", {
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = 2:4,
                     parentAssay = "clean/clr", altExp = "ADT")
  es <- createSubset(es, "cd", cols = 1:6, parentAssay = "clean.antibodies")
  fewerGenes <- es[1:5, ]
  expect_equal(subsetRownames(fewerGenes, "clean.antibodies"),
               c("CD4", "CD8", "Isotype"))
  expect_equal(assay(fewerGenes, "clean.antibodies"),
               assay(es, "clean.antibodies"))
  fewerCells <- es[, 5:20]
  expect_equal(subsetColnames(fewerCells, "clean.antibodies"),
               paste0("cell", 5:14))
  expect_equal(assay(fewerCells, "clean.antibodies"),
               assay(es, "clean.antibodies")[, 3:12])
  expect_equal(subsetColnames(fewerCells, "cd"), paste0("cell", 5:8))
  expect_equal(subsetRownames(fewerCells, "cd"), c("CD4", "CD8", "Isotype"))
})

test_that("altExp subsets follow their features by name (#92)", {
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "adt", rows = c("CD4", "Isotype", "CD3"),
                     cols = 1:6, altExp = "ADT")
  es <- createSubset(es, "below", rows = 2:3, parentAssay = "adt")
  setSubsetAssay(es, "adt", assay(es, "adt") + 1, "plusOne") -> es
  # drop the isotype control from the main ADT, in another order
  noIsotype <- es
  altExp(noIsotype, "ADT") <- altExp(es, "ADT")[c("CD8", "CD3", "CD4"), ]
  expect_equal(subsetRownames(noIsotype, "adt"), c("CD4", "CD3"))
  expect_equal(assay(noIsotype, "adt/counts"),
               assay(altExp(es, "ADT"), "counts")[c("CD4", "CD3"), 1:6])
  expect_equal(assay(noIsotype, "adt/plusOne"),
               assay(es, "adt/plusOne")[c(1, 3), ])
  expect_equal(subsetRownames(noIsotype, "below"), "CD3")
  expect_equal(assay(noIsotype, "below"),
               assay(es, "below")[2, , drop = FALSE])
  # no names on either side and the same number of rows: no change
  unnamed <- makeAdtEs(cleanClr = FALSE)
  adt <- altExp(unnamed, "ADT")
  rownames(adt) <- NULL
  altExp(unnamed, "ADT") <- adt
  unnamed <- createSubset(unnamed, "adt", rows = 2:3, altExp = "ADT")
  assay(adt, "counts") <- assay(adt, "counts") + 1L
  same <- unnamed
  altExp(same, "ADT") <- adt
  expect_equal(assay(same, "adt"), assay(adt, "counts")[2:3, ])
  # other rows without names can't be matched
  expect_error(altExp(unnamed, "ADT") <- adt[1:3, ],
               paste0("Subset 'adt' can't follow the new rows of altExp ",
                      "'ADT': they have no names to match."), fixed = TRUE)
})

test_that("altExp subsets follow a subset's own whole altExp (#92)", {
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "clean.antibodies", rows = c("CD3", "Isotype"),
                     parentAssay = "clean", altExp = "ADT")
  # clean stores its own ADT without the isotype control, whole
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[1:3, ]
  expect_message(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt,
    "now stores its own 'ADT/counts'"
  )
  expect_equal(subsetRownames(es, "clean.antibodies"), "CD3")
  expect_equal(assay(es, "clean.antibodies"),
               assay(cleanAdt, "counts")["CD3", , drop = FALSE])
})

test_that("Renaming an altExp carries along to subsets made from it (#92)", {
  es <- makeAdtEs()
  es <- createSubset(es, "adt", rows = 1:2, altExp = "ADT")
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean/clr", altExp = "ADT")
  before <- assay(es, "clean.antibodies")
  altExpNames(es) <- "protein"
  expect_equal(subsetParent(es, "adt"), list("protein/counts"))
  expect_equal(subsetParent(es, "clean.antibodies"),
               list("clean/protein/clr", "clean", "counts"))
  expect_equal(assay(es, "clean.antibodies"), before)
  expect_equal(assay(es, "adt"),
               assay(altExp(es, "protein"), "counts")[1:2, ])
})

test_that("Removing an altExp drops the subsets made from it (#92)", {
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "adt", rows = 1:2, altExp = "ADT")
  es <- createSubset(es, "below", rows = 1, parentAssay = "adt")
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean", altExp = "ADT")
  removed <- es
  # stops by default (#122), and offers to keep them (#127)
  expect_error(
    altExp(removed, "ADT") <- NULL,
    paste0("altExp 'ADT' is the parent of subsets 'adt' and ",
           "'clean.antibodies'.", dependentsHint(2)), fixed = TRUE
  )
  expect_identical(removed, es)
  expect_warning(
    altExp(removed, "ADT", dependents = "remove") <- NULL,
    paste0("Removed subsets 'adt', 'below' and 'clean.antibodies': the ",
           "altExp 'ADT' they were made from was removed."), fixed = TRUE
  )
  expect_equal(subsetNames(removed), "clean")
  # nothing is said about keeping when the change then stops
  # other rows without names, which subsets can't follow
  noNames <- SingleCellExperiment(list(other = matrix(1, 4, 20)))
  colnames(noNames) <- colnames(es)
  unchanged <- es
  expect_length(capture_messages(
    expect_error(altExp(unchanged, "ADT", dependents = "keep") <- noNames,
                 "they have no names to match", fixed = TRUE)
  ), 0)
  expect_identical(unchanged, es)
  removed <- es
  expect_warning(altExps(removed, dependents = "remove") <- list(),
                 "Removed subsets")
  expect_equal(subsetNames(removed), "clean")
  # clean's own whole ADT stays, so subsets made from it stay
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[1:3, ]
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  expect_warning(altExp(es, "ADT", dependents = "remove") <- NULL,
                 "Removed subsets 'adt' and 'below':", fixed = TRUE)
  expect_equal(subsetNames(es), c("clean", "clean.antibodies"))
  expect_equal(assay(es, "clean.antibodies"), assay(cleanAdt, "counts"))
})

test_that("A new altExp class carries along to subsets made from it", {
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "adt", rows = 1:2, altExp = "ADT")
  es <- createSubset(es, "below", rows = 1, parentAssay = "adt")
  # as() to SummarizedExperiment drops a SingleCellExperiment's rownames
  adt <- as(altExp(es, "ADT"), "SummarizedExperiment")
  rownames(adt) <- rownames(altExp(es, "ADT"))
  altExp(es, "ADT") <- adt
  expect_equal(assay(es, "below"), assay(adt, "counts")[1, , drop = FALSE])
  for (name in c("adt", "below")) {
    out <- getSubsetExperiment(es, name)
    expect_false(is(out, "SingleCellExperiment"))
    expect_s4_class(out, "SummarizedExperiment")
  }
})

test_that("Combining objects keeps subsets made from an altExp (#92)", {
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "adt", rows = c("CD3", "CD8"), cols = 2:5,
                     altExp = "ADT")
  # other cells, the same genes and proteins
  other <- makeAdtEs(cleanClr = FALSE)
  colnames(other) <- paste0("other", 1:20)
  other <- ExperimentSubset(as(other, "SingleCellExperiment"))
  both <- cbind(other, es)
  expect_equal(subsetColnames(both, "adt"), paste0("cell", 2:5))
  expect_equal(assay(both, "adt"), assay(es, "adt"))
  # other genes, the same cells and proteins
  genes <- makeAdtEs(cleanClr = FALSE)
  rownames(genes) <- paste0("other", 1:10)
  genes <- ExperimentSubset(as(genes, "SingleCellExperiment"))
  stacked <- rbind(genes, es)
  expect_equal(subsetRownames(stacked, "adt"), c("CD3", "CD8"))
  expect_equal(assay(stacked, "adt"), assay(es, "adt"))
  # other cells and proteins: the proteins are matched by name
  proteins <- makeAdtEs(cleanClr = FALSE)
  colnames(proteins) <- paste0("other", 1:20)
  proteins <- ExperimentSubset(as(proteins, "SingleCellExperiment"))
  adt <- altExp(proteins, "ADT")[2:3, ]
  rownames(adt) <- c("CD99", "CD8")
  altExp(proteins, "ADT") <- adt
  combined <- combineCols(proteins, es)
  expect_equal(subsetRownames(combined, "adt"), c("CD3", "CD8"))
  combinedAdt <- assay(altExp(combined, "ADT"), "counts")
  expect_equal(assay(combined, "adt"),
               combinedAdt[c("CD3", "CD8"), paste0("cell", 2:5)])
  # by position: the proteins keep their positions
  renamed <- makeAdtEs(cleanClr = FALSE)
  colnames(renamed) <- paste0("other", 1:20)
  renamed <- ExperimentSubset(as(renamed, "SingleCellExperiment"))
  adt <- altExp(renamed, "ADT")
  rownames(adt) <- paste0("P", 1:4)
  altExp(renamed, "ADT") <- adt
  # combineCols() warns that the proteins' names differ
  expect_warning(byPosition <- combineCols(renamed, es, use.names = FALSE),
                 "'rowRanges' are not identical", fixed = TRUE)
  expect_equal(unname(assay(byPosition, "adt")),
               unname(assay(altExp(byPosition, "ADT"), "counts")[c(1, 3),
                                                                 22:25]))
  # combineRows() keeps no altExps
  expect_warning(byRows <- combineRows(es, genes),
                 paste0("Removed subset 'adt': the altExp 'ADT' it was made ",
                        "from was removed."), fixed = TRUE)
  expect_equal(subsetNames(byRows), "clean")
})

# A SpatialExperiment and a TreeSummarizedExperiment, each with 6 spots or
# columns and an ADT altExp of 3 proteins
makeAdtSpatial <- function(adt = c("sce", "spe")) {
  adt <- match.arg(adt)
  spe <- makeImageSpe()
  adtCounts <- matrix(as.numeric(1:18), nrow = 3,
                      dimnames = list(c("CD3", "CD4", "CD8"),
                                      colnames(spe)))
  if (adt == "sce") {
    altExp(spe, "ADT") <- SingleCellExperiment(list(counts = adtCounts))
  } else {
    altExp(spe, "ADT") <- SpatialExperiment(list(counts = adtCounts))
  }
  ExperimentSubset(spe)
}
makeAdtTree <- function() {
  tse <- makeTreeTse()
  adtCounts <- matrix(as.numeric(1:18), nrow = 3,
                      dimnames = list(c("CD3", "CD4", "CD8"),
                                      colnames(tse)))
  altExp(tse, "ADT") <- SingleCellExperiment(list(counts = adtCounts))
  ExperimentSubset(tse)
}

test_that("altExp subsets read spatial data at their cells (#92)", {
  es <- makeAdtSpatial()
  es <- createSubset(es, "adt", rows = 1:2, cols = 2:5, altExp = "ADT")
  expect_equal(subsetSpatialCoords(es, "adt"),
               spatialCoords(es)[2:5, , drop = FALSE])
  expect_equal(spatialCoords(es, subsetName = "adt"),
               subsetSpatialCoords(es, "adt"))
  expect_equal(subsetImgData(es, "adt"), imgData(es))
  expect_error(subsetSpatialCoords(es, "adt") <- matrix(1, 4, 2),
               paste0("Subset 'adt' is a SingleCellExperiment, which can't ",
                      "store spatialCoords."), fixed = TRUE)
  # coordinates stored on the subset it was made from
  es <- createSubset(es, "spots", cols = 3:6)
  subsetSpatialCoords(es, "spots") <- spatialCoords(es)[3:6, ] * 2
  es <- createSubset(es, "spotsAdt", rows = 1:3, cols = 1:2,
                     parentAssay = "spots", altExp = "ADT")
  expect_equal(unname(subsetSpatialCoords(es, "spotsAdt")),
               unname(spatialCoords(es)[3:4, ] * 2))
  # an ADT that is a SpatialExperiment can store its own
  speAdt <- makeAdtSpatial(adt = "spe")
  speAdt <- createSubset(speAdt, "adt", rows = 1:2, cols = 2:5,
                         altExp = "ADT")
  own <- matrix(as.numeric(1:8), nrow = 4)
  subsetSpatialCoords(speAdt, "adt") <- own
  expect_equal(unname(subsetSpatialCoords(speAdt, "adt")), own)
})

test_that("altExp subsets read column trees but not row trees (#92)", {
  es <- makeAdtTree()
  es <- createSubset(es, "adt", rows = 1:2, cols = 2:5, altExp = "ADT")
  rowTreeError <- paste0("Subset 'adt' is made from altExp 'ADT'; its rows ",
                         "aren't the main object's, so the row tree doesn't ",
                         "apply.")
  expect_error(subsetRowTree(es, "adt"), rowTreeError, fixed = TRUE)
  expect_error(subsetRowLinks(es, "adt"), rowTreeError, fixed = TRUE)
  expect_error(subsetRowTree(es, "adt") <- rowTree(es), rowTreeError,
               fixed = TRUE)
  expect_equal(subsetColTree(es, "adt"), colTree(es))
  links <- subsetColLinks(es, "adt")
  expect_equal(links$nodeLab, colLinks(es)$nodeLab[2:5])
  expect_equal(rownames(links), colnames(es)[2:5])
  expect_error(subsetColTree(es, "adt") <- colTree(es),
               paste0("Subset 'adt' is a SingleCellExperiment, which can't ",
                      "store a colTree."), fixed = TRUE)
})

test_that("Objects saved before the altExpName slot still work (#92)", {
  old <- readRDS(test_path("fixtures", "es-1.23.54.rds"))
  subsets <- ExperimentSubset:::.subsets(old)
  expect_false(methods::.hasSlot(subsets[["first"]], "altExpName"))
  expected <- assay(old, "first/plusOne")[2:3, 3:6]
  expect_equal(assay(old, "second"), expected)
  expect_equal(subsetParent(old, "second"),
               list("first/plusOne", "first", "counts"))
  old <- createSubset(old, "third", rows = 1, parentAssay = "second")
  expect_equal(assay(old, "third"), expected[1, , drop = FALSE])
  updated <- updateObject(readRDS(test_path("fixtures", "es-1.23.54.rds")))
  for (subset in as.list(ExperimentSubset:::.subsets(updated))) {
    expect_true(methods::.hasSlot(subset, "altExpName"))
    expect_true(validObject(subset))
  }
  expect_equal(assay(updated, "second"), expected)
})

test_that("More checks and carry-along cases of altExp subsets (#92)", {
  # an altExp whose first assay has no name, as saved before #124
  es <- makeAdtEs(cleanClr = FALSE)
  withHto <- setSavedAltExp(es, "HTO", SummarizedExperiment(
    list(assay(altExp(es, "ADT")))
  ))
  expect_error(createSubset(withHto, "a", altExp = "HTO"),
               paste0("'parentAssay' is needed: altExp 'HTO' has no named ",
                      "first assay to make the subset from."), fixed = TRUE)
  # a linked assay of the main altExp
  es <- createSubset(es, "adt", rows = 1:2, altExp = "ADT")
  expect_error(setSubsetAssay(es, "adt", assay(es, "adt") + 1, "counts"),
               paste0("'counts' in subset 'adt' is linked to the main altExp ",
                      "'ADT'."), fixed = TRUE)
  # rows that lose their names can't be matched
  adt <- altExp(es, "ADT")
  rownames(adt) <- NULL
  expect_error(altExp(es, "ADT") <- adt,
               "Subset 'adt' can't follow the new rows of altExp 'ADT'",
               fixed = TRUE)
  # an altExp stored only in a subset can't be a root
  own <- SummarizedExperiment(list(counts = matrix(1, 2, 12)))
  colnames(own) <- subsetColnames(es, "clean")
  altExp(es, "own", subsetName = "clean") <- own
  expect_error(createSubset(es, "a", parentAssay = "clean", altExp = "own"),
               paste0("'own' is stored only in subsets; a subset can be made ",
                      "only from an altExp of the main object."), fixed = TRUE)
  # a rename of the main altExp carries along to a subset made from
  # clean's own whole ADT, which follows it
  es <- createSubset(es, "clean.antibodies", rows = 1:2,
                     parentAssay = "clean", altExp = "ADT")
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[1:3, ]
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  altExpNames(es) <- "protein"
  expect_equal(subsetParent(es, "clean.antibodies"),
               list("clean/protein/counts", "clean", "counts"))
  expect_equal(subsetParent(es, "adt"), list("protein/counts"))
  expect_equal(assay(es, "clean.antibodies"), assay(cleanAdt, "counts")[1:2, ])
  # an altExp that is a TreeSummarizedExperiment keeps its class
  treeAdt <- makeAdtEs(cleanClr = FALSE)
  altExp(treeAdt, "ADT") <- TreeSummarizedExperiment(
    assays = list(counts = assay(altExp(treeAdt, "ADT")))
  )
  treeAdt <- createSubset(treeAdt, "adt", rows = 1:2, altExp = "ADT")
  expect_s4_class(getSubsetExperiment(treeAdt, "adt"),
                  "TreeSummarizedExperiment")
  # updateObject() says what it updates
  old <- readRDS(test_path("fixtures", "es-1.23.54.rds"))
  said <- capture_messages(updateObject(old, verbose = TRUE))
  expect_true(any(grepl("updateObject(object = \"AssaySubset\")", said,
                        fixed = TRUE)))
})

test_that("An altExp subset whose parent assay goes is kept or protected", {
  # as for a main assay (#122): a change to the main ADT that drops what
  # clean stored in it, the subset's parent assay, stops
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = c("CD3", "CD4", "CD8"),
                     parentAssay = "clean/clr", altExp = "ADT")
  parentError <- paste0("Assay 'ADT/clr' of subset 'clean' is the parent ",
                        "assay of subset 'clean.antibodies'.",
                        dependentsHint(1))
  noIsotype <- es
  newAdt <- altExp(es, "ADT")[c("CD3", "CD4"), ]
  # without the warning about what clean stored, since nothing changes
  expect_length(capture_warnings(
    expect_error(altExp(noIsotype, "ADT") <- newAdt, parentError,
                 fixed = TRUE)
  ), 0)
  expect_identical(noIsotype, es)
  # keep: the subset keeps clr, for the features that remain
  expect_warning(
    expect_message(
      altExp(noIsotype, "ADT", dependents = "keep") <- newAdt,
      "Subset 'clean.antibodies' now stores its own assay 'clr'.",
      fixed = TRUE
    ),
    "Dropped what subset 'clean' stored in altExp 'ADT'", fixed = TRUE
  )
  expect_equal(subsetRownames(noIsotype, "clean.antibodies"), c("CD3", "CD4"))
  expect_equal(assay(noIsotype, "clean.antibodies"),
               assay(es, "clean.antibodies")[c("CD3", "CD4"), ])
  # remove
  removed <- es
  # in order: what clean stored is dropped first
  expect_equal(
    capture_warnings(altExp(removed, "ADT", dependents = "remove") <- newAdt),
    c(paste0("Dropped what subset 'clean' stored in altExp 'ADT': the ",
             "altExp it added to was removed, or now has other rows or ",
             "another class."),
      paste0("Removed subset 'clean.antibodies': the assay 'ADT/clr' of ",
             "subset 'clean' it was made from was removed."))
  )
  expect_equal(subsetNames(removed), "clean")

  # as for a subset's own assay: storing clean's ADT without clr stops
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")
  assay(cleanAdt, "clr") <- NULL
  expect_error(altExp(es, "ADT", subsetName = "clean") <- cleanAdt,
               parentError, fixed = TRUE)
  expect_error(altExp(es, "ADT", subsetName = "clean") <- NULL,
               parentError, fixed = TRUE)
  expect_error(altExps(es, subsetName = "clean") <- list(ADT = cleanAdt),
               parentError, fixed = TRUE)
  out <- getSubsetExperiment(es, "clean")
  altExp(out, "ADT") <- cleanAdt
  expect_error(setSubsetExperiment(es, "clean", out), parentError,
               fixed = TRUE)
  expect_equal(assayNames(altExp(es, "ADT", subsetName = "clean")),
               c("counts", "clr"))
  before <- assay(es, "clean.antibodies")
  kept <- es
  expect_message(
    altExp(kept, "ADT", subsetName = "clean", dependents = "keep") <- NULL,
    "Subset 'clean.antibodies' now stores its own assay 'clr'.", fixed = TRUE
  )
  expect_equal(assay(kept, "clean.antibodies"), before)
  expect_message(
    kept <- setSubsetExperiment(es, "clean", out, dependents = "keep"),
    "Subset 'clean.antibodies' now stores its own assay 'clr'.", fixed = TRUE
  )
  expect_equal(assay(kept, "clean.antibodies"), before)
  expect_warning(
    removed <- setSubsetExperiment(es, "clean", out, dependents = "remove"),
    "Removed subset 'clean.antibodies'", fixed = TRUE
  )
  expect_equal(subsetNames(removed), "clean")
})

test_that("Spec review fixes for altExp subsets (#92)", {
  # a SpatialExperiment ADT: getSubsetExperiment() has the main object's
  # coordinates, and stores back unchanged
  speAdt <- makeAdtSpatial(adt = "spe")
  speAdt <- createSubset(speAdt, "adt", rows = 1:2, cols = 2:5,
                         altExp = "ADT")
  out <- getSubsetExperiment(speAdt, "adt")
  expect_s4_class(out, "SpatialExperiment")
  expect_equal(unname(spatialCoords(out)),
               unname(spatialCoords(speAdt)[2:5, , drop = FALSE]))
  expect_equal(colnames(subsetSpatialCoords(
    setSubsetExperiment(speAdt, "adt", out), "adt"
  )), colnames(spatialCoords(speAdt)))

  # a column tree stored on the subset it was made from
  tse <- makeAdtTree()
  tse <- createSubset(tse, "cols", cols = 1:5)
  ownTree <- makeOwnTree(tse)
  subsetColTree(tse, "cols") <- ownTree
  tse <- createSubset(tse, "colsAdt", rows = 1:2, cols = 2:4,
                      parentAssay = "cols", altExp = "ADT")
  expect_equal(subsetColTree(tse, "colsAdt"), ownTree)

  # clean's own whole ADT, once the main one is gone, renamed: the subsets
  # made from it follow, the one below too
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "clean.antibodies", rows = 1:3,
                     parentAssay = "clean", altExp = "ADT")
  es <- createSubset(es, "below", rows = 1:2,
                     parentAssay = "clean.antibodies")
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[c(1, 3, 2), ]
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  expect_equal(subsetRownames(es, "below"), c("CD3", "CD4"))
  expect_equal(assay(es, "below"),
               assay(cleanAdt, "counts")[c("CD3", "CD4"), ])
  altExp(es, "ADT") <- NULL
  altExpNames(es, subsetName = "clean") <- "protein"
  expect_equal(subsetNames(es), c("clean", "clean.antibodies", "below"))
  expect_equal(subsetParent(es, "clean.antibodies"),
               list("clean/protein/counts", "clean", "counts"))

  # a main altExp rename doesn't reach an altExp subset's own altExps
  es <- makeAdtEs(cleanClr = FALSE)
  hto <- SummarizedExperiment(list(counts = matrix(1, 2, 20)))
  colnames(hto) <- colnames(es)
  altExp(es, "HTO") <- hto
  es <- createSubset(es, "adt", rows = 1:2, altExp = "ADT")
  ownHto <- SummarizedExperiment(list(counts = matrix(2, 3, 20)))
  colnames(ownHto) <- colnames(es)
  altExp(es, "HTO", subsetName = "adt") <- ownHto
  altExpNames(es) <- c("ADT", "hashtags")
  expect_equal(altExpNames(es, subsetName = "adt"), "HTO")

  # combining by position: the stored row names follow the altExp's
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "adt", rows = c(1, 3), altExp = "ADT")
  renamed <- makeAdtEs(cleanClr = FALSE)
  colnames(renamed) <- paste0("other", 1:20)
  renamed <- ExperimentSubset(as(renamed, "SingleCellExperiment"))
  adt <- altExp(renamed, "ADT")
  rownames(adt) <- paste0("P", 1:4)
  altExp(renamed, "ADT") <- adt
  expect_warning(combined <- combineCols(renamed, es, use.names = FALSE),
                 "'rowRanges' are not identical", fixed = TRUE)
  expect_equal(subsetRownames(combined, "adt"), c("P1", "P3"))
})

test_that("Code review fixes for altExp subsets (#92)", {
  # a SummarizedExperiment ADT: reads give nothing, writes say why
  seEs <- makeAdtEs(cleanClr = FALSE, adt = "se")
  seEs <- createSubset(seEs, "adt", rows = 1:2, altExp = "ADT")
  expect_equal(reducedDimNames(seEs, subsetName = "adt"), character(0))
  expect_length(reducedDims(seEs, subsetName = "adt"), 0)
  expect_equal(altExpNames(seEs, subsetName = "adt"), character(0))
  expect_length(altExps(seEs, subsetName = "adt"), 0)
  expect_output(subsetSummary(seEs), "adt")
  cantStore <- "Subset 'adt' is a SummarizedExperiment, which can't store"
  expect_error(reducedDim(seEs, "PCA", subsetName = "adt"),
               paste(cantStore, "reducedDims."), fixed = TRUE)
  expect_error(altExp(seEs, "x", subsetName = "adt") <-
                 SummarizedExperiment(list(counts = matrix(1, 1, 20))),
               paste(cantStore, "altExps."), fixed = TRUE)
  expect_error(altExpNames(seEs, subsetName = "adt") <- character(0),
               paste(cantStore, "altExps."), fixed = TRUE)

  # a subset made from an altExp subset is protected too
  es <- makeAdtEs()
  es <- createSubset(es, "S", rows = 1:3, parentAssay = "clean/counts",
                     altExp = "ADT")
  es <- createSubset(es, "C", rows = 1:2, parentAssay = "S/clr")
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")
  assay(cleanAdt, "clr") <- NULL
  expect_error(altExp(es, "ADT", subsetName = "clean") <- cleanAdt,
               paste0("Assay 'ADT/clr' of subset 'clean' is the parent ",
                      "assay of subset 'C'."), fixed = TRUE)

  # a changed class says what the subsets lose
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "adt", rows = 1:2, altExp = "ADT")
  reducedDim(es, "PCA", subsetName = "adt") <- matrix(1, 20, 2)
  adt <- as(altExp(es, "ADT"), "SummarizedExperiment")
  rownames(adt) <- rownames(altExp(es, "ADT"))
  expect_warning(altExp(es, "ADT") <- adt,
                 paste0("Dropped the reducedDims and altExps of subset ",
                        "'adt': altExp 'ADT' is now a SummarizedExperiment"),
                 fixed = TRUE)

  # a TreeSummarizedExperiment ADT keeps the main object's column tree
  tse <- makeTreeTse()
  adtCounts <- matrix(as.numeric(1:18), nrow = 3,
                      dimnames = list(c("CD3", "CD4", "CD8"), colnames(tse)))
  altExp(tse, "ADT") <- TreeSummarizedExperiment(list(counts = adtCounts))
  tse <- ExperimentSubset(tse)
  tse <- createSubset(tse, "adt", rows = 1:2, cols = 2:5, altExp = "ADT")
  out <- getSubsetExperiment(tse, "adt")
  expect_equal(colLinks(out)$nodeLab, colLinks(tse)$nodeLab[2:5])
  expect_silent(setSubsetExperiment(tse, "adt", out))
  # and in a main object without trees, it stores back unchanged
  sce <- makeAdtEs(cleanClr = FALSE)
  altExp(sce, "ADT") <- TreeSummarizedExperiment(
    list(counts = assay(altExp(sce, "ADT")))
  )
  sce <- createSubset(sce, "adt", rows = 1:2, altExp = "ADT")
  out <- getSubsetExperiment(sce, "adt")
  expect_s4_class(out, "TreeSummarizedExperiment")
  expect_silent(setSubsetExperiment(sce, "adt", out))

  # the stored object of a SpatialExperiment ADT keeps no images
  spe <- makeImageSpe()
  speAdt <- SpatialExperiment(
    assays = list(counts = matrix(as.numeric(1:18), nrow = 3,
                                  dimnames = list(NULL, colnames(spe)))),
    sample_id = spe$sample_id, imgData = imgData(spe)
  )
  altExp(spe, "ADT") <- speAdt
  spe <- ExperimentSubset(spe)
  spe <- createSubset(spe, "adt", rows = 1:2, altExp = "ADT")
  stored <- ExperimentSubset:::.internalAssay(
    ExperimentSubset:::.subsets(spe)[["adt"]]
  )
  expect_equal(nrow(imgData(stored)), 0)
})

test_that("A subset stores an altExp next to an unnamed assay (#121)", {
  m <- matrix(as.numeric(1:40), 4, 10,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  adt <- SingleCellExperiment(list(counts = m[1:3, ]))
  hto <- SingleCellExperiment(list(m[1:2, ]))
  sce <- SingleCellExperiment(list(counts = m),
                              altExps = list(ADT = adt, HTO = hto))
  # unnamed altExp assays only in an object saved before #124
  es <- savedEs(sce)
  es <- createSubset(es, "clean", cols = 1:5, parentAssay = "counts")

  # storing ADT, which HTO's unnamed assay used to break
  newAdt <- altExp(es, "ADT", subsetName = "clean")
  assay(newAdt, "clr", withDimnames = FALSE) <-
    log1p(assay(newAdt, "counts"))
  expect_no_error(altExp(es, "ADT", subsetName = "clean") <- newAdt)
  stored <- altExp(es, "ADT", subsetName = "clean")
  expect_equal(assayNames(stored), c("counts", "clr"))
  expect_equal(assay(stored, "clr"), log1p(m[1:3, 1:5]))
  expect_equal(assay(altExp(es, "HTO", subsetName = "clean")), m[1:2, 1:5])

  # storing HTO itself, with new colData and its assay unchanged
  newHto <- altExp(es, "HTO", subsetName = "clean")
  newHto$tag <- letters[1:5]
  expect_no_error(altExp(es, "HTO", subsetName = "clean") <- newHto)
  storedHto <- altExp(es, "HTO", subsetName = "clean")
  expect_equal(storedHto$tag, letters[1:5])
  expect_equal(assay(storedHto), m[1:2, 1:5])
})

test_that("A subset can't change unnamed assays of an altExp (#121)", {
  m <- matrix(as.numeric(1:40), 4, 10,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  hto <- SingleCellExperiment(list(m[1:2, ]))
  sce <- SingleCellExperiment(list(counts = m), altExps = list(HTO = hto))
  # unnamed altExp assays only in an object saved before #124
  es <- savedEs(sce)
  es <- createSubset(es, "clean", cols = 1:5, parentAssay = "counts")
  msg <- paste0("altExp 'HTO' has assays without names, so changes to its ",
                "assays can't be stored. Name them with assayNames<- first.")

  # adding a named assay next to the unnamed one
  added <- altExp(es, "HTO", subsetName = "clean")
  assay(added, "clr", withDimnames = FALSE) <- log1p(assay(added))
  expect_error(altExp(es, "HTO", subsetName = "clean") <- added, msg,
               fixed = TRUE)
  # changing the unnamed assay, even with unlink
  changed <- altExp(es, "HTO", subsetName = "clean")
  assay(changed, withDimnames = FALSE) <- assay(changed) * 100
  expect_error(
    altExp(es, "HTO", subsetName = "clean", unlink = TRUE) <- changed,
    msg, fixed = TRUE
  )
  expect_error(
    altExps(es, subsetName = "clean", unlink = TRUE) <- list(HTO = changed),
    msg, fixed = TRUE
  )
  out <- getSubsetExperiment(es, "clean")
  altExp(out, "HTO") <- changed
  expect_error(setSubsetExperiment(es, "clean", out, unlink = TRUE), msg,
               fixed = TRUE)
  # removing it
  removed <- altExp(es, "HTO", subsetName = "clean")
  assays(removed) <- list()
  expect_error(altExp(es, "HTO", subsetName = "clean") <- removed, msg,
               fixed = TRUE)
  # nothing was stored, and the subset still reads HTO
  expect_equal(assay(altExp(es, "HTO", subsetName = "clean")), m[1:2, 1:5])

  # partly named assays: a change to the named one stops too, and storing
  # them unchanged, with new colData, works
  hto <- SingleCellExperiment(list(counts = m[1:2, ], m[1:2, ] + 1))
  sce <- SingleCellExperiment(list(counts = m), altExps = list(HTO = hto))
  # unnamed altExp assays only in an object saved before #124
  es <- savedEs(sce)
  es <- createSubset(es, "clean", cols = 1:5, parentAssay = "counts")
  changed <- altExp(es, "HTO", subsetName = "clean")
  assay(changed, "counts", withDimnames = FALSE) <- assay(changed, 1) * 2
  expect_error(
    altExp(es, "HTO", subsetName = "clean", unlink = TRUE) <- changed,
    msg, fixed = TRUE
  )
  tagged <- altExp(es, "HTO", subsetName = "clean")
  tagged$tag <- letters[1:5]
  expect_no_error(altExp(es, "HTO", subsetName = "clean") <- tagged)
  stored <- altExp(es, "HTO", subsetName = "clean")
  expect_equal(stored$tag, letters[1:5])
  expect_equal(assayNames(stored), c("counts", ""))
  expect_equal(assay(stored, 2), m[1:2, 1:5] + 1)
})

test_that("Removing a main assay that subsets were made from stops (#122)", {
  es <- makeParentEs()
  msg <- paste0("Assay 'counts' is the parent assay of subset 's'.",
                dependentsHint(1))
  removed <- es
  expect_error(assay(removed, "counts") <- NULL, msg, fixed = TRUE)
  expect_error(counts(removed) <- NULL, msg, fixed = TRUE)
  expect_error(assays(removed) <- assays(removed)["logcounts"], msg,
               fixed = TRUE)
  expect_error(assay(removed, "counts", dependents = "error") <- NULL, msg,
               fixed = TRUE)
  # nothing changed
  expect_identical(removed, es)
  # two assays at once
  expect_error(
    assays(removed) <- S4Vectors::SimpleList(),
    paste0("Assay 'counts' is the parent assay of subset 's'. Assay ",
           "'logcounts' is the parent assay of subset 'w'.",
           dependentsHint(2)),
    fixed = TRUE
  )
  # dependents is checked, even when no subset is affected
  bad <- "'dependents' must be \"error\", \"keep\" or \"remove\"."
  expect_error(assay(removed, "counts", dependents = "maybe") <- NULL, bad,
               fixed = TRUE)
  expect_error(assay(removed, "extra", dependents = NA) <- assay(es),
               bad, fixed = TRUE)
  # adding and replacing assays are unchanged
  assay(removed, "extra") <- assay(es, "counts") + 1
  assay(removed, "counts") <- assay(es, "counts") + 1
  expect_equal(assay(removed, "s"), assay(removed, "counts")[1:3, 2:7])
  # an assay no subset was made from is removed as before
  assay(removed, "extra") <- NULL
  expect_equal(assayNames(removed), c("counts", "logcounts"))

  # a subset that stores its own counts, with unlink, doesn't hide that
  # another one made from counts loses it
  es <- createSubset(es, "s2", rows = 1:2, cols = 1:4, parentAssay = "counts")
  suppressMessages(
    es <- setSubsetAssay(es, "s", assay(es, "s") + 100, "counts",
                         unlink = TRUE)
  )
  removed <- es
  expect_error(assay(removed, "counts") <- NULL,
               paste0("Assay 'counts' is the parent assay of subset 's2'.",
                      dependentsHint(1)), fixed = TRUE)
  expect_identical(removed, es)
})

test_that("dependents = \"keep\" keeps subsets of a removed assay (#122)", {
  es <- makeParentEs()
  before <- subsetViews(es)
  kept <- es
  expect_equal(
    capture_messages(assay(kept, "counts", dependents = "keep") <- NULL),
    "Subset 's' now stores its own assay 'counts'.\n"
  )
  expect_equal(assayNames(kept), "logcounts")
  expect_equal(subsetNames(kept), subsetNames(es))
  # every subset sees what it saw, except w, which only saw counts linked
  expect_equal(subsetViews(kept, c("s", "t", "u")), before[c("s", "t", "u")])
  expect_equal(subsetAssayNames(kept, "w"), "logcounts")
  expect_equal(assay(kept, "w"), before$w$logcounts)
  for (name in c("s", "t", "u")) {
    expect_equal(assay(kept, name), assay(es, name))
    expect_equal(subsetParent(kept, name), subsetParent(es, name))
  }
  expect_true("s/counts" %in% subsetAssayNames(kept))
  # the kept copy isn't linked to a new main assay of that name
  assay(kept, "counts") <- assay(es, "counts") * 0
  expect_equal(assay(kept, "s"), assay(es, "s"))
  expect_equal(assay(kept, "u"), assay(es, "u"))
  # new subsets can be made from the kept subset
  kept <- createSubset(kept, "k", rows = 1, cols = 1:2, parentAssay = "s")
  expect_equal(assay(kept, "k"), assay(es, "s")[1, 1:2, drop = FALSE])

  # two subsets made from counts each keep their own copy
  es2 <- createSubset(es, "s2", rows = 1:2, cols = 1:4,
                      parentAssay = "counts")
  kept <- es2
  expect_equal(
    capture_messages(assay(kept, "counts", dependents = "keep") <- NULL),
    c("Subset 's' now stores its own assay 'counts'.\n",
      "Subset 's2' now stores its own assay 'counts'.\n")
  )
  for (name in subsetNames(es2)) {
    expect_equal(assay(kept, name), assay(es2, name))
    expect_equal(subsetParent(kept, name), subsetParent(es2, name))
  }
  assay(kept, "counts") <- assay(es, "counts") * 0
  expect_equal(assay(kept, "s2"), assay(es2, "s2"))

  # through assays<-, with logcounts removed too: w keeps its own copy
  kept <- es
  expect_equal(
    capture_messages(
      assays(kept, dependents = "keep") <- S4Vectors::SimpleList()
    ),
    c("Subset 's' now stores its own assay 'counts'.\n",
      "Subset 'w' now stores its own assay 'logcounts'.\n")
  )
  for (name in subsetNames(es))
    expect_equal(assay(kept, name), assay(es, name))
})

test_that("dependents = \"remove\" removes subsets of a removed assay (#122)", {
  es <- makeParentEs()
  removed <- es
  expect_warning(
    assay(removed, "counts", dependents = "remove") <- NULL,
    paste0("Removed subsets 's', 't' and 'u': the assay 'counts' they were ",
           "made from was removed."),
    fixed = TRUE
  )
  expect_equal(subsetNames(removed), "w")
  expect_equal(assay(removed, "w"), assay(es, "w"))
  removed <- es
  expect_equal(
    capture_warnings(
      assays(removed, dependents = "remove") <- S4Vectors::SimpleList()
    ),
    c(paste0("Removed subsets 's', 't' and 'u': the assay 'counts' they ",
             "were made from was removed."),
      paste0("Removed subset 'w': the assay 'logcounts' it was made from ",
             "was removed."))
  )
  expect_equal(subsetCount(removed), 0L)
})

test_that("dependents applies to a SummarizedExperiment's assays (#122)", {
  m <- matrix(as.numeric(1:40), nrow = 4,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  es <- ExperimentSubset(SummarizedExperiment(list(counts = m, other = m)))
  es <- createSubset(es, "s", rows = 1:2, cols = 1:5, parentAssay = "counts")
  removed <- es
  expect_error(assay(removed, "counts") <- NULL,
               "Assay 'counts' is the parent assay of subset 's'.",
               fixed = TRUE)
  expect_message(assay(removed, "counts", dependents = "keep") <- NULL,
                 "Subset 's' now stores its own assay 'counts'.",
                 fixed = TRUE)
  expect_equal(assay(removed, "s"), m[1:2, 1:5])
  expect_s4_class(removed, "SubsetSummarizedExperiment")
})

test_that("setSubsetExperiment takes dependents (#122)", {
  es <- makeParentEs()
  value <- getSubsetExperiment(es, "s")
  assay(value, "scaled") <- NULL
  msg <- paste0("Assay 'scaled' of subset 's' is the parent assay of ",
                "subset 't'.", dependentsHint(1))
  expect_error(setSubsetExperiment(es, "s", value), msg, fixed = TRUE)
  expect_message(
    kept <- setSubsetExperiment(es, "s", value, dependents = "keep"),
    "Subset 't' now stores its own assay 'scaled'.", fixed = TRUE
  )
  expect_false("scaled" %in% subsetAssayNames(kept, "s"))
  expect_equal(assay(kept, "t"), assay(es, "t"))
  # u saw s's scaled only as a linked assay
  expect_equal(assay(kept, "u"), assay(es, "u"))
  expect_false("scaled" %in% subsetAssayNames(kept, "u"))
  expect_warning(
    removed <- setSubsetExperiment(es, "s", value, dependents = "remove"),
    paste0("Removed subset 't': the assay 'scaled' of subset 's' it was ",
           "made from was removed."),
    fixed = TRUE
  )
  expect_equal(subsetNames(removed), c("s", "u", "w"))
  expect_error(setSubsetExperiment(es, "s", value, dependents = "no"),
               "'dependents' must be", fixed = TRUE)
})

test_that("removeSubset() removes subsets (#122)", {
  es <- makeParentEs()
  expect_equal(subsetNames(removeSubset(es, "t")), c("s", "u", "w"))
  expect_equal(subsetNames(removeSubset(es, c("w", "t"))), c("s", "u"))
  # with every subset made from it
  expect_equal(subsetNames(removeSubset(es, c("s", "t", "u"))), "w")
  expect_error(removeSubset(es, "nope"),
               "nope subset does not exist. 'subsetName' must be the name of ",
               fixed = TRUE)
  expect_error(removeSubset(es, character(0)),
               "'subsetName' must be one or more subset names.", fixed = TRUE)
  expect_error(
    removeSubset(es, "s"),
    paste0("Subset 's' is the parent of subsets 't' and 'u'.",
           dependentsHint(2)),
    fixed = TRUE
  )
  expect_warning(
    removed <- removeSubset(es, "s", dependents = "remove"),
    paste0("Removed subsets 't' and 'u': the subset 's' they were made from ",
           "was removed."),
    fixed = TRUE
  )
  expect_equal(subsetNames(removed), "w")
  expect_s4_class(removed, "SubsetSingleCellExperiment")
  # named subsets below another named one aren't reported
  chain <- createSubset(es, "a", rows = 1:3, cols = 1:8)
  chain <- createSubset(chain, "b", rows = 1:3, cols = 1:6, parentAssay = "a")
  chain <- createSubset(chain, "c", rows = 1:2, cols = 1:4, parentAssay = "b")
  chain <- createSubset(chain, "d", rows = 1, cols = 1:2, parentAssay = "c")
  expect_equal(
    capture_warnings(
      removed <- removeSubset(chain, c("a", "c"), dependents = "remove")
    ),
    paste0("Removed subsets 'b' and 'd': the subset 'a' they were made from ",
           "was removed.")
  )
  expect_equal(subsetNames(removed), subsetNames(es))
  expect_error(removeSubset(es, "t", dependents = "all"),
               "'dependents' must be", fixed = TRUE)
})

test_that("removeSubset(dependents = \"keep\") re-roots children (#122)", {
  es <- makeParentEs()
  before <- subsetViews(es)
  expect_equal(
    capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
    c("Subset 't' now stores its own assay 'scaled'.\n",
      "Subset 'u' now stores its own assay 'scaled'.\n")
  )
  expect_equal(subsetNames(kept), c("t", "u", "w"))
  expect_equal(subsetViews(kept), before[c("t", "u", "w")])
  for (name in c("t", "u")) {
    expect_equal(assay(kept, name), assay(es, name))
    expect_equal(subsetRownames(kept, name), subsetRownames(es, name))
    expect_equal(subsetColnames(kept, name), subsetColnames(es, name))
  }
  expect_equal(subsetParent(kept, "t"), list("scaled"))
  expect_equal(subsetParent(kept, "u"), list("counts"))
  # a child made from u, which was made from s: made from s itself now
  below <- createSubset(es, "c", rows = 1, cols = 1:2, parentAssay = "u")
  keptC <- removeSubset(below, "u", dependents = "keep")
  expect_equal(subsetParent(keptC, "c"), list("s", "counts"))
  expect_equal(assay(keptC, "c"), assay(below, "c"))
  # u's counts stay linked to the main object's
  assay(kept, "counts") <- assay(es, "counts") + 1
  expect_equal(assay(kept, "u"), assay(kept, "counts")[2:3, 3:5])
  expect_equal(assay(kept, "t"), assay(es, "t"))

  # below a subset p: the parent names p
  es <- makeParentEs()
  es <- createSubset(es, "p", rows = 1:3, cols = 1:8, parentAssay = "counts")
  es <- createSubset(es, "q", rows = 1:2, cols = 2:6, parentAssay = "p")
  es <- setSubsetAssay(es, "q", assay(es, "q") + 1, "plus")
  es <- createSubset(es, "r", rows = 2, cols = 1:3, parentAssay = "q/plus")
  expect_message(kept <- removeSubset(es, "q", dependents = "keep"),
                 "Subset 'r' now stores its own assay 'plus'.", fixed = TRUE)
  expect_equal(assay(kept, "r"), assay(es, "r"))
  expect_equal(subsetParent(kept, "r"), list("p/plus", "p", "counts"))
  expect_equal(subsetColnames(kept, "r"), subsetColnames(es, "r"))
  # two subsets of one chain
  expect_message(kept <- removeSubset(es, c("p", "q"), dependents = "keep"),
                 "Subset 'r' now stores its own assay 'plus'.", fixed = TRUE)
  expect_equal(assay(kept, "r"), assay(es, "r"))
  expect_equal(subsetParent(kept, "r"), list("plus"))
  expect_equal(subsetRownames(kept, "r"), subsetRownames(es, "r"))
})

test_that("removeSubset(dependents = \"keep\") skips unnamed assays (#134)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  # a named second assay, then unnamed ones as in an object saved before
  # they were refused (#124): all give the same result
  for (secondName in list("plus", "", NA_character_)) {
    sce <- SingleCellExperiment(list(counts = counts, plus = counts + 1))
    assayNames(sce)[2] <- secondName
    es <- savedEs(sce)
    es <- createSubset(es, "s", rows = 1:6)
    es <- setSubsetAssay(es, "s", assay(es, "s") * 2, "scaled")
    es <- createSubset(es, "t", rows = 1:3, parentAssay = "s")
    # t stores the assay s stored, and still sees counts linked
    expect_equal(
      capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
      "Subset 't' now stores its own assay 'scaled'.\n",
      info = secondName
    )
    expect_equal(subsetNames(kept), "t", info = secondName)
    expect_equal(subsetAssayNames(kept), c("t", "t/scaled"),
                 info = secondName)
    expect_equal(subsetParent(kept, "t"), list("counts"), info = secondName)
    expect_equal(assay(kept, "t"), counts[1:3, ], info = secondName)
    expect_equal(assay(kept, "t", subsetAssayName = "scaled"),
                 counts[1:3, ] * 2, info = secondName)
    # the second assay stays in the main object, unchanged
    expect_identical(assayNames(kept), assayNames(es), info = secondName)
    expect_equal(assays(kept)[[2]], counts + 1, info = secondName)

    # the same with rows from an altExp whose second assay is so named
    adt <- SingleCellExperiment(list(counts = counts[1:4, ],
                                     plus = counts[1:4, ] + 1))
    assayNames(adt)[2] <- secondName
    es <- savedEs(SingleCellExperiment(list(counts = counts)))
    es <- setSavedAltExp(es, "ADT", adt)
    es <- createSubset(es, "s", rows = 1:3, altExp = "ADT")
    es <- setSubsetAssay(es, "s", assay(es, "s") * 2, "scaled")
    es <- createSubset(es, "t", rows = 1:2, parentAssay = "s")
    expect_equal(
      capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
      "Subset 't' now stores its own assay 'scaled'.\n",
      info = secondName
    )
    expect_equal(subsetAssayNames(kept), c("t", "t/scaled"),
                 info = secondName)
    expect_equal(subsetParent(kept, "t"), list("ADT/counts"),
                 info = secondName)
    expect_equal(assay(kept, "t"), counts[1:2, ], info = secondName)
    expect_equal(assay(kept, "t", subsetAssayName = "scaled"),
                 counts[1:2, ] * 2, info = secondName)
    expect_identical(assayNames(altExp(kept, "ADT")), assayNames(adt),
                     info = secondName)
  }
})

test_that("removeSubset(dependents = \"keep\") keeps what a child saw (#122)", {
  # an altExp clean stores a piece of, seen by a subset made from clean
  es <- makeAdtEs()
  es <- createSubset(es, "child", cols = 2:5, parentAssay = "clean")
  adtBefore <- altExp(es, "ADT", subsetName = "child")
  expect_message(kept <- removeSubset(es, "clean", dependents = "keep"),
                 "Subset 'child' now stores its own assay 'ADT/clr'.",
                 fixed = TRUE)
  expect_equal(altExp(kept, "ADT", subsetName = "child"), adtBefore)
  expect_equal(assay(kept, "child"), assay(es, "child"))

  # a subset made from clean's view of ADT
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = c("CD3", "CD8"),
                     cols = 2:5, parentAssay = "clean/clr", altExp = "ADT")
  expect_message(kept <- removeSubset(es, "clean", dependents = "keep"),
                 "Subset 'clean.antibodies' now stores its own assay 'clr'.",
                 fixed = TRUE)
  expect_equal(assay(kept, "clean.antibodies"),
               assay(es, "clean.antibodies"))
  expect_equal(subsetParent(kept, "clean.antibodies"), list("ADT/clr"))
  expect_equal(subsetColnames(kept, "clean.antibodies"),
               subsetColnames(es, "clean.antibodies"))
  # also when clean's ADT has other rows than the main one (#127)
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[c("CD3", "CD8"), ]
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  said <- capture_messages(
    kept <- removeSubset(es, "clean", dependents = "keep")
  )
  expect_equal(said, paste0("Subset 'clean.antibodies' now stores its own ",
                            c("assays 'counts' and 'clr'",
                              "rowData column 'isotype'"), ".\n"))
  expect_equal(subsetViews(kept), subsetViews(es, "clean.antibodies"))

  # a subset made from the ADT a child saw from a removed subset that
  # stores a whole ADT keeps its features
  es <- makeAdtEs(cleanClr = FALSE)
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[c("CD8", "Isotype"), ]
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  es <- createSubset(es, "child", cols = 2:6, parentAssay = "clean")
  es <- createSubset(es, "g", rows = "Isotype", parentAssay = "child/counts",
                     altExp = "ADT")
  suppressMessages(kept <- removeSubset(es, "clean", dependents = "keep"))
  expect_equal(assay(kept, "g"), assay(es, "g"))
  expect_equal(altExp(kept, "ADT", subsetName = "child"),
               altExp(es, "ADT", subsetName = "child"))

  # spatial coordinates a removed subset stored
  es <- ExperimentSubset(makeImageSpe())
  es <- createSubset(es, "s1", cols = 2:6)
  subsetSpatialCoords(es, "s1") <- unname(subsetSpatialCoords(es, "s1")) + 1
  es <- createSubset(es, "child", cols = 2:3, parentAssay = "s1")
  coords <- subsetSpatialCoords(es, "child")
  expect_message(kept <- removeSubset(es, "s1", dependents = "keep"),
                 "Subset 'child' now stores its own spatialCoords.",
                 fixed = TRUE)
  expect_equal(subsetSpatialCoords(kept, "child"), coords)

  # and a row tree
  tse <- makeTreeTse()
  es <- ExperimentSubset(tse)
  es <- createSubset(es, "s1", rows = 2:7, cols = 1:4)
  es <- createSubset(es, "s2", rows = 2:4, cols = 1:2, parentAssay = "s1")
  subsetRowTree(es, "s1") <- makeOwnTree(tse)
  links <- subsetRowLinks(es, "s2")
  expect_message(kept <- removeSubset(es, "s1", dependents = "keep"),
                 "Subset 's2' now stores its own rowTree.", fixed = TRUE)
  expect_identical(subsetRowTree(kept, "s2"), makeOwnTree(tse))
  expect_equal(subsetRowLinks(kept, "s2"), links)
})

test_that("dependents skips a subset whose parent was already gone (#122)", {
  es <- makeParentEs()
  # s, and so u, made from an assay that is gone: set directly, since a
  # rename is followed (#126)
  es <- setParent(es, "s", "raw")
  expect_warning(
    assay(es, "logcounts", dependents = "remove") <- NULL,
    "Removed subset 'w': the assay 'logcounts' it was made from was removed.",
    fixed = TRUE
  )
  expect_equal(subsetNames(es), c("s", "t", "u"))
})

test_that("removeSubset(dependents = \"keep\") below a lost parent (#122)", {
  es <- makeParentEs()
  es <- createSubset(es, "c", rows = 1, cols = 1:2, parentAssay = "u")
  expected <- assay(es, "c")
  # u saw counts linked, so c is made from s, as when nothing is missing;
  # s's parent is set directly, since a rename is followed (#126)
  es <- setParent(es, "s", "raw")
  expect_silent(kept <- removeSubset(es, "u", dependents = "keep"))
  expect_equal(subsetParent(kept, "c")[[1]], "s")
  # and still sees its data once counts is back
  kept <- setParent(kept, "s", "counts")
  expect_equal(assay(kept, "c"), expected)
})

test_that("removeSubset() keeps a SummarizedExperiment's subsets (#122)", {
  m <- matrix(as.numeric(1:40), nrow = 4,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  es <- ExperimentSubset(SummarizedExperiment(list(counts = m)))
  es <- createSubset(es, "s", rows = 1:3, cols = 2:7, parentAssay = "counts")
  es <- setSubsetAssay(es, "s", assay(es, "s") * 2, "scaled")
  es <- createSubset(es, "t", rows = 1:2, cols = 1:3,
                     parentAssay = "s/scaled")
  expect_message(kept <- removeSubset(es, "s", dependents = "keep"),
                 "Subset 't' now stores its own assay 'scaled'.", fixed = TRUE)
  expect_equal(assay(kept, "t"), assay(es, "t"))
  expect_equal(subsetParent(kept, "t"), list("scaled"))
})

# Renaming main assays (#126) ----------------------------------------------

test_that("Subsets follow a rename of their main assay (#126)", {
  m <- matrix(as.numeric(1:40), nrow = 4,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  es <- ExperimentSubset(SingleCellExperiment(list(counts = m)))
  # q stores its own copy of counts
  es <- createSubset(es, "q", rows = 2:4, cols = 3:9, parentAssay = "counts")
  own <- assay(es, "q") + 1000
  suppressMessages(
    es <- setSubsetAssay(es, "q", own, "counts", unlink = TRUE)
  )
  es <- createSubset(es, "u", rows = 1:3, cols = 1:6, parentAssay = "counts")
  renamed <- es
  assayNames(renamed)[1] <- "raw"
  expect_equal(assay(renamed, "u"), m[1:3, 1:6])
  expect_equal(subsetParent(renamed, "u"), list("raw"))
  # q keeps reading its own copy
  expect_equal(assay(renamed, "q"), own)
  expect_equal(subsetParent(renamed, "q"), list("counts"))
  # assays<- with new names does the same
  viaAssays <- es
  assays(viaAssays) <- setNames(assays(es), "raw")
  expect_identical(viaAssays, renamed)
})

test_that("Subsets follow swapped main assay names (#126)", {
  es <- makeParentEs()
  before <- subsetViews(es, c("s", "w", "t", "u"))
  assayNames(es) <- c("logcounts", "counts")
  expect_equal(subsetParent(es, "s"), list("logcounts"))
  expect_equal(subsetParent(es, "w"), list("counts"))
  expect_equal(assay(es, "s"), assay(es, "logcounts")[1:3, 2:7])
  expect_equal(assay(es, "w"), assay(es, "counts")[1:2, 1:2])
  # the subsets below s still read what they did
  expect_equal(subsetParent(es, "t"), list("s/scaled", "s", "logcounts"))
  expect_equal(assay(es, "t"), before$t$scaled)
  expect_equal(assay(es, "u"), before$u$counts)
})

test_that("Qualified parents follow a rename of a linked assay (#126)", {
  es <- makeParentEs()
  es <- createSubset(es, "x", rows = 1:2, cols = 1:3,
                     parentAssay = "s/logcounts")
  expected <- assay(es, "x")
  # y is made from what s stores itself as counts
  suppressMessages(
    es <- setSubsetAssay(es, "s", assay(es, "s") + 100, "counts",
                         unlink = TRUE)
  )
  es <- createSubset(es, "y", rows = 2:3, cols = 1:2, parentAssay = "s/counts")
  ownY <- assay(es, "y")
  assayNames(es) <- c("raw", "lc")
  expect_equal(subsetParent(es, "x"), list("s/lc", "s", "counts"))
  expect_equal(assay(es, "x"), expected)
  expect_equal(subsetParent(es, "y"), list("s/counts", "s", "counts"))
  expect_equal(assay(es, "y"), ownY)
})

test_that("A main assay can't take a subset's name (#126)", {
  es <- makeParentEs()
  msg <- "Assay names must differ from subset names; 's' is a subset."
  renamed <- es
  expect_error(assayNames(renamed)[2] <- "s", msg, fixed = TRUE)
  expect_error(
    assays(renamed) <- c(assays(es), S4Vectors::SimpleList(s = assay(es))),
    msg, fixed = TRUE
  )
  expect_identical(renamed, es)
})

test_that("A rename can't hide a linked assay behind a stored one (#126)", {
  es <- makeParentEs()
  renamed <- es
  expect_error(
    assayNames(renamed)[1] <- "scaled",
    "Subset 's' already stores an assay called 'scaled'. Rename it first.",
    fixed = TRUE
  )
  expect_identical(renamed, es)
})

test_that("A rename doesn't capture a bare stored-assay parent (#126)", {
  # a subset recorded the way versions before 1.23.15 did, with a bare
  # parent stored in s1, which stores its own counts too
  m <- matrix(as.numeric(1:40), nrow = 4,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  es <- ExperimentSubset(SingleCellExperiment(list(counts = m)))
  es <- createSubset(es, "s1", rows = 1:3, cols = 1:6)
  suppressMessages(
    es <- setSubsetAssay(es, "s1", assay(es, "s1") + 1, "counts",
                         unlink = TRUE)
  )
  stored <- assay(es, "s1") * 10
  es <- setSubsetAssay(es, "s1", stored, "stored")
  es <- createSubset(es, "child", rows = 1:2, cols = 1:2,
                     parentAssay = "s1/stored")
  es <- setParent(es, "child", "stored")
  assayNames(es) <- "stored"
  expect_equal(assay(es, "child"), stored[1:2, 1:2])
  expect_equal(subsetParent(es, "child"), list("s1/stored", "s1", "counts"))
})

test_that("Subsets made from an altExp ignore main assay renames (#126)", {
  es <- makeAdtEs()
  es <- createSubset(es, "adt", rows = c("CD3", "CD8"), cols = 2:5,
                     altExp = "ADT")
  expected <- assay(es, "adt")
  assayNames(es) <- "raw"
  expect_equal(subsetParent(es, "adt"), list("ADT/counts"))
  expect_equal(assay(es, "adt"), expected)
  expect_equal(subsetParent(es, "clean"), list("raw"))
  expect_equal(assay(es, "clean"), assay(es, "raw")[, 3:14])
})

test_that("A subset with no recorded parent doesn't stop a rename (#126)", {
  # as saved before parents were recorded
  es <- makeParentEs()
  es <- setParent(es, "w", NULL)
  assayNames(es) <- c("raw", "lc")
  expect_equal(subsetParent(es, "s"), list("raw"))
})

test_that("A subset with its own copy of a qualified parent keeps it (#126)", {
  es <- makeParentEs()
  es <- createSubset(es, "c", rows = 1:2, cols = 1:2,
                     parentAssay = "s/logcounts")
  own <- assay(es, "c") + 500
  suppressMessages(
    es <- setSubsetAssay(es, "c", own, "logcounts", unlink = TRUE)
  )
  assayNames(es) <- c("raw", "lc")
  expect_equal(subsetParent(es, "c"), list("s/logcounts", "s", "raw"))
  expect_equal(assay(es, "c"), own)
})

test_that("A subset made from a subset name keeps its own copy (#145)", {
  es <- makeParentEs()
  # u, made from "s", stores its own copy of counts; z is made from u
  own <- assay(es, "u") * 5
  suppressMessages(
    es <- setSubsetAssay(es, "u", own, "counts", unlink = TRUE)
  )
  es <- createSubset(es, "z", rows = 1:2, cols = 1:2, parentAssay = "u")
  ownZ <- assay(es, "z")
  assayNames(es) <- c("raw", "lc")
  expect_equal(assay(es, "u"), own)
  expect_equal(subsetParent(es, "u"), list("s/counts", "s", "raw"))
  summary <- capture.output(subsetSummary(es))
  expect_match(summary[grepl("^[0-9]+ +u ", summary)], "s/counts (own copy)",
               fixed = TRUE)
  expect_equal(assay(es, "z"), ownZ)
  # s, without a copy of its own, follows the rename
  expect_equal(subsetParent(es, "s"), list("raw"))
  expect_equal(assay(es, "s"), assay(es, "raw")[1:3, 2:7])
})

test_that("A copy below a chain of subset names is kept on rename (#145)", {
  es <- makeParentEs()
  # x is made from u, made from s; only x stores its own counts
  es <- createSubset(es, "x", rows = 1:2, cols = 1:2, parentAssay = "u")
  own <- assay(es, "x") + 500
  suppressMessages(
    es <- setSubsetAssay(es, "x", own, "counts", unlink = TRUE)
  )
  assayNames(es) <- c("raw", "lc")
  expect_equal(assay(es, "x"), own)
  expect_equal(subsetParent(es, "x"), list("u/counts", "u", "s", "raw"))
  # u, without a copy of its own, keeps its parent and follows the rename
  expect_equal(subsetParent(es, "u"), list("s", "raw"))
  expect_equal(assay(es, "u"), assay(es, "raw")[2:3, 3:5])
})

test_that("A copy made from a subset that stores its own keeps it (#145)", {
  es <- makeParentEs()
  # s and u, made from "s", each store their own counts
  ownS <- assay(es, "s") + 100
  suppressMessages({
    es <- setSubsetAssay(es, "s", ownS, "counts", unlink = TRUE)
    ownU <- assay(es, "u") * 5
    es <- setSubsetAssay(es, "u", ownU, "counts", unlink = TRUE)
  })
  assayNames(es) <- c("raw", "lc")
  # u still finds counts through s, which keeps its own
  expect_equal(subsetParent(es, "u"), list("s", "counts"))
  expect_equal(assay(es, "u"), ownU)
  expect_equal(assay(es, "s"), ownS)
})

test_that("A rename to an empty, NA or repeated name stops (#126)", {
  es <- makeParentEs()
  renamed <- es
  for (value in list(c("x", "x"), c("counts", ""), c(NA, "logcounts"))) {
    expect_error(assayNames(renamed) <- value,
                 paste("Main assays that subsets were made from need",
                       "names that are unique, not empty and not NA."),
                 fixed = TRUE, info = paste(value, collapse = ", "))
  }
  expect_identical(renamed, es)
})

# A 4 x 10 matrix with dimnames, and the messages for assays without names
# (#124)
namesExample <- function() {
  m <- matrix(as.numeric(1:40), 4, 10,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  list(
    m = m,
    main = paste("Assays without names are not supported. Name every",
                 "assay, with assayNames<- or assay(x, \"name\") <- value."),
    newAltExp = function(name) {
      paste0("altExp '", name, "' has assays without names. Name them ",
             "with assayNames<- first.")
    },
    changedAltExp = function(name) {
      paste0("altExp '", name, "' has assays without names, so changes ",
             "to its assays can't be stored. Name them with assayNames<- ",
             "first.")
    }
  )
}

test_that("Main assays without names can't be added (#124)", {
  ex <- namesExample()
  m <- ex$m
  es <- ExperimentSubset(list(counts = m))
  changed <- es
  expect_error(assays(changed) <- list(m), ex$main, fixed = TRUE)
  expect_error(assays(changed) <- list(counts = m, m), ex$main,
               fixed = TRUE)
  expect_error(assays(changed) <- list(counts = m, m + 1), ex$main,
               fixed = TRUE)
  expect_error(assay(changed, 2) <- m, ex$main, fixed = TRUE)
  expect_error(assayNames(changed) <- "", ex$main, fixed = TRUE)
  expect_error(assayNames(changed) <- NA_character_, ex$main, fixed = TRUE)
  withNA <- list(counts = m, m + 1)
  names(withNA)[2] <- NA
  expect_error(assays(changed) <- withNA, ex$main, fixed = TRUE)
  expect_identical(changed, es)

  # with subsets too
  es <- createSubset(es, "s", rows = 1:2)
  changed <- es
  expect_error(assay(changed, 2) <- m, ex$main, fixed = TRUE)
  expect_error(assays(changed) <- list(m), ex$main, fixed = TRUE)
  expect_identical(changed, es)

  # named assays, and no assays, are fine
  assay(es, "plus") <- m + 1
  expect_equal(assayNames(es), c("counts", "plus"))
  empty <- ExperimentSubset(list(counts = m))
  assays(empty) <- list()
  expect_length(assays(empty), 0)
})

test_that("Saved unnamed main assays work until they change (#124)", {
  ex <- namesExample()
  m <- ex$m
  saved <- savedEs(SingleCellExperiment(list(counts = m, m + 1)))
  expect_equal(assayNames(saved), c("counts", ""))
  same <- saved
  assays(same) <- assays(same)
  expect_identical(same, saved)
  expect_equal(assay(saved, 2), m + 1)
  saved <- createSubset(saved, "s", rows = 1:2)
  expect_equal(assay(saved, "s"), m[1:2, ])

  changed <- saved
  expect_error(assay(changed, "counts") <- m * 2, ex$main, fixed = TRUE)
  expect_error(assay(changed, 2) <- m * 2, ex$main, fixed = TRUE)
  expect_identical(changed, saved)

  # naming them allows changes
  assayNames(saved) <- c("counts", "plus")
  assay(saved, "counts") <- m * 2
  expect_equal(assay(saved, "s"), m[1:2, ] * 2)
})

test_that("ExperimentSubset() needs names on altExps' assays (#124)", {
  ex <- namesExample()
  m <- ex$m
  adt <- SingleCellExperiment(list(counts = m[1:3, ]))
  for (hto in list(SingleCellExperiment(list(m[1:2, ])),
                   SingleCellExperiment(list(counts = m[1:2, ],
                                             m[1:2, ] + 1)))) {
    sce <- SingleCellExperiment(list(counts = m),
                                altExps = list(ADT = adt, HTO = hto))
    expect_error(ExperimentSubset(sce), ex$newAltExp("HTO"), fixed = TRUE)
  }
  # an NA name, on an altExp's assay or a main one
  hto <- SingleCellExperiment(list(m[1:2, ]))
  assayNames(hto) <- NA_character_
  sce <- SingleCellExperiment(list(counts = m), altExps = list(HTO = hto))
  expect_error(ExperimentSubset(sce), ex$newAltExp("HTO"), fixed = TRUE)
  sce <- SingleCellExperiment(list(counts = m))
  assayNames(sce) <- NA_character_
  expect_error(ExperimentSubset(sce), "unnamed assays", fixed = TRUE)
})

test_that("altExp<- on the main object needs assay names (#124)", {
  ex <- namesExample()
  m <- ex$m
  bad <- SingleCellExperiment(list(m[1:2, ]))
  es <- ExperimentSubset(list(counts = m))
  changed <- es
  expect_error(altExp(changed, "HTO") <- bad, ex$newAltExp("HTO"),
               fixed = TRUE)
  expect_error(altExps(changed) <- list(HTO = bad), ex$newAltExp("HTO"),
               fixed = TRUE)
  withNA <- bad
  assayNames(withNA) <- NA_character_
  expect_error(altExp(changed, "HTO") <- withNA, ex$newAltExp("HTO"),
               fixed = TRUE)
  # the second of two altExps of the same name
  named <- SingleCellExperiment(list(counts = m[1:2, ]))
  expect_error(altExps(changed) <- list(HTO = named, HTO = bad),
               ex$newAltExp("HTO"), fixed = TRUE)
  expect_identical(changed, es)

  # replacing a named altExp, by name, by position or as the first
  altExp(es, "HTO") <- SingleCellExperiment(list(counts = m[1:2, ]))
  changed <- es
  expect_error(altExp(changed, "HTO") <- bad, ex$changedAltExp("HTO"),
               fixed = TRUE)
  expect_error(altExp(changed, 1) <- bad, ex$changedAltExp("HTO"),
               fixed = TRUE)
  expect_error(altExp(changed) <- bad, ex$changedAltExp("HTO"),
               fixed = TRUE)
  expect_identical(changed, es)
})

test_that("Saved unnamed altExp assays work until they change (#124)", {
  ex <- namesExample()
  m <- ex$m
  hto <- SingleCellExperiment(list(m[1:2, ]))
  saved <- savedEs(SingleCellExperiment(list(counts = m),
                                        altExps = list(HTO = hto)))
  # new colData, another altExp, and removing it are fine
  tagged <- altExp(saved, "HTO")
  tagged$tag <- letters[1:10]
  altExp(saved, "HTO") <- tagged
  expect_equal(altExp(saved, "HTO")$tag, letters[1:10])
  adt <- SingleCellExperiment(list(counts = m[1:3, ]))
  altExp(saved, "ADT") <- adt
  expect_equal(altExpNames(saved), c("HTO", "ADT"))
  removed <- saved
  altExp(removed, "HTO") <- NULL
  expect_equal(altExpNames(removed), "ADT")
  # renaming it, with altExps<- or altExpNames<-
  renamed <- saved
  altExps(renamed) <- list(TAGS = altExp(saved, "HTO"),
                           ADT = altExp(saved, "ADT"))
  expect_equal(altExpNames(renamed), c("TAGS", "ADT"))
  renamed <- saved
  altExpNames(renamed) <- c("TAGS", "ADT")
  expect_equal(altExpNames(renamed), c("TAGS", "ADT"))

  # a copy of it, under another name or the same, stops
  copied <- saved
  expect_error(altExp(copied, "COPY") <- altExp(saved, "HTO"),
               ex$newAltExp("COPY"), fixed = TRUE)
  expect_error(altExps(copied) <- list(HTO = altExp(saved, "HTO"),
                                       HTO = altExp(saved, "HTO")),
               ex$newAltExp("HTO"), fixed = TRUE)
  expect_identical(copied, saved)

  # combining saved objects keeps it, but not one from another input
  other <- saved
  colnames(other) <- paste0("d", 1:10)
  combined <- combineCols(saved, other)
  expect_equal(dim(altExp(combined, "HTO")), c(2L, 20L))
  plain <- SingleCellExperiment(list(counts = m),
                                altExps = list(HTO = hto, ADT = adt))
  colnames(plain) <- paste0("d", 1:10)
  expect_error(combineCols(saved, plain), ex$newAltExp("HTO"),
               fixed = TRUE)

  # changing its assays stops
  changed <- altExp(saved, "HTO")
  assay(changed, withDimnames = FALSE) <- assay(changed) * 2
  same <- saved
  expect_error(altExp(same, "HTO") <- changed, ex$changedAltExp("HTO"),
               fixed = TRUE)
  expect_identical(same, saved)
})

test_that("Subsets' altExp setters need assay names (#124)", {
  ex <- namesExample()
  m <- ex$m
  sce <- SingleCellExperiment(
    list(counts = m),
    altExps = list(HTO = SingleCellExperiment(list(counts = m[1:2, ])))
  )
  es <- ExperimentSubset(sce)
  es <- createSubset(es, "s", cols = 1:5)
  bad <- SingleCellExperiment(list(m[1:2, 1:5]))
  changed <- es
  # a new altExp
  expect_error(altExp(changed, "NEW", subsetName = "s") <- bad,
               ex$newAltExp("NEW"), fixed = TRUE)
  expect_error(altExps(changed, subsetName = "s") <- list(HTO = bad[, 1:5],
                                                          NEW = bad),
               ex$changedAltExp("HTO"), fixed = TRUE)
  out <- getSubsetExperiment(es, "s")
  altExp(out, "NEW") <- bad
  expect_error(setSubsetExperiment(changed, "s", out), ex$newAltExp("NEW"),
               fixed = TRUE)
  # the second of two altExps of the same name
  expect_error(altExps(changed, subsetName = "s") <- list(NEW = bad[, 1:5],
                                                          NEW = bad),
               ex$newAltExp("NEW"), fixed = TRUE)
  # a linked altExp, with other rows
  expect_error(altExp(changed, "HTO", subsetName = "s") <- bad[1, ],
               ex$changedAltExp("HTO"), fixed = TRUE)
  expect_identical(changed, es)

  # a copy of a saved altExp with unnamed assays, in a subset
  saved <- savedEs(SingleCellExperiment(
    list(counts = m),
    altExps = list(HTO = SingleCellExperiment(list(m[1:2, ])))
  ))
  saved <- createSubset(saved, "s", cols = 1:5)
  copied <- saved
  expect_error(
    altExp(copied, "COPY", subsetName = "s") <-
      altExp(saved, "HTO", subsetName = "s"),
    ex$newAltExp("COPY"), fixed = TRUE
  )
  expect_identical(copied, saved)
})

test_that("A saved unnamed altExp is kept with dependents = 'keep' (#124)", {
  ex <- namesExample()
  m <- ex$m
  hto <- SingleCellExperiment(list(m[1:2, ]))
  es <- savedEs(SingleCellExperiment(list(counts = m),
                                     altExps = list(HTO = hto)))
  es <- createSubset(es, "a", cols = 1:5, parentAssay = "counts")
  tagged <- altExp(es, "HTO", subsetName = "a")
  tagged$tag <- letters[1:5]
  altExp(es, "HTO", subsetName = "a") <- tagged
  es <- createSubset(es, "b", cols = 1:3, parentAssay = "a")
  suppressMessages(es <- removeSubset(es, "a", dependents = "keep"))
  kept <- altExp(es, "HTO", subsetName = "b")
  expect_equal(kept$tag, letters[1:3])
  expect_equal(unname(assay(kept, withDimnames = FALSE)),
               unname(m[1:2, 1:3]))
})

test_that("setSubsetExperiment() needs names on value's assays (#132)", {
  ex <- namesExample()
  m <- ex$m
  es <- ExperimentSubset(list(counts = m))
  es <- createSubset(es, "s", cols = 1:5)
  suppressMessages(
    es <- setSubsetAssay(es, "s", assay(es, "s") * 2, "own")
  )
  msg <- paste("Assays without names are not supported. Name every assay",
               "of 'value' with assayNames<- first.")
  changed <- es
  # no names at all, which used to remove "own" without an error
  noNames <- getSubsetExperiment(es, "s")
  assays(noNames, withDimnames = FALSE) <- list(m[, 1:5] * 3)
  expect_error(setSubsetExperiment(changed, "s", noNames), msg,
               fixed = TRUE)
  # one assay without a name, and an NA name
  oneUnnamed <- getSubsetExperiment(es, "s")
  assays(oneUnnamed) <- c(assays(oneUnnamed), list(m[, 1:5] * 3))
  expect_error(setSubsetExperiment(changed, "s", oneUnnamed), msg,
               fixed = TRUE)
  assayNames(oneUnnamed)[3] <- NA
  expect_error(setSubsetExperiment(changed, "s", oneUnnamed), msg,
               fixed = TRUE)
  expect_identical(changed, es)
  expect_equal(subsetAssayNames(es), c("s", "s/own"))
})

test_that("Subsets don't see an unnamed main assay (#134)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  for (unnamed in list("", NA_character_)) {
    # unnamed assays only in an object saved before they were refused (#124)
    sce <- SingleCellExperiment(list(counts = counts, plus = counts + 1))
    assayNames(sce)[2] <- unnamed
    es <- savedEs(sce)
    es <- createSubset(es, "s", rows = 1:6)
    expect_identical(subsetAssayNames(es, "s"), "counts", info = unnamed)
    subsetExperiment <- getSubsetExperiment(es, "s")
    expect_identical(assayNames(subsetExperiment), "counts", info = unnamed)
    expect_equal(assay(subsetExperiment, "counts"), counts[1:6, ],
                 info = unnamed)
    # storing it back changes nothing
    updated <- setSubsetExperiment(es, "s", subsetExperiment)
    expect_identical(subsetAssayNames(updated), subsetAssayNames(es),
                     info = unnamed)
    expect_equal(assay(updated, "s"), counts[1:6, ], info = unnamed)
    expect_identical(assayNames(updated), assayNames(es), info = unnamed)
    expect_equal(assays(updated)[[2]], counts + 1, info = unnamed)

    # nor an unnamed assay of the altExp a subset was made from
    adt <- SingleCellExperiment(list(counts = counts[1:4, ],
                                     plus = counts[1:4, ] + 1))
    assayNames(adt)[2] <- unnamed
    es <- savedEs(SingleCellExperiment(list(counts = counts)))
    es <- setSavedAltExp(es, "ADT", adt)
    es <- createSubset(es, "s", rows = 1:3, altExp = "ADT")
    expect_identical(subsetAssayNames(es, "s"), "counts", info = unnamed)
    subsetExperiment <- getSubsetExperiment(es, "s")
    expect_identical(assayNames(subsetExperiment), "counts", info = unnamed)
    expect_equal(assay(subsetExperiment, "counts"), counts[1:3, ],
                 info = unnamed)
    updated <- setSubsetExperiment(es, "s", subsetExperiment)
    expect_identical(subsetAssayNames(updated), subsetAssayNames(es),
                     info = unnamed)
    expect_equal(assay(updated, "s"), counts[1:3, ], info = unnamed)
    expect_identical(assayNames(altExp(updated, "ADT")), assayNames(adt),
                     info = unnamed)
    expect_equal(assays(altExp(updated, "ADT"))[[2]], counts[1:4, ] + 1,
                 info = unnamed)
  }
})

test_that("dependents = \"keep\" stores a piece next to unnamed ones (#135)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), colnames(counts)))
  for (unnamed in list("", NA_character_)) {
    adt <- SingleCellExperiment(list(counts = adtCounts,
                                     plus = adtCounts + 1))
    es <- ExperimentSubset(SingleCellExperiment(list(counts = counts)))
    altExp(es, "ADT") <- adt
    es <- createSubset(es, "s", cols = 3:14)
    # s stores a piece of ADT, and t, made from s, sees it
    sAdt <- altExp(es, "ADT", subsetName = "s")
    assay(sAdt, "clr") <- log1p(assay(sAdt, "counts"))
    altExp(es, "ADT", subsetName = "s") <- sAdt
    es <- createSubset(es, "t", cols = 1:5, parentAssay = "s")
    # the main ADT with an unnamed assay, as saved before #124
    assayNames(adt)[2] <- unnamed
    es <- setSavedAltExp(es, "ADT", adt)
    seen <- altExp(es, "ADT", subsetName = "t")

    expect_equal(
      capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
      "Subset 't' now stores its own assay 'ADT/clr'.\n",
      info = unnamed
    )
    expect_equal(altExp(kept, "ADT", subsetName = "t"), seen, info = unnamed)
    # t stores only clr, and still sees the main ADT's assays linked
    internal <- ExperimentSubset:::.internalAssay(
      ExperimentSubset:::.subsets(kept)[["t"]]
    )
    expect_identical(assayNames(altExp(internal, "ADT")), "clr",
                     info = unnamed)
    expect_identical(altExp(kept, "ADT"), altExp(es, "ADT"), info = unnamed)
  }
})

test_that("dependents = \"keep\" stores a whole altExp it can't split (#135)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), colnames(counts)))
  for (unnamed in list("", NA_character_)) {
    # the main ADT and the whole ADT s stores have an unnamed assay with
    # other values, as saved before #124
    adt <- SingleCellExperiment(list(counts = adtCounts,
                                     plus = adtCounts + 1))
    assayNames(adt)[2] <- unnamed
    es <- savedEs(SingleCellExperiment(list(counts = counts)))
    es <- setSavedAltExp(es, "ADT", adt)
    es <- createSubset(es, "s", cols = 3:14)
    sAdt <- adt[, 3:14]
    assays(sAdt)[[2]] <- assays(sAdt)[[2]] * 10
    subsets <- ExperimentSubset:::.subsets(es)
    internal <- ExperimentSubset:::.internalAssay(subsets[["s"]])
    internal <- setSavedAltExp(internal, "ADT", sAdt)
    internal <- ExperimentSubset:::.setPieces(internal, character(0))
    ExperimentSubset:::.internalAssay(subsets[["s"]]) <- internal
    es <- ExperimentSubset:::`.subsets<-`(es, subsets)
    es <- createSubset(es, "t", cols = 1:5, parentAssay = "s")
    seen <- altExp(es, "ADT", subsetName = "t")
    expect_equal(assays(seen)[[2]], adtCounts[, 3:7] * 10 + 10,
                 info = unnamed)

    # t stores ADT whole, and sees what it saw
    expect_equal(
      capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
      c("Subset 't' now stores its own assay 'ADT/counts'.\n",
        "Subset 't' now stores its own unnamed assay of altExp 'ADT'.\n"),
      info = unnamed
    )
    expect_equal(altExp(kept, "ADT", subsetName = "t"), seen, info = unnamed)
    expect_identical(altExp(kept, "ADT"), altExp(es, "ADT"), info = unnamed)
  }
})

test_that("dependents = \"keep\" counts kept unnamed altExp assays (#136)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  for (unnamed in list("", NA_character_)) {
    hto <- SingleCellExperiment(list(counts = counts[1:4, 3:14],
                                     plus = counts[1:4, 3:14] + 1,
                                     times = counts[1:4, 3:14] * 2))
    assayNames(hto)[2:3] <- unnamed
    es <- ExperimentSubset(SingleCellExperiment(list(counts = counts)))
    es <- createSubset(es, "s", cols = 3:14)
    # s stores HTO with unnamed assays, as saved before #124
    subsets <- ExperimentSubset:::.subsets(es)
    internal <- ExperimentSubset:::.internalAssay(subsets[["s"]])
    internal <- setSavedAltExp(internal, "HTO", hto)
    ExperimentSubset:::.internalAssay(subsets[["s"]]) <- internal
    es <- ExperimentSubset:::`.subsets<-`(es, subsets)
    es <- createSubset(es, "t", cols = 1:5, parentAssay = "s")
    seen <- altExp(es, "HTO", subsetName = "t")

    expect_equal(
      capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
      c("Subset 't' now stores its own assay 'HTO/counts'.\n",
        "Subset 't' now stores its own 2 unnamed assays of altExp 'HTO'.\n"),
      info = unnamed
    )
    expect_equal(altExp(kept, "HTO", subsetName = "t"), seen, info = unnamed)
  }
})

test_that("Naming an unnamed parent assay repairs its subsets (#137)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  for (unnamed in list("", NA_character_)) {
    sce <- SingleCellExperiment(list(counts = counts, plus = counts + 1))
    assayNames(sce)[1] <- unnamed
    # a subset of the unnamed first assay, as a version that recorded its
    # name as the default parent saved it
    es <- savedEs(sce)
    es <- createSubset(es, "s", rows = 1:6, parentAssay = "plus")
    es <- createSubset(es, "s2", rows = 1:3, parentAssay = "s")
    es <- setParent(es, "s", unnamed)
    for (name in c("s", "s2")) {
      expect_error(
        assay(es, name),
        paste0("Subset '", name, "' was made from a main assay without a ",
               "name. Name it with assayNames<- first."),
        fixed = TRUE, info = unnamed
      )
    }
    expect_error(
      createSubset(es, "s3", rows = 1:2, parentAssay = "s"),
      paste0("Subset 's' was made from a main assay without a name. Name ",
             "it with assayNames<- first."),
      fixed = TRUE, info = unnamed
    )

    # naming it, alone or with the others, carries the subsets along
    named <- es
    assayNames(named)[1] <- "counts"
    expect_equal(subsetParent(named, "s"), list("counts"), info = unnamed)
    expect_equal(subsetParent(named, "s2"), list("s", "counts"),
                 info = unnamed)
    expect_equal(assay(named, "s"), counts[1:6, ], info = unnamed)
    expect_equal(assay(named, "s2"), counts[1:3, ], info = unnamed)
    expect_identical(subsetAssayNames(named, "s"), c("counts", "plus"),
                     info = unnamed)
    expect_identical(assayNames(getSubsetExperiment(named, "s")),
                     c("counts", "plus"), info = unnamed)
    allNamed <- es
    assayNames(allNamed) <- c("counts", "plus")
    expect_identical(allNamed, named, info = unnamed)

    # as for a named parent, a name that the subset stores an assay of
    # stops, rather than have it read that one
    suppressMessages(
      hiding <- setSubsetAssay(es, "s", counts[1:6, ] * 100, "counts")
    )
    expect_error(
      assayNames(hiding)[1] <- "counts",
      "Subset 's' already stores an assay called 'counts'. Rename it first.",
      fixed = TRUE, info = unnamed
    )
    # and so does one that a subset made from it stores
    suppressMessages(
      hiding <- setSubsetAssay(es, "s2", counts[1:3, ] * 100, "counts")
    )
    expect_error(
      assayNames(hiding)[1] <- "counts",
      paste0("Subset 's2' already stores an assay called 'counts'. ",
             "Rename it first."),
      fixed = TRUE, info = unnamed
    )
  }
})

test_that("A subset replaces an altExp next to unnamed assays (#135)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), colnames(counts)))
  for (unnamed in list("", NA_character_)) {
    adt <- SingleCellExperiment(list(counts = adtCounts,
                                     plus = adtCounts + 1))
    assayNames(adt)[2] <- unnamed
    # the main ADT with an unnamed assay, as saved before #124
    es <- savedEs(SingleCellExperiment(list(counts = counts)))
    es <- setSavedAltExp(es, "ADT", adt)
    es <- createSubset(es, "s", cols = 3:14)
    # an ADT of other rows replaces the linked one: only its named assay
    # needs unlink
    other <- SingleCellExperiment(
      list(counts = matrix(1, 2, 12,
                           dimnames = list(c("a", "b"),
                                           colnames(counts)[3:14])))
    )
    expect_error(
      altExp(es, "ADT", subsetName = "s") <- other,
      paste0("'ADT/counts' in subset 's' is linked to the main altExp ",
             "'ADT'. Set unlink = TRUE"),
      fixed = TRUE, info = unnamed
    )
    expect_equal(
      capture_messages(
        altExp(es, "ADT", subsetName = "s", unlink = TRUE) <- other
      ),
      paste0("Subset 's' now stores its own 'ADT/counts', unlinked from ",
             "the main altExp 'ADT'.\n"),
      info = unnamed
    )
    expect_equal(altExp(es, "ADT", subsetName = "s"), other, info = unnamed)
    expect_identical(assayNames(altExp(es, "ADT")), assayNames(adt),
                     info = unnamed)

    # altExps<- and setSubsetExperiment() do the same
    es <- createSubset(es, "s2", cols = 3:14)
    suppressMessages(
      altExps(es, subsetName = "s2", unlink = TRUE) <- list(ADT = other)
    )
    expect_equal(altExp(es, "ADT", subsetName = "s2"), other, info = unnamed)
    es <- createSubset(es, "s3", cols = 3:14)
    out <- getSubsetExperiment(es, "s3")
    altExp(out, "ADT") <- other
    suppressMessages(
      es <- setSubsetExperiment(es, "s3", out, unlink = TRUE)
    )
    expect_equal(altExp(es, "ADT", subsetName = "s3"), other, info = unnamed)
  }
})

test_that("dependents = \"keep\" with unnamed altExp assays, chained (#135)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), colnames(counts)))
  adt <- SingleCellExperiment(list(counts = adtCounts, plus = adtCounts + 1))
  es <- ExperimentSubset(SingleCellExperiment(list(counts = counts)))
  altExp(es, "ADT") <- adt
  es <- createSubset(es, "s", cols = 3:14)
  sAdt <- altExp(es, "ADT", subsetName = "s")
  assay(sAdt, "clr") <- log1p(assay(sAdt, "counts"))
  altExp(es, "ADT", subsetName = "s") <- sAdt
  # t stores a piece of its own, and u is made from t
  es <- createSubset(es, "t", cols = 1:8, parentAssay = "s")
  tAdt <- altExp(es, "ADT", subsetName = "t")
  assay(tAdt, "norm") <- assay(tAdt, "counts") / 2
  altExp(es, "ADT", subsetName = "t") <- tAdt
  es <- createSubset(es, "u", cols = 1:4, parentAssay = "t")
  assayNames(adt)[2] <- ""
  es <- setSavedAltExp(es, "ADT", adt)
  seenT <- altExp(es, "ADT", subsetName = "t")
  seenU <- altExp(es, "ADT", subsetName = "u")
  expect_equal(
    capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
    "Subset 't' now stores its own assay 'ADT/clr'.\n"
  )
  expect_equal(altExp(kept, "ADT", subsetName = "t"), seenT)
  expect_equal(altExp(kept, "ADT", subsetName = "u"), seenU)
  internal <- ExperimentSubset:::.internalAssay(
    ExperimentSubset:::.subsets(kept)[["t"]]
  )
  expect_identical(sort(assayNames(altExp(internal, "ADT"))),
                   c("clr", "norm"))
})

test_that("dependents = \"keep\" stores whole for \"\" against NA (#135)", {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), colnames(counts)))
  # the main ADT's unnamed assay is "", that of the whole ADT s stores NA,
  # with the same values
  adt <- SingleCellExperiment(list(counts = adtCounts, plus = adtCounts + 1))
  assayNames(adt)[2] <- ""
  es <- savedEs(SingleCellExperiment(list(counts = counts)))
  es <- setSavedAltExp(es, "ADT", adt)
  es <- createSubset(es, "s", cols = 3:14)
  sAdt <- adt[, 3:14]
  assayNames(sAdt)[2] <- NA
  subsets <- ExperimentSubset:::.subsets(es)
  internal <- ExperimentSubset:::.internalAssay(subsets[["s"]])
  internal <- setSavedAltExp(internal, "ADT", sAdt)
  internal <- ExperimentSubset:::.setPieces(internal, character(0))
  ExperimentSubset:::.internalAssay(subsets[["s"]]) <- internal
  es <- ExperimentSubset:::`.subsets<-`(es, subsets)
  es <- createSubset(es, "t", cols = 1:5, parentAssay = "s")
  seen <- altExp(es, "ADT", subsetName = "t")
  expect_equal(
    capture_messages(kept <- removeSubset(es, "s", dependents = "keep")),
    c("Subset 't' now stores its own assay 'ADT/counts'.\n",
      "Subset 't' now stores its own unnamed assay of altExp 'ADT'.\n")
  )
  expect_equal(altExp(kept, "ADT", subsetName = "t"), seen)
  expect_identical(assayNames(altExp(kept, "ADT", subsetName = "t"))[2],
                   NA_character_)
})

# An object with an altExp "ADT" of 4 proteins and a subset "s" of cells
# 3 to 14 that stores value as its ADT, as saved before every assay needed
# a name (#124), with pieces recorded as given (none by default, as
# before pieces were recorded)
makeSavedAdtPart <- function(value, pieces = NULL) {
  counts <- matrix(as.numeric(1:200), nrow = 10,
                   dimnames = list(paste0("g", 1:10), paste0("c", 1:20)))
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), colnames(counts)))
  es <- ExperimentSubset(SingleCellExperiment(list(counts = counts)))
  altExp(es, "ADT") <- SingleCellExperiment(list(counts = adtCounts))
  es <- createSubset(es, "s", cols = 3:14)
  subsets <- ExperimentSubset:::.subsets(es)
  internal <- ExperimentSubset:::.internalAssay(subsets[["s"]])
  internal <- setSavedAltExp(internal, "ADT", value)
  internal <- ExperimentSubset:::.setPieces(internal, pieces)
  ExperimentSubset:::.internalAssay(subsets[["s"]]) <- internal
  ExperimentSubset:::`.subsets<-`(es, subsets)
}

# An ADT of cells 3 to 14 with counts, clr and an assay called unnamed
savedAdtPart <- function(unnamed) {
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), paste0("c", 1:20)))
  part <- SingleCellExperiment(list(counts = adtCounts[, 3:14],
                                    clr = log1p(adtCounts[, 3:14]),
                                    double = adtCounts[, 3:14] * 2))
  assayNames(part)[3] <- unnamed
  part
}

test_that("A stored altExp with an unnamed assay reads whole (#140)", {
  for (unnamed in list("", NA_character_)) {
    part <- savedAdtPart(unnamed)
    es <- makeSavedAdtPart(part)
    es <- createSubset(es, "t", cols = 1:5, parentAssay = "s")

    # s sees what it stores, as when it was saved
    expect_no_error(adt <- altExp(es, "ADT", subsetName = "s"))
    expect_identical(assayNames(adt), c("counts", "clr", unnamed),
                     info = unnamed)
    expect_equal(unname(as.list(assays(adt, withDimnames = FALSE))),
                 unname(as.list(assays(part, withDimnames = FALSE))),
                 info = unnamed)
    expect_equal(colnames(adt), paste0("c", 3:14), info = unnamed)
    expect_equal(altExps(es, subsetName = "s")[["ADT"]], adt, info = unnamed)
    expect_equal(altExp(getSubsetExperiment(es, "s"), "ADT"), adt,
                 info = unnamed)
    # t, made from s, sees s's ADT, cut to its cells
    expect_equal(altExp(es, "ADT", subsetName = "t"), adt[, 1:5],
                 info = unnamed)
  }
})

test_that("A recorded piece with an unnamed assay reads whole (#140)", {
  for (unnamed in list("", NA_character_)) {
    # a piece of clr and the unnamed assay
    part <- SingleCellExperiment(assays(savedAdtPart(unnamed))[2:3])
    es <- makeSavedAdtPart(part, pieces = "ADT")
    expect_no_error(adt <- altExp(es, "ADT", subsetName = "s"))
    expect_identical(assayNames(adt), c("clr", unnamed), info = unnamed)
    expect_equal(unname(as.list(assays(adt, withDimnames = FALSE))),
                 unname(as.list(assays(part, withDimnames = FALSE))),
                 info = unnamed)
  }
})

test_that("Storing altExps keeps one with an unnamed assay whole (#140)", {
  for (unnamed in list("", NA_character_)) {
    part <- savedAdtPart(unnamed)
    es <- makeSavedAdtPart(part)
    expect_no_error(adt <- altExp(es, "ADT", subsetName = "s"))

    # storing another altExp leaves ADT as it was, recorded whole
    hto <- SingleCellExperiment(list(counts = assay(adt, "counts")[1:2, ]))
    rownames(hto) <- c("h1", "h2")
    altExp(es, "HTO", subsetName = "s") <- hto
    expect_equal(altExp(es, "ADT", subsetName = "s"), adt, info = unnamed)
    expect_equal(altExp(es, "HTO", subsetName = "s"), hto, info = unnamed)
    internal <- ExperimentSubset:::.internalAssay(
      ExperimentSubset:::.subsets(es)[["s"]]
    )
    expect_false(ExperimentSubset:::.isPiece(internal, "ADT"), info = unnamed)

    # once named and stored again, it stays whole: s doesn't see an assay
    # added to the main ADT
    assayNames(adt)[3] <- "double"
    altExp(es, "ADT", subsetName = "s") <- adt
    expect_equal(altExp(es, "ADT", subsetName = "s"), adt, info = unnamed)
    main <- altExp(es, "ADT")
    assay(main, "other") <- assay(main, "counts") + 1
    altExp(es, "ADT") <- main
    expect_identical(assayNames(altExp(es, "ADT", subsetName = "s")),
                     c("counts", "clr", "double"), info = unnamed)
  }
})

test_that("A stored altExp whose assays all lack names reads whole (#140)", {
  adtCounts <- matrix(as.numeric(1:80), nrow = 4,
                      dimnames = list(paste0("p", 1:4), paste0("c", 1:20)))
  part <- SingleCellExperiment(list(adtCounts[, 3:14] * 2))
  es <- makeSavedAdtPart(part)
  # s sees its own unnamed assay, not the main ADT's counts
  adt <- altExp(es, "ADT", subsetName = "s")
  expect_null(assayNames(adt))
  expect_equal(assay(adt, 1, withDimnames = FALSE), adtCounts[, 3:14] * 2)
  # storing another altExp leaves it as it was
  hto <- SingleCellExperiment(list(counts = adtCounts[1:2, 3:14]))
  rownames(hto) <- c("h1", "h2")
  altExp(es, "HTO", subsetName = "s") <- hto
  expect_equal(altExp(es, "ADT", subsetName = "s"), adt)
})

test_that("A whole stored altExp with an unnamed assay stays (#140)", {
  for (unnamed in list("", NA_character_)) {
    es <- makeSavedAdtPart(savedAdtPart(unnamed))
    expect_no_error(adt <- altExp(es, "ADT", subsetName = "s"))
    # the main ADT gets another protein: s's ADT doesn't add to it, so it
    # isn't dropped
    main <- SingleCellExperiment(list(
      counts = matrix(1, 5, 20, dimnames = list(paste0("p", 1:5),
                                                colnames(es)))
    ))
    expect_no_warning(altExp(es, "ADT") <- main)
    expect_equal(altExp(es, "ADT", subsetName = "s"), adt, info = unnamed)
    # nor when the main ADT is removed
    expect_no_warning(altExp(es, "ADT") <- NULL)
    expect_equal(altExp(es, "ADT", subsetName = "s"), adt, info = unnamed)
  }
})

# The line of subsetSummary(es) for subset name
summaryLine <- function(es, name) {
  lines <- capture.output(subsetSummary(es))
  lines[grepl(paste0("^[0-9]+ +", name, " "), lines)]
}

# makeParentEs() with a subset v that stores its own unlinked "counts"
makeOwnCopyEs <- function() {
  es <- makeParentEs()
  es <- createSubset(es, "v", rows = 2:4, cols = 3:9, parentAssay = "counts")
  suppressMessages(
    setSubsetAssay(es, "v", assay(es, "v") * 10, "counts", unlink = TRUE)
  )
}

test_that("A subset can't drop the only copy of its parent data (#128)", {
  es <- makeOwnCopyEs()
  suppressMessages(assay(es, "counts", dependents = "keep") <- NULL)
  before <- subsetViews(es)
  value <- getSubsetExperiment(es, "s")
  assays(value) <- list(other = assay(value, "counts") + 1)
  msg <- paste0("Subset 's' was made from 'counts', which only it stores ",
                "now. Keep 'counts' in 'value', or remove the subset with ",
                "removeSubset().")
  for (dependents in c("keep", "remove", "error")) {
    unchanged <- es
    expect_error(
      unchanged <- setSubsetExperiment(unchanged, "s", value,
                                       dependents = dependents),
      msg, fixed = TRUE
    )
    expect_identical(unchanged, es)
  }
  expect_error(setSubsetExperiment(es, "s", value), msg, fixed = TRUE)
  # s doesn't read v's copy
  expect_equal(subsetViews(es), before)
  expect_equal(subsetParent(es, "s"), list("counts"))
  # changing the copy, or the other assays, still works
  value <- getSubsetExperiment(es, "s")
  assay(value, "counts") <- assay(value, "counts") + 1
  expect_no_error(changed <- setSubsetExperiment(es, "s", value,
                                                 unlink = TRUE))
  expect_equal(assay(changed, "s"), assay(es, "s") + 1)

  # the same for a subset kept from an altExp assay
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = c("CD3", "CD4", "CD8"),
                     parentAssay = "clean/clr", altExp = "ADT")
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", dependents = "keep") <- NULL
  )
  value <- getSubsetExperiment(es, "clean.antibodies")
  assay(value, "clr") <- NULL
  expect_error(setSubsetExperiment(es, "clean.antibodies", value),
               paste0("Subset 'clean.antibodies' was made from 'clr', ",
                      "which only it stores now."), fixed = TRUE)
})

test_that("subsetSummary() marks subsets that hold their parent data (#128)", {
  es <- makeOwnCopyEs()
  # a copy stored with unlink while the main assay is there isn't marked
  for (name in subsetNames(es))
    expect_no_match(summaryLine(es, name), "own copy", fixed = TRUE)

  # kept when a main assay is removed; v, which stored its own copy
  # already, now holds its parent data too
  kept <- es
  suppressMessages(assay(kept, "counts", dependents = "keep") <- NULL)
  expect_match(summaryLine(kept, "s"), "counts (own copy)", fixed = TRUE)
  expect_match(summaryLine(kept, "v"), "counts (own copy)", fixed = TRUE)
  for (name in c("t", "u", "w"))
    expect_no_match(summaryLine(kept, name), "own copy", fixed = TRUE)
  # and with dependents = "remove": v isn't removed, and is marked
  removed <- es
  suppressWarnings(assay(removed, "counts", dependents = "remove") <- NULL)
  expect_equal(subsetNames(removed), c("w", "v"))
  expect_match(summaryLine(removed, "v"), "counts (own copy)", fixed = TRUE)

  # with only v made from counts, the default dependents removes it
  # without an error
  alone <- removeSubset(es, c("s", "t", "u"))
  removed <- alone
  assay(removed, "counts") <- NULL
  expect_match(summaryLine(removed, "v"), "counts (own copy)", fixed = TRUE)
  expect_equal(assay(removed, "v"), assay(alone, "v"))

  # a rename leaves v with its own copy and its recorded parent
  renamed <- alone
  assayNames(renamed) <- c("raw", "logcounts")
  expect_match(summaryLine(renamed, "v"), "counts (own copy)", fixed = TRUE)
  expect_equal(subsetParent(renamed, "v"), list("counts"))

  # kept when a subset's assay is removed: t, made from "s/scaled"
  value <- getSubsetExperiment(es, "s")
  assay(value, "scaled") <- NULL
  suppressMessages(
    kept <- setSubsetExperiment(es, "s", value, dependents = "keep")
  )
  expect_match(summaryLine(kept, "t"), "s/scaled (own copy) -> s -> counts",
               fixed = TRUE)
  expect_no_match(summaryLine(kept, "u"), "own copy", fixed = TRUE)

  # kept by removeSubset(): t now holds its parent data; u, made from s's
  # linked counts, is made from the main counts instead
  suppressMessages(kept <- removeSubset(es, "s", dependents = "keep"))
  expect_match(summaryLine(kept, "t"), "scaled (own copy)", fixed = TRUE)
  expect_no_match(summaryLine(kept, "u"), "own copy", fixed = TRUE)

  # t storing its own scaled already, with unlink: holds its parent data
  # once s's is gone, by either path, though it stores nothing new
  ownT <- es
  suppressMessages(
    ownT <- setSubsetAssay(ownT, "t", assay(ownT, "t") + 1, "scaled",
                           unlink = TRUE)
  )
  expect_no_match(summaryLine(ownT, "t"), "own copy", fixed = TRUE)
  expect_no_message(kept <- setSubsetExperiment(ownT, "s", value))
  expect_match(summaryLine(kept, "t"), "s/scaled (own copy)", fixed = TRUE)
  expect_equal(assay(kept, "t"), assay(ownT, "t"))
  suppressMessages(kept <- removeSubset(ownT, "s", dependents = "keep"))
  expect_match(summaryLine(kept, "t"), "scaled (own copy)", fixed = TRUE)
  expect_equal(assay(kept, "t"), assay(ownT, "t"))

  # kept when an altExp assay is removed
  es <- makeAdtEs()
  es <- createSubset(es, "clean.antibodies", rows = c("CD3", "CD4", "CD8"),
                     parentAssay = "clean/clr", altExp = "ADT")
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", dependents = "keep") <- NULL
  )
  expect_match(summaryLine(es, "clean.antibodies"), "(own copy)",
               fixed = TRUE)
  expect_no_match(summaryLine(es, "clean"), "own copy", fixed = TRUE)
})

test_that("A subset isn't marked while its parent's data remains (#128)", {
  # x, made from s's counts, stores its own; s keeps a copy of the main
  # counts, which x then sees linked again
  es <- makeParentEs()
  es <- createSubset(es, "x", rows = 1:2, cols = 1:3, parentAssay = "s/counts")
  suppressMessages(
    es <- setSubsetAssay(es, "x", assay(es, "x") * 3, "counts", unlink = TRUE)
  )
  kept <- es
  suppressMessages(assay(kept, "counts", dependents = "keep") <- NULL)
  expect_match(summaryLine(kept, "s"), "counts (own copy)", fixed = TRUE)
  expect_no_match(summaryLine(kept, "x"), "own copy", fixed = TRUE)
  value <- getSubsetExperiment(kept, "x")
  assays(value) <- list(logcounts = assay(value, "logcounts"))
  expect_no_error(dropped <- setSubsetExperiment(kept, "x", value))
  expect_equal(assay(dropped, "x"), assay(es, "s")[1:2, 1:3])

})

test_that("A re-rooted subset isn't marked while its parent remains (#128)", {
  # removeSubset(): u, made from s, which stored its own counts, is made
  # from the main counts, still there; t, made from s's scaled, isn't
  es <- makeParentEs()
  suppressMessages(
    es <- setSubsetAssay(es, "s", assay(es, "s") + 100, "counts",
                         unlink = TRUE)
  )
  suppressMessages(kept <- removeSubset(es, "s", dependents = "keep"))
  expect_equal(subsetParent(kept, "u"), list("counts"))
  expect_no_match(summaryLine(kept, "u"), "own copy", fixed = TRUE)
  expect_match(summaryLine(kept, "t"), "scaled (own copy)", fixed = TRUE)
  expect_equal(assay(kept, "u"), assay(es, "u"))
  value <- getSubsetExperiment(kept, "u")
  assays(value) <- list(logcounts = assay(value, "logcounts"))
  expect_no_error(dropped <- setSubsetExperiment(kept, "u", value))
  expect_equal(assay(dropped, "u"), assay(es, "counts")[2:3, 3:5])
})

test_that("A subset keeps holding its parent data through changes (#128)", {
  es <- makeOwnCopyEs()
  suppressMessages(assay(es, "counts", dependents = "keep") <- NULL)
  # a main assay of that name added back doesn't link it again
  added <- es
  assay(added, "counts") <- assay(added, "logcounts") * 0
  expect_match(summaryLine(added, "s"), "counts (own copy)", fixed = TRUE)
  expect_equal(subsetViews(added, c("s", "t", "u", "v")),
               subsetViews(es, c("s", "t", "u", "v")))
  # [ and cbind keep it
  cut <- es[, 1:9]
  expect_match(summaryLine(cut, "s"), "counts (own copy)", fixed = TRUE)
  expect_equal(assay(cut, "s"), assay(es, "s"))
  other <- ExperimentSubset(SingleCellExperiment(
    list(logcounts = assay(es, "logcounts")[, 1:2])
  ))
  colnames(other) <- c("d1", "d2")
  combined <- cbind(es, other)
  expect_match(summaryLine(combined, "s"), "counts (own copy)", fixed = TRUE)
  expect_equal(subsetViews(combined, c("s", "t", "u", "v")),
               subsetViews(es, c("s", "t", "u", "v")))
})

test_that("ownsParent must be one value (#128)", {
  expect_error(ExperimentSubset:::AssaySubset(ownsParent = logical(0)),
               "'ownsParent' must be TRUE, FALSE or NA.", fixed = TRUE)
  expect_error(ExperimentSubset:::AssaySubset(ownsParent = c(TRUE, FALSE)),
               "'ownsParent' must be TRUE, FALSE or NA.", fixed = TRUE)
  expect_true(validObject(ExperimentSubset:::AssaySubset(ownsParent = NA)))
})

test_that("Objects saved before the ownsParent slot still work (#128)", {
  set.seed(1)
  counts <- matrix(rpois(60, lambda = 5), nrow = 6,
                   dimnames = list(paste0("gene", 1:6),
                                   paste0("cell", 1:10)))
  path <- test_path("fixtures", "es-1.25.3.rds")
  old <- readRDS(path)
  updated <- updateObject(readRDS(path))
  expect_false(methods::.hasSlot(ExperimentSubset:::.subsets(old)[["s"]],
                                 "ownsParent"))
  for (subset in as.list(ExperimentSubset:::.subsets(updated))) {
    expect_true(methods::.hasSlot(subset, "ownsParent"))
    expect_true(validObject(subset))
  }
  for (es in list(old, updated)) {
    expect_equal(assay(es, "s"), counts[1:4, 1:8])
    expect_equal(assay(es, "t"), counts[1:3, 1:5])
    expect_equal(assay(es, "u"), counts[2:5, 2:9] * 10L)
    expect_equal(subsetParent(es, "s"), list("counts"))
    expect_equal(subsetParent(es, "t"), list("s", "counts"))
    expect_match(summaryLine(es, "s"), "counts (own copy)", fixed = TRUE)
    expect_match(summaryLine(es, "u"), "counts (own copy)", fixed = TRUE)
    expect_no_match(summaryLine(es, "t"), "own copy", fixed = TRUE)
    # s can't drop its copy, and so can't come to read u's
    value <- getSubsetExperiment(es, "s")
    assays(value) <- list(other = assay(value, "counts") + 1)
    expect_error(setSubsetExperiment(es, "s", value, dependents = "keep"),
                 "Subset 's' was made from 'counts', which only it stores",
                 fixed = TRUE)
  }
  # a change records it in the old object too, so a main assay of that
  # name added back doesn't change it, as for an updated object
  for (es in list(old, updated)) {
    assay(es, "counts") <- counts * 0L
    expect_match(summaryLine(es, "s"), "counts (own copy)", fixed = TRUE)
    expect_equal(assay(es, "s"), counts[1:4, 1:8])
    value <- getSubsetExperiment(es, "s")
    assays(value) <- list(other = assay(value, "counts") + 1)
    expect_error(setSubsetExperiment(es, "s", value, dependents = "keep"),
                 "Subset 's' was made from 'counts', which only it stores",
                 fixed = TRUE)
  }
})

# Checks that creating subset subsetName in es changes nothing that es's
# subsets see, and that the new subset reads parentAssay; returns es with it
expectNameAccepted <- function(es, subsetName, parentAssay) {
  seen <- subsetViews(es)
  parents <- lapply(subsetNames(es), function(name) subsetParent(es, name))
  want <- assay(es, parentAssay)[2:3, 1:2]
  out <- createSubset(es, subsetName, rows = 2:3, cols = 1:2,
                      parentAssay = parentAssay)
  expect_equal(subsetViews(out, subsetNames(es)), seen)
  expect_equal(lapply(subsetNames(es), function(name) subsetParent(out, name)),
               parents)
  expect_equal(assay(out, subsetName), want)
  expect_equal(subsetParent(out, subsetName)[[1]], parentAssay)
  out
}

test_that("A new subset can have a kept subset's removed parent (#153)", {
  es <- makeParentEs()
  suppressMessages(assay(es, "counts", dependents = "keep") <- NULL)
  es <- expectNameAccepted(es, "counts", "logcounts")
  expect_equal(subsetParent(es, "s"), list("counts"))
  # the summary tells s's own copy from the subset called counts
  expect_match(summaryLine(es, "s"), "counts (own copy)", fixed = TRUE)
  # a subset made from "counts" is made from the subset, not from s's copy
  es <- createSubset(es, "z", rows = 1, cols = 1:2, parentAssay = "counts")
  expect_equal(subsetParent(es, "z"), list("counts", "logcounts"))
})

test_that("A new subset can have a renamed parent held as a copy (#153)", {
  # v stores its own counts; once the main counts is renamed, v holds it
  es <- makeOwnCopyEs()
  assayNames(es)[assayNames(es) == "counts"] <- "raw"
  expect_equal(subsetParent(es, "v"), list("counts"))
  expectNameAccepted(es, "counts", "logcounts")
})

test_that("Combined objects can share a kept subset's parent name (#153)", {
  kept <- makeParentEs()
  suppressMessages(assay(kept, "counts", dependents = "keep") <- NULL)
  m <- assay(kept, "logcounts")
  colnames(m) <- paste0("d", seq_len(ncol(m)))
  other <- ExperimentSubset(SingleCellExperiment(list(logcounts = m)))
  other <- createSubset(other, "counts", rows = 1:2, cols = 1:2,
                        parentAssay = "logcounts")
  byRows <- assay(kept, "logcounts")
  rownames(byRows) <- paste0("h", seq_len(nrow(byRows)))
  below <- ExperimentSubset(SingleCellExperiment(list(logcounts = byRows)))
  below <- createSubset(below, "counts", rows = 1:2, cols = 1:2,
                        parentAssay = "logcounts")
  # combineCols() and combineRows() return DelayedMatrix assays
  plainViews <- function(es) {
    lapply(subsetViews(es, subsetNames(kept)), lapply, as.matrix)
  }
  seen <- plainViews(kept)
  results <- list(cbind(kept, other), cbind(other, kept),
                  combineCols(kept, other), rbind(kept, below),
                  rbind(below, kept), combineRows(kept, below))
  for (i in seq_along(results)) {
    combined <- results[[i]]
    expect_equal(plainViews(combined), seen, info = paste(i))
    expect_equal(subsetParent(combined, "s"), list("counts"), info = paste(i))
    source <- if (i <= 3) other else below
    expect_equal(as.matrix(assay(combined, "counts")),
                 as.matrix(assay(source, "counts")), info = paste(i))
  }
  # a main assay of that name is fine: s keeps reading its own copy
  other <- removeSubset(other, "counts")
  assay(other, "counts") <- m * 0
  combined <- combineCols(kept, other)
  expect_equal(assay(combined, "s"), assay(kept, "s"))
})

test_that("A new subset can have a re-rooted subset's parent (#153)", {
  # c, made from P's own x, holds x once P is removed: x was never a main
  # assay
  es <- makeParentEs()
  es <- createSubset(es, "P", rows = 1:3, cols = 1:8, parentAssay = "counts")
  es <- setSubsetAssay(es, "P", assay(es, "P") * 100, "x")
  es <- createSubset(es, "c", rows = 1:2, cols = 2:5, parentAssay = "P/x")
  before <- assay(es, "c")
  suppressMessages(es <- removeSubset(es, "P", dependents = "keep"))
  expect_equal(subsetParent(es, "c"), list("x"))
  es <- expectNameAccepted(es, "x", "logcounts")
  expect_equal(assay(es, "c"), before)
})

# makeParentEs() with a subset y, made from "s/counts", that holds its own
# copy of it once the main counts is renamed "raw"
makeQualifiedHeldEs <- function() {
  es <- makeParentEs()
  es <- createSubset(es, "y", rows = 1:2, cols = 1:3, parentAssay = "s/counts")
  suppressMessages(
    es <- setSubsetAssay(es, "y", assay(es, "y") * 5, "counts", unlink = TRUE)
  )
  assayNames(es) <- c("raw", "lc")
  es
}

test_that("A new subset can have a qualified parent's assay name (#153)", {
  # t is made from "s/scaled", which s stores itself
  es <- expectNameAccepted(makeParentEs(), "scaled", "counts")
  seen <- subsetViews(es, c("t", "scaled"))
  suppressMessages(es <- removeSubset(es, "s", dependents = "keep"))
  expect_equal(subsetParent(es, "t"), list("scaled"))
  expect_equal(subsetViews(es, c("t", "scaled"))$t["scaled"],
               seen$t["scaled"])
  expect_equal(assay(es, "scaled"), seen$scaled$counts)
  # y holds its own copy of "s/counts"
  held <- makeQualifiedHeldEs()
  expect_equal(subsetParent(held, "y"), list("s/counts", "s", "raw"))
  expectNameAccepted(held, "counts", "lc")
})

test_that("A kept subset's own assay held as a qualified parent (#153)", {
  # t, made from "s/scaled", holds it once s drops scaled
  es <- makeParentEs()
  seen <- assay(es, "t")
  value <- getSubsetExperiment(es, "s")
  assays(value) <- assays(value)["counts"]
  suppressMessages(
    es <- setSubsetExperiment(es, "s", value, dependents = "keep")
  )
  expect_equal(subsetParent(es, "t"), list("s/scaled", "s", "counts"))
  es <- expectNameAccepted(es, "scaled", "counts")
  suppressMessages(es <- removeSubset(es, "s", dependents = "keep"))
  expect_equal(subsetParent(es, "t"), list("scaled"))
  expect_equal(assay(es, "t"), seen)
})

test_that("A combined object can have a qualified parent's assay (#153)", {
  kept <- makeQualifiedHeldEs()
  m <- assay(kept, "lc")
  colnames(m) <- paste0("d", seq_len(ncol(m)))
  other <- ExperimentSubset(SingleCellExperiment(list(raw = m, lc = m)))
  other <- createSubset(other, "counts", rows = 1:2, cols = 1:2,
                        parentAssay = "lc")
  for (combined in list(cbind(kept, other), combineCols(other, kept))) {
    expect_equal(assay(combined, "y"), assay(kept, "y"))
    expect_equal(subsetParent(combined, "y"), list("s/counts", "s", "raw"))
    # combineCols() returns a DelayedMatrix
    expect_equal(as.matrix(assay(combined, "counts")),
                 as.matrix(assay(other, "counts")))
  }
})

test_that("A held parent stays the subset's own up its chain (#153)", {
  # y is made from "r/counts", r from q, q from counts
  es <- makeParentEs()
  es <- createSubset(es, "q", rows = 1:4, cols = 1:8, parentAssay = "counts")
  es <- createSubset(es, "r", rows = 1:3, cols = 2:7, parentAssay = "q")
  es <- createSubset(es, "y", rows = 1:2, cols = 1:3, parentAssay = "r/counts")
  own <- assay(es, "y") * 5
  suppressMessages(
    es <- setSubsetAssay(es, "y", own, "counts", unlink = TRUE)
  )
  assayNames(es) <- c("raw", "lc")
  es <- createSubset(es, "counts", rows = 3:4, cols = 5:6, parentAssay = "lc")
  new <- assay(es, "counts")
  for (removed in c("r", "q")) {
    suppressMessages(es <- removeSubset(es, removed, dependents = "keep"))
    expect_equal(assay(es, "y"), own, info = removed)
    expect_equal(assay(es, "counts"), new, info = removed)
  }
  expect_equal(subsetParent(es, "y"), list("counts"))
})

# makeParentEs() with a subset scaled that exists before t2 is made from
# "s/scaled", t2's sibling t, and a subset made from t2, once s is removed
# with dependents = "keep"; scaled is made from scaledFrom
makeSharedNameEs <- function(scaledFrom = "counts") {
  es <- makeParentEs()
  if (scaledFrom != "t")
    es <- removeSubset(es, "t")
  es <- createSubset(es, "scaled", rows = 1:2, cols = 2:3,
                     parentAssay = scaledFrom)
  es <- createSubset(es, "t2", rows = 1:2, cols = 1:3,
                     parentAssay = "s/scaled")
  if (scaledFrom != "t")
    es <- createSubset(es, "t", rows = 2:3, cols = 2:4,
                       parentAssay = "s/scaled")
  createSubset(es, "below", rows = 2, cols = 2:3, parentAssay = "t2")
}

test_that("A subset is kept when a subset has its parent's name (#153)", {
  # with scaled made from t, a walk that took t's parent for the subset
  # scaled would never end
  for (from in c("counts", "t")) {
    es <- makeSharedNameEs(from)
    names <- c("scaled", "t2", "t", "below")
    seen <- lapply(names, function(name) assay(es, name))
    expect_message(es <- removeSubset(es, "s", dependents = "keep"),
                   "Subset 't2' now stores its own assay", fixed = TRUE) |>
      suppressMessages()
    expect_equal(lapply(names, function(name) assay(es, name)), seen,
                 info = from)
    expect_equal(subsetParent(es, "t2"), list("scaled"), info = from)
    expect_equal(subsetParent(es, "t"), list("scaled"), info = from)
    expect_equal(subsetParent(es, "below"), list("t2", "scaled"), info = from)
    expect_equal(subsetParent(es, "scaled")[[1]], from, info = from)
    expect_true(validObject(es))
  }
})

test_that("An assay called like its parent subset isn't its parent (#153)", {
  # z, made from subset s, stores its own counts and an assay called s
  es <- createSubset(makeParentEs(), "z", rows = 2:3, cols = 2:4,
                     parentAssay = "s")
  own <- assay(es, "z") * 5
  suppressMessages(
    es <- setSubsetAssay(es, "z", own, "counts", unlink = TRUE)
  )
  es <- setSubsetAssay(es, "z", own * 0, "s")
  suppressMessages(assay(es, "counts", dependents = "keep") <- NULL)
  expect_equal(assay(es, "z"), own)
  expect_equal(subsetParent(es, "z"), list("s", "counts"))
  # z sees s's scaled at its own positions in s
  expect_equal(getSubsetAssay(es, "z", "scaled"),
               getSubsetAssay(es, "s", "scaled")[2:3, 2:4])

  # the subset counts is made from q's kept counts, and z from it, each with
  # its own copy, so z's parent and its primary assay have the same name
  es <- createSubset(makeParentEs(), "q", rows = 1:4, cols = 1:9,
                     parentAssay = "counts")
  suppressMessages(assay(es, "counts", dependents = "keep") <- NULL)
  es <- createSubset(es, "counts", rows = 2:4, cols = 3:8, parentAssay = "q")
  suppressMessages(
    es <- setSubsetAssay(es, "counts", assay(es, "counts") * 3, "counts",
                         unlink = TRUE)
  )
  es <- createSubset(es, "z", rows = 2:3, cols = 2:4, parentAssay = "counts")
  own <- assay(es, "z") * 5
  suppressMessages(
    es <- setSubsetAssay(es, "z", own, "counts", unlink = TRUE)
  )
  # the subset counts drops its copy, and reads q's again
  value <- getSubsetExperiment(es, "counts")
  assays(value) <- assays(value)["logcounts"]
  es <- setSubsetExperiment(es, "counts", value)
  expect_equal(assay(es, "counts"), assay(es, "q")[2:4, 3:8])
  expect_equal(assay(es, "z"), own)
  expect_equal(subsetParent(es, "z"), list("counts", "q", "counts"))
  expect_equal(getSubsetAssay(es, "z", "logcounts"),
               getSubsetAssay(es, "counts", "logcounts")[2:3, 2:4])
})

test_that("A held copy isn't recorded under a main assay's name (#153)", {
  # z, made from subset s, stores its own counts; "s/counts" is a main assay
  es <- createSubset(makeParentEs(), "z", rows = 2:3, cols = 2:4,
                     parentAssay = "s")
  own <- assay(es, "z") * 5
  suppressMessages(
    es <- setSubsetAssay(es, "z", own, "counts", unlink = TRUE)
  )
  assays(es) <- c(as.list(assays(es)),
                  list("s/counts" = assay(es, "counts") * 100))
  linked <- getSubsetAssay(es, "z", "logcounts")
  suppressMessages(assay(es, "counts", dependents = "keep") <- NULL)
  expect_equal(assay(es, "z"), own)
  expect_equal(getSubsetAssay(es, "z", "logcounts"), linked)
  expect_equal(subsetParent(es, "z"), list("s", "counts"))
})

test_that("A shared parent name survives later changes (#153)", {
  es <- suppressMessages(removeSubset(makeSharedNameEs(), "s",
                                      dependents = "keep"))
  names <- c("scaled", "t2", "t", "below")
  views <- function(x) lapply(names, function(name) assay(x, name))
  seen <- views(es)
  expect_equal(views(updateObject(es)), seen)
  renamed <- es
  assayNames(renamed) <- c("raw", "lc")
  expect_equal(views(renamed), seen)
  expect_equal(subsetParent(renamed, "scaled"), list("raw"))
  expect_equal(subsetParent(renamed, "t2"), list("scaled"))
  # columns c3 to c10 of the main object hold every column but t2's first
  cut <- es[, 3:10]
  expect_equal(assay(cut, "t2"), assay(es, "t2")[, 2:3])
  expect_equal(assay(cut, "t"), assay(es, "t")[, subsetColnames(cut, "t")])
  expect_equal(assay(cut, "scaled"),
               assay(es, "scaled")[, subsetColnames(cut, "scaled"),
                                   drop = FALSE])
  # and in reverse row order, without the main g1
  flipped <- es[4:2, ]
  for (name in names)
    expect_equal(assay(flipped, name),
                 assay(es, name)[subsetRownames(flipped, name), ,
                                 drop = FALSE], info = name)
  other <- es
  colnames(other) <- paste0("d", seq_len(ncol(other)))
  for (name in subsetNames(other))
    other <- removeSubset(other, name, dependents = "keep") |>
      suppressMessages()
  for (combined in list(cbind(es, other), cbind(other, es)))
    expect_equal(views(combined), seen)
  # removing t2 keeps the subset made from it, now holding scaled itself
  removed <- suppressMessages(removeSubset(es, "t2", dependents = "keep"))
  expect_equal(subsetParent(removed, "below"), list("scaled"))
  expect_equal(assay(removed, "below"), assay(es, "below"))
  # removing the subset scaled removes nothing else
  expect_equal(subsetNames(removeSubset(es, "scaled")),
               setdiff(subsetNames(es), "scaled"))
})

test_that("Kept siblings keep their altExps beside a shared name (#153)", {
  es <- makeAdtEs()
  suppressMessages(
    es <- setSubsetAssay(es, "clean", assay(es, "clean") * 2, "scaled")
  )
  for (name in c("a", "b"))
    es <- createSubset(es, name, rows = 1:4, cols = 1:5,
                       parentAssay = "clean/scaled")
  es <- createSubset(es, "scaled", rows = 1:2, cols = 1:2, parentAssay = "b")
  adt <- lapply(c("a", "b", "scaled"), function(name) {
    assay(altExp(es, "ADT", subsetName = name), "clr")
  })
  seen <- lapply(c("a", "b", "scaled"), function(name) assay(es, name))
  suppressMessages(es <- removeSubset(es, "clean", dependents = "keep"))
  expect_equal(lapply(c("a", "b", "scaled"), function(name) assay(es, name)),
               seen)
  expect_equal(lapply(c("a", "b", "scaled"), function(name) {
    assay(altExp(es, "ADT", subsetName = name), "clr")
  }), adt)
})

test_that("Subsets below an altExp subset can share a name (#150)", {
  # c's parent names an assay of ADT, never a subset
  es <- makeAdtEs()
  es <- createSubset(es, "adt", rows = 1:3, cols = 1:10, altExp = "ADT")
  es <- setSubsetAssay(es, "adt", assay(es, "adt") * 2, "x2")
  es <- createSubset(es, "c", rows = 1:2, cols = 1:4, parentAssay = "adt/x2")
  seen <- assay(es, "c")
  es <- createSubset(es, "x2", rows = 1:2, cols = 1:2, parentAssay = "counts")
  suppressMessages(es <- removeSubset(es, "adt", dependents = "keep"))
  expect_equal(subsetParent(es, "c")[[1]], "ADT/x2")
  expect_equal(assay(es, "c"), seen)
})

test_that("Objects saved before the ownsParent slot take the name too (#153)", {
  old <- readRDS(test_path("fixtures", "es-1.25.3.rds"))
  for (es in list(old, updateObject(old))) {
    es <- expectNameAccepted(es, "counts", "logcounts")
    expect_equal(subsetParent(es, "s"), list("counts"))
  }
})

# An object with the main assays counts and "raw/v2", and subsets t, made
# from "raw/v2", and tt, made from t
makeSlashEs <- function() {
  m <- matrix(as.numeric(1:40), nrow = 4,
              dimnames = list(paste0("g", 1:4), paste0("c", 1:10)))
  es <- ExperimentSubset(list(counts = m, "raw/v2" = m * 2))
  es <- createSubset(es, "t", rows = 1:3, cols = 2:7, parentAssay = "raw/v2")
  createSubset(es, "tt", rows = 2:3, cols = 2:4, parentAssay = "t")
}

test_that("A subset of a main assay named with a \"/\" is kept (#153)", {
  es <- makeSlashEs()
  seen <- lapply(c("t", "tt"), function(name) assay(es, name))
  suppressMessages(assay(es, "raw/v2", dependents = "keep") <- NULL)
  # a subset raw, or v2, doesn't take the parent's place
  es <- createSubset(es, "raw", rows = 1:2, cols = 5:6)
  es <- createSubset(es, "v2", rows = 1:2, cols = 5:6)
  expect_equal(lapply(c("t", "tt"), function(name) assay(es, name)), seen)
  expect_equal(subsetParent(es, "t"), list("raw/v2"))
  expect_equal(subsetParent(es, "tt"), list("t", "raw/v2"))
  # nor when t's parent is recorded as in objects without the slot
  old <- setOwnsParent(es, "t", NA)
  expect_equal(assay(old, "t"), seen[[1]])
  # another assay called v2 being renamed doesn't touch t
  assay(es, "v3") <- assay(es, "counts")
  assayNames(es)[assayNames(es) == "v3"] <- "v4"
  expect_equal(assay(es, "t"), seen[[1]])
  suppressMessages(es <- removeSubset(es, "t", dependents = "keep"))
  expect_equal(assay(es, "tt"), seen[[2]])
  expect_equal(subsetParent(es, "tt"), list("raw/v2"))
})

test_that("A kept assay with a \"/\" can be stored back (#153)", {
  es <- makeSlashEs()
  suppressMessages(assay(es, "raw/v2", dependents = "keep") <- NULL)
  value <- getSubsetExperiment(es, "t")
  expect_equal(subsetViews(setSubsetExperiment(es, "t", value)),
               subsetViews(es))
  # t stores it already, so it can be replaced, unlike a new such name
  changed <- assay(es, "t") + 1
  es <- setSubsetAssay(es, "t", changed, "raw/v2")
  expect_equal(assay(es, "t"), changed)
  expect_error(setSubsetAssay(es, "t", changed, "raw/v3"),
               "can't contain '/'", fixed = TRUE)
})

test_that("A parentAssay with a name of its own works (#153)", {
  es <- makeParentEs()
  es <- createSubset(es, "x", rows = 1:2, cols = 1:3,
                     parentAssay = c(from = "s"))
  es <- createSubset(es, "y", rows = 1:2, cols = 1:3,
                     parentAssay = c(from = "s/scaled"))
  seen <- lapply(c("x", "y"), function(name) assay(es, name))
  renamed <- es
  assayNames(renamed) <- c("raw", "lc")
  expect_equal(lapply(c("x", "y"), function(name) assay(renamed, name)), seen)
  suppressMessages(es <- removeSubset(es, "s", dependents = "keep"))
  expect_equal(lapply(c("x", "y"), function(name) assay(es, name)), seen)
})

test_that("Subsets follow a main assay renamed to have a \"/\" (#153)", {
  es <- makeParentEs()
  es <- createSubset(es, "x", rows = 1:2, cols = 1:3, parentAssay = "s/counts")
  seen <- lapply(c("s", "x", "u"), function(name) assay(es, name))
  assayNames(es) <- c("raw/v2", "logcounts")
  expect_equal(lapply(c("s", "x", "u"), function(name) assay(es, name)), seen)
  expect_equal(subsetParent(es, "x"), list("s/raw/v2", "s", "raw/v2"))
  # and back, with a subset raw, which "raw/v2" doesn't name an assay of
  es <- createSubset(es, "raw", rows = 1:2, cols = 1:2,
                     parentAssay = "logcounts")
  assayNames(es) <- c("counts", "logcounts")
  expect_equal(lapply(c("s", "x", "u"), function(name) assay(es, name)), seen)
  expect_equal(subsetParent(es, "x"), list("s/counts", "s", "counts"))
})

test_that("An assay with a \"/\" can be named as seen in a subset (#153)", {
  es <- makeSlashEs()
  es <- createSubset(es, "s", rows = 1:3, cols = 1:6)
  linked <- assay(es, "raw/v2")[1:3, 1:6]
  expect_equal(assay(es, "s/raw/v2"), linked)
  expect_equal(assay(es, "s", subsetAssayName = "raw/v2"), linked)
  es <- createSubset(es, "x", rows = 1:2, cols = 2:3, parentAssay = "s/raw/v2")
  expect_equal(assay(es, "x"), linked[1:2, 2:3])
  expect_equal(subsetParent(es, "x"), list("s/raw/v2", "s", "counts"))
  # a subset raw doesn't change what "s/raw/v2" or "raw/v2" names
  es <- createSubset(es, "raw", rows = 2:3, cols = 5:6)
  expect_equal(assay(es, "s/raw/v2"), linked)
  expect_equal(assay(es, "x"), linked[1:2, 2:3])
  expect_equal(assay(es, "raw/v2"), assay(es, "counts") * 2)
  # storing under such a name is still refused
  expect_error(assay(es, "s/raw/v2") <- linked, "can't contain '/'",
               fixed = TRUE)
})

test_that("A subset can be made from an altExp's assay with a \"/\" (#153)", {
  sce <- makeAdtEs()
  adt <- altExp(sce, "ADT")
  assay(adt, "raw/v2") <- assay(adt, "counts") * 3
  altExp(sce, "ADT") <- adt
  es <- createSubset(sce, "a", rows = 1:3, cols = 2:5, altExp = "ADT",
                     parentAssay = "raw/v2")
  want <- assay(adt, "raw/v2")[1:3, 2:5]
  expect_equal(assay(es, "a"), want)
  expect_equal(subsetParent(es, "a"), list("ADT/raw/v2"))
  # a subset raw would be taken for the one a was made from
  expect_error(createSubset(es, "raw", rows = 1:2, cols = 1:2),
               paste0("'subsetName' must differ from 'raw': subset 'a' was ",
                      "made from 'raw/v2', and would be read as made from ",
                      "the new subset."),
               fixed = TRUE)
  # once a holds its own copy, it isn't
  assay(adt, "raw/v2") <- NULL
  suppressMessages(altExp(es, "ADT", dependents = "keep") <- adt)
  es <- createSubset(es, "raw", rows = 1:2, cols = 1:2)
  expect_equal(assay(es, "a"), want)
})

test_that("An altExp's assay with a \"/\" isn't kept as a subset's (#153)", {
  # a is made from clean's view of ADT's "raw/v2", which ADT still has once
  # clean is removed, so a has no copy, and "raw/v2" would name subset raw's
  es <- makeAdtEs(cleanClr = FALSE)
  adt <- altExp(es, "ADT")
  assay(adt, "raw/v2") <- assay(adt, "counts") * 3
  altExp(es, "ADT") <- adt
  es <- createSubset(es, "a", rows = 1:3, cols = 2:5, altExp = "ADT",
                     parentAssay = "clean/raw/v2")
  want <- assay(es, "a")
  expect_equal(want, assay(adt, "raw/v2")[1:3, 4:7])
  shared <- createSubset(es, "raw", rows = 1:2, cols = 1:2)
  expect_error(removeSubset(shared, "clean", dependents = "keep"),
               "Subset 'a' can't be kept: it would be made from 'raw'",
               fixed = TRUE)
  es <- removeSubset(es, "clean", dependents = "keep")
  expect_equal(assay(es, "a"), want)
})

test_that("An altExp's \"raw/v2\" isn't read through a subset raw (#153)", {
  es <- makeAdtEs()
  adt <- altExp(es, "ADT")
  assays(adt) <- list("raw/v2" = assay(adt, "counts") * 3,
                      v2 = assay(adt, "counts") * 1000)
  altExp(es, "ADT") <- adt
  msg <- paste0("'raw/v2' of altExp 'ADT' can't be 'parentAssay': it would ",
                "be read as assay 'v2' of subset 'raw'. Rename that assay, ",
                "or use another name for the subset.")
  # the new subset itself, which would be its own parent
  expect_error(createSubset(es, "raw", rows = 1:2, cols = 1:2, altExp = "ADT",
                            parentAssay = "raw/v2"), msg, fixed = TRUE)
  # one that exists, with the default parent
  es <- createSubset(es, "raw", rows = 1:3, cols = 4:9)
  expect_error(createSubset(es, "a", rows = 1:2, cols = 1:2, altExp = "ADT"),
               msg, fixed = TRUE)
  # another assay is fine
  a <- createSubset(es, "a", rows = 1:2, cols = 1:2, altExp = "ADT",
                    parentAssay = "v2")
  expect_equal(assay(a, "a"), assay(adt, "v2")[1:2, 1:2])
})

test_that("A subset can't be kept made from a main assay's name (#153)", {
  # t, made from "s/scaled", would be made from "q/scaled" without s
  es <- makeParentEs()
  assays(es) <- c(as.list(assays(es)),
                  list("q/scaled" = assay(es, "counts") * 100))
  es <- createSubset(es, "q", rows = 2:4, cols = 3:9)
  es <- createSubset(es, "s2", rows = 1:3, cols = 2:6, parentAssay = "q")
  es <- setSubsetAssay(es, "s2", assay(es, "s2") * 2, "scaled")
  es <- createSubset(es, "t2", rows = 1:2, cols = 1:3,
                     parentAssay = "s2/scaled")
  expect_error(removeSubset(es, "s2", dependents = "keep"),
               paste0("Subset 't2' can't be kept: it would be made from ",
                      "'q/scaled', which is a main assay. Rename that assay ",
                      "first, or use dependents = \"remove\"."),
               fixed = TRUE)
})

# makeParentEs() without its main counts and without a copy of it in s, as
# a version before dependents could leave it: s and u can't be read
makeGoneParentEs <- function() {
  es <- setParent(makeParentEs(), "s", "gone")
  removeSubset(es, "t")
}

test_that("A subset can't take the place of a parent that is gone (#153)", {
  es <- makeGoneParentEs()
  expect_error(assay(es, "s"), "'gone' is not an assay of subset 's'.",
               fixed = TRUE)
  expect_error(createSubset(es, "gone", rows = 2:4, cols = 3:9),
               paste0("'subsetName' must differ from 'gone': subset 's' was ",
                      "made from 'gone', which 'x' no longer has, and would ",
                      "be read as made from the new subset."),
               fixed = TRUE)
  # nor "raw" that of "raw/v2"
  expect_error(createSubset(setParent(es, "s", "raw/v2"), "raw", rows = 1:2,
                            cols = 1:2),
               "'subsetName' must differ from 'raw'", fixed = TRUE)
  # nor one recorded with a name of its own
  expect_error(createSubset(setParent(es, "s", c(from = "gone")), "gone",
                            rows = 1:2, cols = 1:2),
               "'subsetName' must differ from 'gone': subset 's' was",
               fixed = TRUE)
  # the name is free once s is removed
  freed <- removeSubset(es, c("s", "u"))
  freed <- createSubset(freed, "gone", rows = 2:4, cols = 3:9)
  expect_equal(subsetParent(freed, "gone"), list("counts"))
  # s can be read again once the main assay is back
  assay(es, "gone") <- assay(es, "counts")
  expect_equal(assay(es, "s"), assay(es, "counts")[1:3, 2:7])
})

test_that("Combining can't take the place of a parent that is gone (#153)", {
  es <- makeGoneParentEs()
  m <- assay(es, "counts")
  colnames(m) <- paste0("d", seq_len(ncol(m)))
  other <- ExperimentSubset(
    SingleCellExperiment(list(counts = m, logcounts = m))
  )
  other <- createSubset(other, "gone", rows = 1:2, cols = 1:2)
  msg <- paste0("'gone' is a subset in one object, and in another subset 's' ",
                "was made from 'gone', which that object no longer has, and ",
                "would be read as made from it. Create the subset under a ",
                "different name before combining.")
  expect_error(cbind(es, other), msg, fixed = TRUE)
  expect_error(combineCols(other, es), msg, fixed = TRUE)
  colnames(m) <- colnames(es)
  rownames(m) <- paste0("h", seq_len(nrow(m)))
  below <- ExperimentSubset(
    SingleCellExperiment(list(counts = m, logcounts = m))
  )
  below <- createSubset(below, "gone", rows = 1:2, cols = 1:2)
  expect_error(rbind(below, es), msg, fixed = TRUE)
  expect_error(combineRows(es, below), msg, fixed = TRUE)
})

test_that("A subset with no data can't be kept under a subset's name (#153)", {
  # c was made from "s/gone", which neither has any more
  es <- createSubset(makeParentEs(), "c", rows = 1:2, cols = 1:2,
                     parentAssay = "s/scaled")
  es <- setParent(es, "c", "s/gone")
  es <- createSubset(es, "gone", rows = 1:2, cols = 1:2)
  before <- es
  expect_error(removeSubset(es, "s", dependents = "keep"),
               paste0("Subset 'c' can't be kept: it would be made from ",
                      "'gone', which is a subset. Remove subset 'gone' ",
                      "first, or use dependents = \"remove\"."),
               fixed = TRUE)
  expect_identical(es, before)
})

test_that(".missingParent() gives the name a parent lacks (#148)", {
  missingParent <- ExperimentSubset:::.missingParent
  es <- makeParentEs()
  # parents that resolve: a main assay, "subset/assay" and a subset
  for (name in subsetNames(es))
    expect_null(missingParent(es, name), info = name)
  expect_equal(missingParent(setParent(es, "s", "gone"), "s"), "gone")
  expect_equal(missingParent(setParent(es, "s", "raw/v2"), "s"), "raw")
  # a parent the subset holds itself
  suppressMessages(assay(es, "counts", dependents = "keep") <- NULL)
  expect_null(missingParent(es, "s"))
  # a bare parent of a subset made from an altExp names the altExp's assay
  adt <- createSubset(makeAdtEs(), "a", rows = 1:3, cols = 1:4,
                      altExp = "ADT")
  expect_null(missingParent(adt, "a"))
})

# Linked rowData and colData (#50) -----------------------------------------

# 6 genes and 10 cells, with subsets three deep, "clean", "tcells" and
# "cd8", each picking its parent's rows and columns in another order.
# "clean" stores a column of its own in rowData and colData, and so does
# "cd8". The main object's cells are 2, 7, 3, 9 in "tcells" and 3, 2, 7 in
# "cd8"; its genes are 6, 3, 5 in "tcells" and 5, 6 in "cd8". cells and
# genes number the names, and suffix ends the subset names, for a second
# object to combine with
makeLinkedEs <- function(named = TRUE, cells = 1:10, genes = 1:6,
                         suffix = "") {
  counts <- matrix(as.numeric(1:60), nrow = 6)
  if (named)
    dimnames(counts) <- list(paste0("gene", genes), paste0("cell", cells))
  es <- ExperimentSubset(list(counts = counts))
  es$batch <- rep(c("A", "B"), 5)
  es$size <- as.numeric(1:10)
  rowData(es)$symbol <- LETTERS[1:6]
  clean <- paste0("clean", suffix)
  tcells <- paste0("tcells", suffix)
  cd8 <- paste0("cd8", suffix)
  es <- createSubset(es, clean, rows = c(5, 3, 1, 6),
                     cols = c(9, 7, 5, 3, 1, 2), parentAssay = "counts")
  colData(es, subsetName = clean)$cluster <- 1:6
  rowData(es, subsetName = clean)$rank <- c(10, 20, 30, 40)
  es <- createSubset(es, tcells, rows = c(4, 2, 1), cols = c(6, 2, 4, 1),
                     parentAssay = clean)
  es <- createSubset(es, cd8, rows = c(3, 1), cols = c(3, 1, 2),
                     parentAssay = tcells)
  colData(es, subsetName = cd8)$score <- c(0.3, 0.1, 0.2)
  rowData(es, subsetName = cd8)$marker <- c(TRUE, FALSE)
  es
}

# The object a subset stores, to tell its own columns from linked ones
storedObject <- function(es, subsetName) {
  ExperimentSubset:::.internalAssay(ExperimentSubset:::.subsets(es)[[
    subsetName
  ]])
}
storedCols <- function(es, subsetName) {
  colnames(colData(storedObject(es, subsetName)))
}
storedRows <- function(es, subsetName) {
  colnames(rowData(storedObject(es, subsetName)))
}

# es with a colData column stored in a subset as versions before #50 did,
# whatever the subset sees under that name
storeSavedColumn <- function(es, subsetName, name, value) {
  subsets <- ExperimentSubset:::.subsets(es)
  internal <- ExperimentSubset:::.internalAssay(subsets[[subsetName]])
  colData(internal)[[name]] <- value
  subsets[[subsetName]] <- ExperimentSubset:::.copySubset(
    subsets[[subsetName]], internalAssay = internal
  )
  ExperimentSubset:::`.subsets<-`(es, subsets)
}

# The three ways to store a subset's colData or rowData
storeColData <- list(
  colData = function(es, subsetName, value, unlink = FALSE) {
    colData(es, subsetName = subsetName, unlink = unlink) <- value
    es
  },
  subsetColData = function(es, subsetName, value, unlink = FALSE) {
    subsetColData(es, subsetName, unlink = unlink) <- value
    es
  },
  setSubsetExperiment = function(es, subsetName, value, unlink = FALSE) {
    sub <- getSubsetExperiment(es, subsetName)
    colData(sub) <- value
    setSubsetExperiment(es, subsetName, sub, unlink = unlink)
  }
)
storeRowData <- list(
  rowData = function(es, subsetName, value, unlink = FALSE) {
    rowData(es, subsetName = subsetName, unlink = unlink) <- value
    es
  },
  subsetRowData = function(es, subsetName, value, unlink = FALSE) {
    subsetRowData(es, subsetName, unlink = unlink) <- value
    es
  },
  setSubsetExperiment = function(es, subsetName, value, unlink = FALSE) {
    sub <- getSubsetExperiment(es, subsetName)
    rowData(sub) <- value
    setSubsetExperiment(es, subsetName, sub, unlink = unlink)
  }
)

test_that("A subset sees every ancestor's columns by default (#50)", {
  es <- makeLinkedEs()
  tcells <- colData(es, subsetName = "tcells")
  expect_equal(colnames(tcells), c("batch", "size", "cluster"))
  expect_equal(tcells$size, c(2, 7, 3, 9))
  expect_equal(tcells$cluster, c(6L, 2L, 4L, 1L))
  expect_equal(rownames(tcells), paste0("cell", c(2, 7, 3, 9)))
  cd8 <- colData(es, subsetName = "cd8")
  expect_equal(colnames(cd8), c("batch", "size", "cluster", "score"))
  expect_equal(cd8$size, c(3, 2, 7))
  expect_equal(cd8$cluster, c(4L, 6L, 2L))
  expect_equal(cd8$score, c(0.3, 0.1, 0.2))

  tcellRows <- rowData(es, subsetName = "tcells")
  expect_equal(colnames(tcellRows), c("symbol", "rank"))
  expect_equal(tcellRows$symbol, c("F", "C", "E"))
  expect_equal(tcellRows$rank, c(40, 20, 10))
  expect_equal(rownames(tcellRows), paste0("gene", c(6, 3, 5)))
  cd8Rows <- rowData(es, subsetName = "cd8")
  expect_equal(colnames(cd8Rows), c("symbol", "rank", "marker"))
  expect_equal(cd8Rows$symbol, c("E", "F"))
  expect_equal(cd8Rows$rank, c(10, 40))
  expect_null(rownames(rowData(es, subsetName = "cd8", use.names = FALSE)))

  # every getter agrees
  expect_identical(subsetColData(es, "cd8"), cd8)
  expect_identical(subsetRowData(es, "cd8"), cd8Rows)
  sub <- getSubsetExperiment(es, "cd8")
  expect_equal(colData(sub), cd8)
  expect_equal(rowData(sub), cd8Rows)

  # nothing is stored twice
  expect_equal(storedCols(es, "tcells"), character(0))
  expect_equal(storedRows(es, "tcells"), character(0))
  expect_equal(storedCols(es, "cd8"), "score")

  # changes above are seen below
  es$size <- es$size * 10
  colData(es, subsetName = "clean")$cluster <- 11:16
  expect_equal(colData(es, subsetName = "cd8")$size, c(30, 20, 70))
  expect_equal(colData(es, subsetName = "cd8")$cluster, c(14L, 16L, 12L))
  es$size <- NULL
  colData(es, subsetName = "clean")$cluster <- NULL
  expect_equal(colnames(colData(es, subsetName = "cd8")),
               c("batch", "score"))
})

test_that("FALSE gives only a subset's own columns (#50)", {
  es <- makeLinkedEs()
  own <- colData(es, subsetName = "cd8", parentColData = FALSE)
  expect_equal(colnames(own), "score")
  expect_equal(rownames(own), paste0("cell", c(3, 2, 7)))
  expect_identical(subsetColData(es, "cd8", parentColData = FALSE), own)
  ownRows <- rowData(es, subsetName = "cd8", parentRowData = FALSE)
  expect_equal(colnames(ownRows), "marker")
  expect_identical(subsetRowData(es, "cd8", parentRowData = FALSE), ownRows)
  sub <- getSubsetExperiment(es, "cd8", parentData = FALSE)
  expect_equal(colnames(colData(sub)), "score")
  expect_equal(colnames(rowData(sub)), "marker")
  # stored back, the linked columns stay linked
  expect_no_message(es <- setSubsetExperiment(es, "cd8", sub))
  expect_equal(colData(es, subsetName = "cd8")$cluster, c(4L, 6L, 2L))

  for (bad in list(NA, NULL, "yes", 1, c(TRUE, FALSE))) {
    info <- deparse(bad)
    colMsg <- "'parentColData' must be TRUE or FALSE."
    rowMsg <- "'parentRowData' must be TRUE or FALSE."
    expect_error(colData(es, subsetName = "cd8", parentColData = bad),
                 colMsg, fixed = TRUE, info = info)
    expect_error(subsetColData(es, "cd8", parentColData = bad),
                 colMsg, fixed = TRUE, info = info)
    expect_error(rowData(es, subsetName = "cd8", parentRowData = bad),
                 rowMsg, fixed = TRUE, info = info)
    expect_error(subsetRowData(es, "cd8", parentRowData = bad),
                 rowMsg, fixed = TRUE, info = info)
    expect_error(getSubsetExperiment(es, "cd8", parentData = bad),
                 "'parentData' must be TRUE or FALSE.", fixed = TRUE,
                 info = info)
  }
})

test_that("A nearer column hides those further up (#50)", {
  es <- makeLinkedEs()
  suppressMessages(
    colData(es, subsetName = "clean", unlink = TRUE)$size <- 101:106
  )
  expect_no_message(tcells <- colData(es, subsetName = "tcells"))
  expect_equal(sum(colnames(tcells) == "size"), 1L)
  expect_equal(tcells$size, c(106L, 102L, 104L, 101L))
  expect_equal(colData(es, subsetName = "cd8")$size, c(104L, 106L, 102L))
  # one added above to a name that a subset stores is hidden there
  es$score <- as.numeric(1:10)
  expect_equal(colData(es, subsetName = "tcells")$score, c(2, 7, 3, 9))
  expect_equal(colData(es, subsetName = "cd8")$score, c(0.3, 0.1, 0.2))
  # and so is one renamed to it
  colnames(colData(es))[colnames(colData(es)) == "batch"] <- "cluster"
  expect_equal(colData(es, subsetName = "cd8")$cluster, c(4L, 6L, 2L))
})

test_that("Unchanged linked columns aren't stored (#50)", {
  es <- makeLinkedEs()
  for (way in names(storeColData)) {
    value <- colData(es, subsetName = "tcells")
    for (unlink in list(FALSE, TRUE, "cluster")) {
      expect_no_message(
        out <- storeColData[[way]](es, "tcells", value, unlink)
      )
      expect_equal(storedCols(out, "tcells"), character(0), info = way)
    }
    # a new column is stored, alone
    value$new <- 1:4
    expect_no_message(out <- storeColData[[way]](es, "tcells", value))
    expect_equal(storedCols(out, "tcells"), "new", info = way)
    expect_equal(colData(out, subsetName = "tcells")$new, 1:4, info = way)
    # a linked column missing from the value stays linked
    value$cluster <- NULL
    expect_no_message(out <- storeColData[[way]](es, "tcells", value))
    expect_equal(colData(out, subsetName = "tcells")$cluster,
                 c(6L, 2L, 4L, 1L), info = way)
  }
  for (way in names(storeRowData)) {
    value <- rowData(es, subsetName = "tcells")
    for (unlink in list(FALSE, TRUE, "rank")) {
      expect_no_message(
        out <- storeRowData[[way]](es, "tcells", value, unlink)
      )
      expect_equal(storedRows(out, "tcells"), character(0), info = way)
    }
    value$new <- 1:3
    value$rank <- NULL
    expect_no_message(out <- storeRowData[[way]](es, "tcells", value))
    expect_equal(storedRows(out, "tcells"), "new", info = way)
    expect_equal(rowData(out, subsetName = "tcells")$rank, c(40, 20, 10),
                 info = way)
  }
  # the subset's own columns are replaced without unlink
  colData(es, subsetName = "cd8")$score <- 7:9
  expect_equal(colData(es, subsetName = "cd8")$score, 7:9)
})

test_that("A changed linked colData column needs unlink (#50)", {
  es <- makeLinkedEs()
  clusterMsg <- paste0(
    "'cluster' in subset 'tcells' is linked to the colData of subset ",
    "'clean'. Set unlink = TRUE or unlink = \"cluster\" to store a ",
    "separate 'cluster' computed on the cells of 'tcells'."
  )
  bothMsg <- paste0(
    "'size' in subset 'tcells' is linked to the colData of the main object ",
    "and 'cluster' to the colData of subset 'clean'. Set unlink = TRUE or ",
    "unlink = c(\"size\", \"cluster\") to store separate 'size' and ",
    "'cluster' computed on the cells of 'tcells'."
  )
  for (way in names(storeColData)) {
    store <- storeColData[[way]]
    value <- colData(es, subsetName = "tcells")
    value$cluster <- 21:24
    expect_error(store(es, "tcells", value), clusterMsg, fixed = TRUE)
    expect_error(store(es, "tcells", value, unlink = "size"),
                 "unlink = c(\"size\", \"cluster\")", fixed = TRUE)
    for (unlink in list(TRUE, "cluster")) {
      messages <- capture_messages(
        out <- store(es, "tcells", value, unlink = unlink)
      )
      expect_equal(messages, paste0(
        "Subset 'tcells' now stores its own 'cluster', unlinked from the ",
        "colData of subset 'clean'.\n"
      ), info = way)
      expect_equal(storedCols(out, "tcells"), "cluster", info = way)
      expect_equal(colData(out, subsetName = "tcells")$cluster, 21:24)
      # clean keeps its own, and the subset below sees the new one
      expect_equal(colData(out, subsetName = "clean")$cluster, 1:6)
      expect_equal(colData(out, subsetName = "cd8")$cluster,
                   c(23L, 21L, 22L))
    }
    value$size <- value$size + 1
    expect_error(store(es, "tcells", value), bothMsg, fixed = TRUE)
  }

  # added to with $<-, as users do
  expect_error(colData(es, subsetName = "tcells")$cluster <- 1:4,
               clusterMsg, fixed = TRUE)
  suppressMessages(
    colData(es, subsetName = "tcells", unlink = TRUE)$cluster <- 21:24
  )
  expect_equal(colData(es, subsetName = "tcells")$cluster, 21:24)
  # now the subset's own, so unlink isn't needed again
  expect_no_message(colData(es, subsetName = "tcells")$cluster <- 31:34)
  expect_equal(colData(es, subsetName = "tcells")$cluster, 31:34)
  # removing it links clean's again
  colData(es, subsetName = "tcells")$cluster <- NULL
  expect_equal(colData(es, subsetName = "tcells")$cluster,
               c(6L, 2L, 4L, 1L))
  # removing a linked one does nothing, and so does NULL for all of them
  expect_no_message(colData(es, subsetName = "tcells")$cluster <- NULL)
  expect_no_message(colData(es, subsetName = "tcells") <- NULL)
  expect_equal(colData(es, subsetName = "tcells")$cluster,
               c(6L, 2L, 4L, 1L))
})

test_that("A changed linked rowData column needs unlink (#50)", {
  es <- makeLinkedEs()
  for (way in names(storeRowData)) {
    store <- storeRowData[[way]]
    value <- rowData(es, subsetName = "tcells")
    value$rank <- c(1, 2, 3)
    expect_error(store(es, "tcells", value), paste0(
      "'rank' in subset 'tcells' is linked to the rowData of subset ",
      "'clean'. Set unlink = TRUE or unlink = \"rank\" to store a separate ",
      "'rank' computed on the cells of 'tcells'."
    ), fixed = TRUE)
    for (unlink in list(TRUE, "rank")) {
      messages <- capture_messages(
        out <- store(es, "tcells", value, unlink = unlink)
      )
      expect_equal(messages, paste0(
        "Subset 'tcells' now stores its own 'rank', unlinked from the ",
        "rowData of subset 'clean'.\n"
      ), info = way)
      expect_equal(storedRows(out, "tcells"), "rank", info = way)
      expect_equal(rowData(out, subsetName = "tcells")$rank, c(1, 2, 3))
      expect_equal(rowData(out, subsetName = "cd8")$rank, c(3, 1))
      expect_equal(rowData(out, subsetName = "clean")$rank,
                   c(10, 20, 30, 40))
    }
  }
  expect_error(
    rowData(es, subsetName = "tcells")$symbol <- letters[1:3],
    "'symbol' in subset 'tcells' is linked to the rowData of the main object.",
    fixed = TRUE
  )
  suppressMessages(
    rowData(es, subsetName = "tcells", unlink = TRUE)$rank <- c(1, 2, 3)
  )
  rowData(es, subsetName = "tcells")$rank <- NULL
  expect_equal(rowData(es, subsetName = "tcells")$rank, c(40, 20, 10))
})

test_that("unlink of the colData and rowData setters is checked (#50)", {
  es <- makeLinkedEs()
  own <- DataFrame(new = 1:4)
  ownRows <- DataFrame(new = 1:3)
  needsSubset <- "'unlink' only applies when storing in a subset."
  expect_error(colData(es, unlink = TRUE) <- colData(es), needsSubset,
               fixed = TRUE)
  expect_error(colData(es, unlink = TRUE) <- NULL, needsSubset,
               fixed = TRUE)
  expect_error(rowData(es, unlink = "symbol") <- rowData(es), needsSubset,
               fixed = TRUE)
  # FALSE, the default, is allowed, as for altExp<-
  before <- es
  colData(es, unlink = FALSE) <- colData(es)
  rowData(es, unlink = FALSE) <- rowData(es)
  expect_equal(es, before)
  msg <- "'unlink' must be TRUE, FALSE or a character vector of column names"
  for (bad in list(NA, 1, c(TRUE, FALSE), NA_character_, "")) {
    expect_error(colData(es, subsetName = "tcells", unlink = bad) <- own,
                 msg, fixed = TRUE)
    expect_error(subsetColData(es, "tcells", unlink = bad) <- own,
                 msg, fixed = TRUE)
    expect_error(rowData(es, subsetName = "tcells", unlink = bad) <- ownRows,
                 msg, fixed = TRUE)
    expect_error(subsetRowData(es, "tcells", unlink = bad) <- ownRows,
                 msg, fixed = TRUE)
  }
})

test_that("One error names every changed assay and column (#50)", {
  # "detected" in the assays, rowData and colData, as QC tools name it
  es <- makeLinkedEs()
  assay(es, "detected") <- (assay(es, "counts") > 5) + 0
  es$detected <- 1:10
  rowData(es)$detected <- 1:6
  sub <- getSubsetExperiment(es, "tcells")
  assay(sub, "counts") <- assay(sub, "counts") + 1
  assay(sub, "detected") <- assay(sub, "detected") + 1
  sub$detected <- 11:14
  rowData(sub)$detected <- 11:13
  sub$cluster <- 21:24
  sub$new <- 1:4
  before <- es
  expect_error(es <- setSubsetExperiment(es, "tcells", sub), paste0(
    "'counts' in subset 'tcells' is linked to the main assay 'counts', ",
    "'detected' to the main assay 'detected', 'detected' to the rowData of ",
    "the main object, 'detected' to the colData of the main object and ",
    "'cluster' to the colData of subset 'clean'. Set unlink = TRUE or ",
    "unlink = c(\"counts\", \"detected\", \"cluster\") to store separate ",
    "'counts', 'detected' and 'cluster' computed on the cells of 'tcells'."
  ), fixed = TRUE)
  expect_identical(es, before)
  expect_error(
    setSubsetExperiment(es, "tcells", sub, unlink = c("counts", "detected")),
    "^'cluster' in subset 'tcells' is linked to the colData of subset"
  )
  # a name applies to an assay, a rowData and a colData column alike
  messages <- capture_messages(
    es <- setSubsetExperiment(es, "tcells", sub,
                              unlink = c("counts", "detected", "cluster"))
  )
  expect_equal(messages, paste0(
    "Subset 'tcells' now stores its own '",
    c("counts', unlinked from the main assay 'counts'",
      "detected', unlinked from the main assay 'detected'",
      "detected', unlinked from the rowData of the main object",
      "detected', unlinked from the colData of the main object",
      "cluster', unlinked from the colData of subset 'clean'"), ".\n"
  ))
  expect_equal(storedCols(es, "tcells"), c("detected", "cluster", "new"))
  expect_equal(storedRows(es, "tcells"), "detected")
  expect_equal(colData(es, subsetName = "tcells")$detected, 11:14)
  expect_equal(rowData(es, subsetName = "tcells")$detected, 11:13)
  # one name for two changed columns
  sub <- getSubsetExperiment(es, "clean")
  sub$detected <- 11:16
  rowData(sub)$detected <- 11:14
  expect_error(setSubsetExperiment(es, "clean", sub), paste0(
    "Set unlink = TRUE or unlink = \"detected\" to store separate ",
    "'detected' computed"
  ), fixed = TRUE)
})

# m as a DelayedMatrix, as combineCols() returns assays
makeDelayed <- function(m) {
  parts <- lapply(list(1, -1), function(cols) {
    SummarizedExperiment(list(m = m[, cols, drop = FALSE]))
  })
  out <- assay(combineCols(parts[[1]], parts[[2]], use.names = FALSE), "m")
  stopifnot(methods::is(out, "DelayedMatrix"))
  out
}

test_that("Linked columns of every type are compared by value (#50)", {
  for (named in c(TRUE, FALSE)) {
    es <- makeLinkedEs(named)
    cells <- if (named) colnames(es) else NULL
    main <- colData(es)
    main$ints <- 1:10
    main$text <- letters[1:10]
    main$runs <- S4Vectors::Rle(rep(1:2, each = 5))
    main$pca <- matrix(as.numeric(1:20), nrow = 10,
                       dimnames = list(cells, c("PC1", "PC2")))
    main$plain <- matrix(1:20, nrow = 10)
    main$items <- lapply(1:10, seq_len)
    main$nested <- DataFrame(a = 1:10, b = letters[1:10], row.names = cells)
    main$day <- as.Date("2026-01-01") + 1:10
    main$group <- factor(rep(c("x", "y"), 5))
    colData(es) <- main
    types <- c("ints", "text", "runs", "pca", "plain", "items", "nested",
               "day", "group")
    value <- colData(es, subsetName = "tcells")
    expect_equal(value$pca[, "PC1"], main$pca[c(2, 7, 3, 9), "PC1"])
    expect_equal(value$nested$b, c("b", "g", "c", "i"))
    expect_equal(value$items, lapply(c(2, 7, 3, 9), seq_len))

    # read and written back
    expect_no_message(colData(es, subsetName = "tcells") <- value)
    expect_equal(storedCols(es, "tcells"), character(0))
    # the same values with other names or in another form
    same <- value
    same$ints <- c(p = 2, q = 7, r = 3, s = 9)
    same$text <- c(p = "b", q = "g", r = "c", s = "i")
    same$runs <- as.vector(value$runs)
    same$size <- S4Vectors::Rle(value$size)
    rownames(same$pca) <- paste0("other", 1:4)
    rownames(same$plain) <- paste0("other", 1:4)
    names(same$items) <- paste0("other", 1:4)
    rownames(same$nested) <- paste0("other", 1:4)
    names(same$group) <- paste0("other", 1:4)
    expect_no_message(colData(es, subsetName = "tcells") <- same)
    expect_equal(storedCols(es, "tcells"), character(0))

    # other values, for each type
    changed <- list(
      ints = c(2L, 7L, 3L, NA), text = c("b", "g", "c", "z"),
      runs = S4Vectors::Rle(5:8), pca = value$pca + 1,
      plain = value$plain + 1L, items = as.list(1:4),
      nested = DataFrame(a = 1:4, b = letters[1:4]),
      day = value$day + 1, group = factor(rep("x", 4))
    )
    expect_named(changed, types)
    for (type in types) {
      other <- value
      other[[type]] <- changed[[type]]
      expect_error(colData(es, subsetName = "tcells") <- other,
                   paste0("'", type, "' in subset 'tcells' is linked to"),
                   fixed = TRUE)
      out <- es
      suppressMessages(
        colData(out, subsetName = "tcells", unlink = type) <- other
      )
      expect_equal(storedCols(out, "tcells"), type)
    }
    # a conversion that would otherwise be dropped with no message
    other <- value
    other$text <- factor(value$text)
    expect_error(colData(es, subsetName = "tcells") <- other,
                 "'text' in subset 'tcells' is linked to", fixed = TRUE)
    other <- value
    other$group <- as.character(value$group)
    expect_error(colData(es, subsetName = "tcells") <- other,
                 "'group' in subset 'tcells' is linked to", fixed = TRUE)
    for (type in c("character", "logical")) {
      other <- value
      other$plain[] <- 1L
      colData(es)$plain[] <- 1L
      storage.mode(other$plain) <- type
      expect_error(colData(es, subsetName = "tcells") <- other,
                   "'plain' in subset 'tcells' is linked to", fixed = TRUE)
    }
    # NaN and NA differ in a matrix, as in a vector
    colData(es)$pca[2, 1] <- NaN
    other <- colData(es, subsetName = "tcells")
    expect_no_message(colData(es, subsetName = "tcells") <- other)
    other$pca[1, 1] <- NA
    expect_error(colData(es, subsetName = "tcells") <- other,
                 "'pca' in subset 'tcells' is linked to", fixed = TRUE)
    # a sparse matrix
    colData(es)$sparse <- Matrix::Matrix(diag(10), sparse = TRUE)
    other <- colData(es, subsetName = "tcells")
    expect_no_message(colData(es, subsetName = "tcells") <- other)
    other$sparse <- other$sparse > 0
    expect_error(colData(es, subsetName = "tcells") <- other,
                 "'sparse' in subset 'tcells' is linked to", fixed = TRUE)
    # a delayed matrix: integers and doubles of the same value are equal
    colData(es)$delayed <- makeDelayed(matrix(1:20, nrow = 10))
    other <- colData(es, subsetName = "tcells")
    other$delayed <- other$delayed * 1
    expect_type(as.matrix(other$delayed), "double")
    expect_no_message(colData(es, subsetName = "tcells") <- other)
    expect_equal(storedCols(es, "tcells"), character(0))
    other$delayed <- other$delayed + 1
    expect_error(colData(es, subsetName = "tcells") <- other,
                 "'delayed' in subset 'tcells' is linked to", fixed = TRUE)
    # the mark of I() isn't a change
    other <- colData(es, subsetName = "tcells")
    other$text <- structure(other$text, class = "AsIs")
    expect_no_message(colData(es, subsetName = "tcells") <- other)
    expect_equal(storedCols(es, "tcells"), character(0))
    value <- colData(es, subsetName = "tcells")
    # matrix or nested columns under other names are other columns
    other <- value
    colnames(other$pca) <- c("UMAP1", "UMAP2")
    expect_error(colData(es, subsetName = "tcells") <- other,
                 "'pca' in subset 'tcells' is linked to", fixed = TRUE)
  }
})

test_that("Metadata of linked rowData and colData isn't stored (#50)", {
  es <- makeLinkedEs()
  main <- colData(es)
  mcols(main) <- DataFrame(source = c("lab", "QC"))
  metadata(main) <- list(note = "main")
  colData(es) <- main
  value <- colData(es, subsetName = "tcells")
  expect_equal(mcols(value)$source, c("lab", "QC", NA))
  value$new <- 1:4
  mcols(value)$source[1] <- "changed"
  expect_no_message(colData(es, subsetName = "tcells") <- value)
  expect_equal(mcols(colData(es, subsetName = "tcells"))$source,
               c("lab", "QC", NA, NA))
  stored <- colData(storedObject(es, "tcells"))
  expect_equal(colnames(stored), "new")
  # neither the linked columns' metadata nor the main colData's own
  expect_null(mcols(stored))
  expect_equal(metadata(stored), list())
  # nor metadata that is a list
  main <- colData(es)
  mcols(main)$tags <- list("a", c("b", "c"))
  colData(es) <- main
  colData(es, subsetName = "tcells") <- colData(es, subsetName = "tcells")
  expect_null(mcols(colData(storedObject(es, "tcells"))))
  # a subset's own column keeps its metadata, and its colData too
  value <- colData(es, subsetName = "tcells")
  mcols(value)$source[4] <- "tool"
  metadata(value) <- list(note = "tcells")
  colData(es, subsetName = "tcells") <- value
  expect_equal(mcols(colData(es, subsetName = "tcells"))$source,
               c("lab", "QC", NA, "tool"))
  expect_equal(metadata(colData(es, subsetName = "tcells")),
               list(note = "tcells"))
})

test_that("Columns that share a name are compared as a group (#50)", {
  es <- makeLinkedEs()
  colData(es) <- cbind(DataFrame(score = as.numeric(1:10)),
                       DataFrame(score = as.numeric(11:20)))
  value <- colData(es, subsetName = "tcells")
  expect_equal(colnames(value), c("score", "score", "cluster"))
  expect_equal(value[[2]], c(12, 17, 13, 19))
  expect_no_message(colData(es, subsetName = "tcells") <- value)
  expect_equal(storedCols(es, "tcells"), character(0))
  value[[2]] <- value[[2]] + 1
  expect_error(colData(es, subsetName = "tcells") <- value,
               "'score' in subset 'tcells' is linked to", fixed = TRUE)
  suppressMessages(
    colData(es, subsetName = "tcells", unlink = TRUE) <- value
  )
  expect_equal(storedCols(es, "tcells"), c("score", "score"))
  # the subset's own hides both
  expect_equal(colnames(colData(es, subsetName = "cd8")), c("cluster", "score"))
})

test_that("A value read before a change above is compared again (#50)", {
  es <- makeLinkedEs()
  value <- colData(es, subsetName = "tcells")
  es$size <- es$size + 1
  expect_error(colData(es, subsetName = "tcells") <- value,
               "'size' in subset 'tcells' is linked to", fixed = TRUE)
  # stored as new once the column above is gone
  es$size <- NULL
  expect_no_message(colData(es, subsetName = "tcells") <- value)
  expect_equal(storedCols(es, "tcells"), "size")
})

test_that("An altExp subset's rowData links to the altExp's (#50)", {
  es <- makeAdtEs()
  rowData(es)$symbol <- paste0("s", 1:10)
  rowData(es, subsetName = "clean")$rank <- 1:10
  colData(es, subsetName = "clean")$cluster <- 1:12
  # made from the main object's altExp
  es <- createSubset(es, "adt", rows = c(4, 1), cols = c(5, 2),
                     altExp = "ADT")
  rows <- rowData(es, subsetName = "adt")
  expect_equal(colnames(rows), "isotype")
  expect_equal(rows$isotype, c(TRUE, FALSE))
  expect_equal(colnames(colData(es, subsetName = "adt")), "batch")
  expect_error(rowData(es, subsetName = "adt")$isotype <- c(TRUE, TRUE),
               paste0("'isotype' in subset 'adt' is linked to the rowData ",
                      "of the main altExp 'ADT'."), fixed = TRUE)

  # made from clean's view, which stores rowData of its own
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")
  rowData(cleanAdt)$target <- c("cd3", "cd4", "cd8", "none")
  altExp(es, "ADT", subsetName = "clean") <- cleanAdt
  es <- createSubset(es, "proteins", rows = c(4, 2, 1), cols = 6:3,
                     parentAssay = "clean/clr", altExp = "ADT")
  rowData(es, subsetName = "proteins")$panel <- 1:3
  es <- createSubset(es, "few", rows = c(3, 1), cols = 2:1,
                     parentAssay = "proteins")
  rows <- rowData(es, subsetName = "few")
  expect_equal(colnames(rows), c("isotype", "target", "panel"))
  expect_equal(rows$target, c("cd3", "none"))
  expect_equal(rows$panel, c(3L, 1L))
  expect_equal(rownames(rows), c("CD3", "Isotype"))
  # its cells are the main object's, through clean
  cols <- colData(es, subsetName = "few")
  expect_equal(colnames(cols), c("batch", "cluster"))
  expect_equal(cols$cluster, c(5L, 6L))
  expect_equal(cols$batch, es$batch[c(7, 8)])
  expect_error(rowData(es, subsetName = "few")$target <- c("a", "b"),
               paste0("'target' in subset 'few' is linked to the rowData ",
                      "of altExp 'ADT' of subset 'clean'."), fixed = TRUE)
  expect_error(rowData(es, subsetName = "few")$panel <- c(9L, 9L),
               "is linked to the rowData of subset 'proteins'.",
               fixed = TRUE)
  expect_no_message(
    out <- setSubsetExperiment(es, "few", getSubsetExperiment(es, "few"))
  )
  expect_equal(storedRows(out, "few"), character(0))
  expect_equal(storedCols(out, "few"), character(0))
  # kept when clean, which stores that altExp's rowData, is removed
  before <- rowData(es, subsetName = "few")
  beforeCols <- colData(es, subsetName = "few")
  messages <- capture_messages(
    es <- removeSubset(es, "clean", dependents = "keep")
  )
  expect_true(paste0("Subset 'proteins' now stores its own rowData column ",
                     "'target'.\n") %in% messages)
  expect_true(paste0("Subset 'proteins' now stores its own colData column ",
                     "'cluster'.\n") %in% messages)
  expect_equal(storedRows(es, "proteins"), c("target", "panel"))
  expect_equal(storedRows(es, "few"), character(0))
  expect_equal(rowData(es, subsetName = "few"), before)
  expect_equal(colData(es, subsetName = "few"), beforeCols)
})

test_that("A subset's sample_id is always the main object's (#50)", {
  es <- ExperimentSubset(makeImageSpe())
  es$size <- as.numeric(1:6)
  es <- createSubset(es, "s1", cols = 5:2)
  es <- createSubset(es, "s2", cols = c(3, 1), parentAssay = "s1")
  colData(es, subsetName = "s1")$cluster <- 1:4
  expect_equal(colnames(colData(es, subsetName = "s2")),
               c("sample_id", "size", "cluster"))
  # also once the main object's differ from the stored copies
  es$sample_id <- rep(c("B", "A"), each = 3)
  for (parentColData in c(TRUE, FALSE)) {
    s1 <- colData(es, subsetName = "s1", parentColData = parentColData)
    s2 <- colData(es, subsetName = "s2", parentColData = parentColData)
    expect_equal(s1$sample_id, c("A", "A", "B", "B"))
    expect_equal(s2$sample_id, c("B", "A"))
    # written back, with a new column
    s2$new <- 1:2
    expect_no_message(colData(es, subsetName = "s2") <- s2)
    expect_equal(
      colnames(colData(es, subsetName = "s2", parentColData = FALSE)),
      c("sample_id", "new")
    )
    sub <- getSubsetExperiment(es, "s2", parentData = parentColData)
    expect_equal(sub$sample_id, c("B", "A"))
    expect_no_message(es <- setSubsetExperiment(es, "s2", sub))
  }
  # it can't be changed, even with unlink
  before <- es
  msg <- paste0("'sample_id' of subset 's2' is always the main object's, so ",
                "it can't be changed in a subset. Change it with ",
                "colData(x)$sample_id.")
  for (unlink in list(FALSE, TRUE, "sample_id")) {
    expect_error(
      colData(es, subsetName = "s2", unlink = unlink)$sample_id <- "C",
      msg, fixed = TRUE
    )
    sub <- getSubsetExperiment(es, "s2")
    sub$sample_id <- c("C", "D")
    expect_error(setSubsetExperiment(es, "s2", sub, unlink = unlink), msg,
                 fixed = TRUE)
  }
  expect_identical(es, before)
  # NULL removes the other columns
  colData(es, subsetName = "s2") <- NULL
  own <- colData(es, subsetName = "s2", parentColData = FALSE)
  expect_equal(colnames(own), "sample_id")
  expect_equal(own$sample_id, c("B", "A"))
  # kept subsets go on reading the main object's
  suppressMessages(es <- removeSubset(es, "s1", dependents = "keep"))
  expect_equal(colData(es, subsetName = "s2")$sample_id, c("B", "A"))
  expect_equal(colData(es, subsetName = "s2")$cluster, c(3L, 1L))

  # a subset made from an altExp has the altExp's, or none
  adt <- makeAdtSpatial()
  adt <- createSubset(adt, "spots", cols = 5:2)
  adt <- createSubset(adt, "adt", rows = 1:2, cols = 1:2,
                      parentAssay = "spots", altExp = "ADT")
  expect_false("sample_id" %in% colnames(colData(adt, subsetName = "adt")))
  spe <- makeAdtSpatial(adt = "spe")
  spe <- createSubset(spe, "spots", cols = 5:2)
  spe <- createSubset(spe, "adt", rows = 1:2, cols = 1:2,
                      parentAssay = "spots", altExp = "ADT")
  altSamples <- altExp(spe, "ADT")$sample_id[5:4]
  expect_equal(colData(spe, subsetName = "adt")$sample_id, altSamples)
  expect_no_message(
    colData(spe, subsetName = "adt") <- colData(spe, subsetName = "adt")
  )
})

test_that("Kept subsets store columns seen from removed ones (#50)", {
  es <- makeLinkedEs()
  # hides the main object's, with the same values and with others
  suppressMessages(
    colData(es, subsetName = "clean", unlink = TRUE)$size <- 101:106
  )
  es <- storeSavedColumn(es, "clean", "batch", es$batch[c(9, 7, 5, 3, 1, 2)])
  tcells <- getSubsetExperiment(es, "tcells")
  cd8 <- getSubsetExperiment(es, "cd8")
  messages <- capture_messages(
    kept <- removeSubset(es, "clean", dependents = "keep")
  )
  expect_equal(messages, c(
    "Subset 'tcells' now stores its own rowData column 'rank'.\n",
    "Subset 'tcells' now stores its own colData columns 'size' and 'cluster'.\n"
  ))
  # a column with the main object's values is linked to it instead
  expect_equal(storedCols(kept, "tcells"), c("size", "cluster"))
  expect_equal(storedRows(kept, "tcells"), "rank")
  expect_equal(storedCols(kept, "cd8"), "score")
  columns <- c("batch", "size", "cluster")
  expect_equal(colData(kept, subsetName = "tcells")[, columns],
               colData(tcells)[, columns])
  expect_equal(rowData(kept, subsetName = "tcells"), rowData(tcells))
  expect_equal(colData(kept, subsetName = "cd8")[, c(columns, "score")],
               colData(cd8)[, c(columns, "score")])
  expect_equal(rowData(kept, subsetName = "cd8"), rowData(cd8))

  # two removed at once
  colData(es, subsetName = "tcells")$type <- letters[1:4]
  cd8 <- colData(es, subsetName = "cd8")
  messages <- capture_messages(
    kept <- removeSubset(es, c("tcells", "clean"), dependents = "keep")
  )
  expect_false(any(grepl("'tcells'", messages)))
  expect_setequal(storedCols(kept, "cd8"),
                  c("score", "size", "cluster", "type"))
  expect_equal(colData(kept, subsetName = "cd8")[, colnames(cd8)], cd8)
  expect_equal(subsetNames(kept), "cd8")

  # a subset's own column isn't replaced by the removed one's
  suppressMessages(
    colData(es, subsetName = "tcells", unlink = TRUE)$cluster <- 21:24
  )
  suppressMessages(es <- removeSubset(es, "clean", dependents = "keep"))
  expect_equal(colData(es, subsetName = "tcells")$cluster, 21:24)
})

test_that("Combining and [ keep linked columns on the right cells (#50)", {
  # every subset's linked columns, checked by cell and gene name
  expectLinked <- function(es, n) {
    expect_length(subsetNames(es), n)
    for (name in subsetNames(es)) {
      expect_equal(colData(es, subsetName = name)$cell,
                   subsetColnames(es, name), info = name)
      expect_equal(rowData(es, subsetName = name)$gene,
                   subsetRownames(es, name), info = name)
    }
    # clean's column, two levels below
    cd8 <- colData(es, subsetName = "cd8")
    expect_equal(cd8$cluster, c(4L, 6L, 2L))
  }
  makeMarkedEs <- function(...) {
    es <- makeLinkedEs(...)
    es$cell <- colnames(es)
    rowData(es)$gene <- rownames(es)
    es
  }
  es <- makeMarkedEs()
  moreCells <- makeMarkedEs(cells = 11:20, suffix = "2")
  moreGenes <- makeMarkedEs(genes = 7:12, suffix = "2")
  expectLinked(es, 3)
  expectLinked(es[c(6, 5, 3), c(9, 2, 3, 7)], 3)
  expectLinked(cbind(es, moreCells), 6)
  expectLinked(rbind(es, moreGenes), 6)
  expectLinked(combineCols(es, moreCells), 6)
  expectLinked(combineRows(es, moreGenes), 6)
})

test_that("Copies of columns in saved objects stay the subset's own (#50)", {
  es <- makeLinkedEs()
  es <- storeSavedColumn(es, "tcells", "batch", es$batch[c(2, 7, 3, 9)])
  es <- storeSavedColumn(es, "tcells", "size", c(5, 5, 5, 5))
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  saveRDS(es, file)
  es <- readRDS(file)
  tcells <- colData(es, subsetName = "tcells")
  expect_equal(colnames(tcells), c("cluster", "batch", "size"))
  expect_equal(tcells$size, c(5, 5, 5, 5))
  # written back, they are still stored, without unlink
  tcells$size <- 1:4
  expect_no_message(colData(es, subsetName = "tcells") <- tcells)
  expect_equal(storedCols(es, "tcells"), c("batch", "size"))
  # NULL links one again
  colData(es, subsetName = "tcells")$size <- NULL
  expect_equal(colData(es, subsetName = "tcells")$size, c(2, 7, 3, 9))
})

test_that("Linked columns follow the names a subset was given (#50)", {
  es <- makeLinkedEs()
  subsetColnames(es, "tcells") <- paste0("t", 1:4)
  subsetRownames(es, "tcells") <- paste0("g", 1:3)
  tcells <- colData(es, subsetName = "tcells")
  expect_equal(rownames(tcells), paste0("t", 1:4))
  expect_equal(tcells$cluster, c(6L, 2L, 4L, 1L))
  expect_equal(rownames(rowData(es, subsetName = "tcells")),
               paste0("g", 1:3))
  tcells$new <- 1:4
  expect_no_message(colData(es, subsetName = "tcells") <- tcells)
  expect_equal(storedCols(es, "tcells"), "new")
  expect_equal(subsetColnames(es, "tcells"), paste0("t", 1:4))
})

test_that(".columnOwners() names who stores each column (#50)", {
  columnOwners <- ExperimentSubset:::.columnOwners
  es <- makeLinkedEs()
  expect_equal(columnOwners(es, "cd8", "colData"),
               c(batch = "", size = "", cluster = "clean", score = "cd8"))
  expect_equal(columnOwners(es, "cd8", "rowData"),
               c(symbol = "", rank = "clean", marker = "cd8"))
})

test_that("A recycled rowData value needs unlink for linked columns (#50)", {
  # rowData<- repeats a value whose rows divide the subset's
  es <- makeLinkedEs()
  es <- createSubset(es, "four", rows = 1:4, parentAssay = "counts")
  for (symbol in list("x", c("x", "y"))) {
    expect_error(
      rowData(es, subsetName = "four") <- DataFrame(symbol = symbol),
      "'symbol' in subset 'four' is linked to the rowData of the main object.",
      fixed = TRUE
    )
    suppressMessages(
      rowData(es, subsetName = "four", unlink = TRUE) <-
        DataFrame(symbol = symbol)
    )
    expect_equal(rowData(es, subsetName = "four")$symbol,
                 rep_len(symbol, 4))
    rowData(es, subsetName = "four") <- NULL
  }
  # a new column is repeated without unlink
  expect_no_message(
    rowData(es, subsetName = "four") <- DataFrame(new = c("a", "b"))
  )
  expect_equal(rowData(es, subsetName = "four")$new, c("a", "b", "a", "b"))
  expect_equal(subsetRownames(es, "four"), paste0("gene", 1:4))
})

test_that("Linked sequence columns are compared by their sequences (#50)", {
  # identical() doesn't look at the sequences of a DNAStringSet, which are
  # behind an external pointer
  es <- makeLinkedEs()
  rowData(es)$probe <- DNAStringSet(c("AAAA", "CCCC", "GGGG", "TTTT",
                                      "ACGT", "TGCA"))
  value <- rowData(es, subsetName = "tcells")
  expect_equal(as.character(value$probe), c("TGCA", "GGGG", "ACGT"))
  expect_no_message(rowData(es, subsetName = "tcells") <- value)
  # the same sequences, made again
  same <- value
  same$probe <- DNAStringSet(c(a = "TGCA", b = "GGGG", c = "ACGT"))
  expect_no_message(rowData(es, subsetName = "tcells") <- same)
  expect_equal(storedRows(es, "tcells"), character(0))
  # others of the same widths, also inside a list or a nested DataFrame
  other <- DNAStringSet(c("TGCA", "GGGG", "AAAA"))
  value$probe <- other
  expect_error(rowData(es, subsetName = "tcells") <- value,
               "'probe' in subset 'tcells' is linked to", fixed = TRUE)
  probes <- rowData(es)$probe
  rowData(es)$probe <- NULL
  rowData(es)$items <- lapply(1:6, function(i) probes[i])
  rowData(es)$nested <- DataFrame(probe = probes)
  value <- rowData(es, subsetName = "tcells")
  expect_no_message(rowData(es, subsetName = "tcells") <- value)
  changed <- value
  changed$items[[3]] <- DNAStringSet("AAAA")
  expect_error(rowData(es, subsetName = "tcells") <- changed,
               "'items' in subset 'tcells' is linked to", fixed = TRUE)
  changed <- value
  changed$nested$probe <- other
  expect_error(rowData(es, subsetName = "tcells") <- changed,
               "'nested' in subset 'tcells' is linked to", fixed = TRUE)
})

test_that("Combined spatial objects keep sample_id linked (#50)", {
  # combineCols() and combineRows() return a class without spatial data,
  # where a subset's stored copy of sample_id would be its own column
  makeSpatial <- function(name, spots = 1:6, genes = 1:10) {
    counts <- matrix(as.numeric(1:60), nrow = 10,
                     dimnames = list(paste0("gene", genes),
                                     paste0("spot", spots)))
    es <- ExperimentSubset(SpatialExperiment(
      list(counts = counts), sample_id = rep(c("A", "B"), each = 3)
    ))
    es$sample_id <- rep(c("C", "D"), each = 3)
    createSubset(es, name, cols = 5:2)
  }
  es <- makeSpatial("s1")
  es$sample_id <- rep(c("E", "F"), each = 3)
  es <- createSubset(es, "s2", cols = 1:2, parentAssay = "s1")
  others <- list(combineCols = makeSpatial("s3", spots = 7:12),
                 combineRows = makeSpatial("s3", genes = 11:20))
  others$combineRows$sample_id <- es$sample_id
  for (combine in names(others)) {
    out <- match.fun(combine)(es, others[[combine]])
    expect_false(methods::is(out, "SpatialExperiment"))
    for (name in subsetNames(out)) {
      cells <- match(subsetColnames(out, name), colnames(out))
      expect_equal(colData(out, subsetName = name)$sample_id,
                   out$sample_id[cells], info = paste(combine, name))
      expect_equal(storedCols(out, name), character(0))
    }
  }
})

test_that("Changed delayed or SparseArray assays need unlink (#50)", {
  values <- matrix(as.numeric(c(0, 1, 0, 2, 3, 0, 0, 4, 0, 5, 0, 6)), nrow = 3,
                   dimnames = list(letters[1:3], LETTERS[1:4]))
  forms <- list(
    delayed = makeDelayed,
    delayedSparse = function(m) makeDelayed(methods::as(m, "CsparseMatrix")),
    svt = function(m) methods::as(m, "SVT_SparseMatrix"),
    sparse = function(m) methods::as(m, "CsparseMatrix")
  )
  for (form in names(forms)) {
    es <- ExperimentSubset(SingleCellExperiment(
      list(counts = forms[[form]](values)),
      altExps = list(ADT = SummarizedExperiment(
        list(tags = forms[[form]](values * 2))
      ))
    ))
    es <- createSubset(es, "s", cols = c(4, 2), parentAssay = "counts")
    value <- getSubsetExperiment(es, "s")
    if (startsWith(form, "delayed"))
      expect_s4_class(assay(value, "counts"), "DelayedMatrix")
    expect_no_message(out <- setSubsetExperiment(es, "s", value))
    expect_equal(subsetAssayNames(out), subsetAssayNames(es))

    # one value, in the last column
    changed <- values[, c(4, 2)]
    changed["b", "B"] <- 9
    for (other in names(forms)) {
      assay(value, "counts") <- forms[[other]](changed)
      expect_error(setSubsetExperiment(es, "s", value),
                   "'counts' in subset 's' is linked to", fixed = TRUE,
                   info = paste(form, other))
      out <- suppressMessages(
        setSubsetExperiment(es, "s", value, unlink = "counts")
      )
      expect_equal(as.matrix(assay(out, "s")), changed,
                   info = paste(form, other))
    }

    # the altExp's
    value <- getSubsetExperiment(es, "s")
    assay(altExp(value, "ADT"), "tags") <- forms[[form]](changed)
    expect_error(setSubsetExperiment(es, "s", value), "ADT/tags",
                 fixed = TRUE, info = form)
  }
})

test_that("Delayed matrices are compared block by block (#50)", {
  a <- matrix(1:12, nrow = 3)
  b <- a
  b[3, 4] <- 0L
  for (size in c(1, 6, 100)) {
    expect_true(.sameBlocks(makeDelayed(a), makeDelayed(a * 1), size))
    expect_false(.sameBlocks(makeDelayed(a), makeDelayed(b), size))
    expect_false(.sameBlocks(makeDelayed(a), makeDelayed(a[, 1:3]), size))
    expect_true(.sameBlocks(makeDelayed(a)[, 0], makeDelayed(a)[, 0], size))
    expect_true(.sameBlocks(makeDelayed(a)[0, ], makeDelayed(a)[0, ], size))
  }
  cube <- array(1:24, c(2, 3, 4))
  expect_true(.sameBlocks(cube, cube * 1))
  expect_false(.sameBlocks(cube, cube + 1))
})

# Subsets kept when their altExp goes, which own their rows (#127) ----------

# What the subsets of es in names see: assays, in order, names, rowData,
# colData and getSubsetExperiment()
seenBy <- function(es, names) {
  seen <- lapply(names, function(name) {
    assayNames <- subsetAssayNames(es, name)
    list(dim = subsetDim(es, name),
         rows = subsetRownames(es, name),
         cols = subsetColnames(es, name),
         assayNames = assayNames,
         assays = lapply(assayNames, function(assayName) {
           getSubsetAssay(es, name, assayName)
         }),
         rowData = rowData(es, subsetName = name),
         colData = colData(es, subsetName = name),
         experiment = getSubsetExperiment(es, name))
  })
  names(seen) <- names
  seen
}

# Which of the subsets of es own their rows
ownRows <- function(es) {
  subsets <- as.list(ExperimentSubset:::.subsets(es))
  owns <- vapply(subsets, function(subset) {
    methods::slot(subset, "ownsRows")
  }, logical(1))
  subsetNames(es)[owns]
}

# es without the altExp called name, its subsets kept, with the messages
# and warnings left out
withoutAltExp <- function(es, name = "ADT") {
  suppressWarnings(suppressMessages(
    altExp(es, name, dependents = "keep") <- NULL
  ))
  es
}

# makeAdtEs() with "antibodies", made from the view of ADT of "clean";
# "tcell", made from "antibodies"; "adt2", made from the main ADT; and
# "igg", made from "adt2". Rows and columns are out of order, so wrong
# positions give wrong values
makeKeepEs <- function(...) {
  es <- makeAdtEs(...)
  es$cluster <- 1:20
  colData(es, subsetName = "clean")$type <- letters[1:12]
  es <- createSubset(es, "antibodies", rows = c(3, 1, 2),
                     parentAssay = "clean/clr", altExp = "ADT")
  es <- createSubset(es, "tcell", rows = c(3, 1), cols = c(5, 2, 9),
                     parentAssay = "antibodies")
  es <- createSubset(es, "adt2", rows = c(4, 2), cols = c(8, 1, 15),
                     altExp = "ADT")
  createSubset(es, "igg", rows = c(2, 1), cols = 3:2, parentAssay = "adt2")
}
fromAdt <- c("antibodies", "tcell", "adt2", "igg")

test_that("Removing an altExp can keep the subsets made from it (#127)", {
  es <- makeKeepEs()
  before <- seenBy(es, fromAdt)
  removers <- list(
    altExp = function(es) {
      altExp(es, "ADT", dependents = "keep") <- NULL
      es
    },
    altExps = function(es) {
      altExps(es, dependents = "keep") <- list()
      es
    }
  )
  for (name in names(removers)) {
    said <- capture_messages(warned <- capture_warnings(
      kept <- removers[[name]](es)
    ))
    expect_equal(said, c(
      "Subset 'adt2' now stores its own assay 'counts'.\n",
      "Subset 'adt2' now stores its own rowData column 'isotype'.\n",
      "Subset 'antibodies' now stores its own assays 'counts' and 'clr'.\n",
      "Subset 'antibodies' now stores its own rowData column 'isotype'.\n"
    ), info = name)
    # clean wasn't made from ADT, so what it added to ADT is dropped
    expect_length(warned, 1)
    expect_match(warned, "'clean'", fixed = TRUE)
    expect_equal(altExpNames(kept), character(0), info = name)
    expect_equal(altExpNames(kept, subsetName = "clean"), character(0))
    expect_equal(seenBy(kept, fromAdt), before, info = name)
    expect_equal(ownRows(kept), c("antibodies", "adt2"), info = name)
    for (subset in as.list(ExperimentSubset:::.subsets(kept)))
      expect_true(validObject(subset))
    # those below store nothing
    expect_length(assayNames(storedObject(kept, "tcell")), 0)
    expect_length(storedRows(kept, "tcell"), 0)
    expect_length(assayNames(storedObject(kept, "igg")), 0)
  }
  expect_equal(subsetParent(kept, "tcell"),
               list("antibodies", "clean/ADT/clr", "clean", "counts"))
  expect_equal(subsetParent(kept, "adt2"), list("ADT/counts"))
  expect_match(summaryLine(kept, "antibodies"),
               "clean/ADT/clr (own copy) -> clean -> counts", fixed = TRUE)
  expect_match(summaryLine(kept, "adt2"), "ADT/counts (own copy)",
               fixed = TRUE)
  expect_no_match(summaryLine(kept, "tcell"), "^[^>]*own copy")
  # columns stay linked, to the main object's and clean's
  kept$batch <- paste0("new", kept$batch)
  colData(kept, subsetName = "clean")$type <- LETTERS[1:12]
  expect_equal(colData(kept, subsetName = "antibodies")$batch,
               kept$batch[3:14])
  expect_equal(colData(kept, subsetName = "tcell")$type,
               LETTERS[c(5, 2, 9)])
})

test_that("A kept subset ignores an altExp added later (#127)", {
  es <- makeKeepEs()
  adt <- altExp(es, "ADT")
  kept <- withoutAltExp(es)
  before <- seenBy(kept, fromAdt)
  # its altExp isn't an altExp of the object, so none of these asks for
  # dependents
  other <- adt[c(2, 4, 1, 3), ]
  assay(other, "counts") <- assay(other, "counts") + 1000L
  altExp(kept, "ADT") <- other
  expect_equal(seenBy(kept, fromAdt), before)
  # a subset made from the new one is linked to it
  kept <- createSubset(kept, "linked", rows = c("CD3", "CD4"),
                       altExp = "ADT")
  altExpNames(kept) <- "protein"
  expect_equal(seenBy(kept, fromAdt), before)
  expect_equal(subsetParent(kept, "linked"), list("protein/counts"))
  expect_equal(subsetParent(kept, "adt2"), list("ADT/counts"))
  altExp(kept, "protein") <- other["CD3", ]
  expect_equal(subsetRownames(kept, "linked"), "CD3")
  expect_equal(seenBy(kept, fromAdt), before)
  altExpNames(kept) <- "ADT"
  plain <- as(other, "SummarizedExperiment")
  rownames(plain) <- rownames(other)
  altExp(kept, "ADT") <- plain
  expect_equal(seenBy(kept, fromAdt), before)
  expect_warning(altExp(kept, "ADT", dependents = "remove") <- NULL,
                 "Removed subset 'linked'", fixed = TRUE)
  expect_equal(subsetNames(kept), c("clean", fromAdt))
  expect_equal(seenBy(kept, fromAdt), before)
})

test_that("Keeping stores nothing a subset stored already (#127)", {
  es <- makeKeepEs()
  # assays and a column of its own, some of which hide the altExp's
  suppressMessages({
    es <- setSubsetAssay(es, "adt2", assay(es, "adt2") * 10L, "counts",
                         unlink = TRUE)
    rowData(es, subsetName = "adt2", unlink = TRUE)$isotype <- c("yes", "no")
  })
  es <- setSubsetAssay(es, "adt2", assay(es, "adt2") + 0.5, "shifted")
  reducedDim(es, "PCA", subsetName = "adt2") <- matrix(1:6, 3)
  rowData(es, subsetName = "adt2")$rank <- 2:1
  own <- rowData(es, subsetName = "adt2", parentRowData = FALSE)
  metadata(own) <- list(note = "mine")
  rowData(es, subsetName = "adt2") <- own
  es <- setSubsetAssay(es, "antibodies", assay(es, "antibodies") * 2,
                       "scaled")
  before <- seenBy(es, fromAdt)
  expect_equal(metadata(before$adt2$rowData), list(note = "mine"))
  expect_equal(before$adt2$assayNames, c("counts", "shifted"))
  expect_equal(before$antibodies$assayNames, c("counts", "clr", "scaled"))
  said <- capture_messages(suppressWarnings(
    altExp(es, "ADT", dependents = "keep") <- NULL
  ))
  expect_equal(said, c(
    "Subset 'antibodies' now stores its own assays 'counts' and 'clr'.\n",
    "Subset 'antibodies' now stores its own rowData column 'isotype'.\n"
  ))
  expect_equal(seenBy(es, fromAdt), before)
  expect_equal(ownRows(es), c("antibodies", "adt2"))
  expect_match(summaryLine(es, "adt2"), "ADT/counts (own copy)",
               fixed = TRUE)
})

test_that("A kept subset has what its altExp has now, such as ranges (#127)", {
  # an altExp keeps its ranges only if it is a SingleCellExperiment
  es <- makeAdtEs(cleanClr = FALSE)
  ranges <- GRanges("chr1", IRanges(1:4 * 10, width = 5),
                    isotype = c(FALSE, FALSE, FALSE, TRUE))
  names(ranges) <- rownames(altExp(es, "ADT"))
  # none when "first" is made, and others when "second" is
  es <- createSubset(es, "first", rows = c(3, 1), cols = 4:2, altExp = "ADT")
  adt <- altExp(es, "ADT")
  rowRanges(adt) <- ranges
  altExp(es, "ADT") <- adt
  es <- createSubset(es, "second", rows = c(4, 2), altExp = "ADT")
  es <- createSubset(es, "below", rows = 2, parentAssay = "second")
  rowRanges(adt) <- shift(ranges, 1000L)
  # its mainExpName is its current one too
  mainExpName(adt) <- "protein"
  altExp(es, "ADT") <- adt
  rowData(es, subsetName = "second")$mine <- c("a", "b")
  subsetRownames(es, "second") <- c("x", "y")
  names <- c("first", "second", "below")
  before <- seenBy(es, names)
  expect_equal(start(rowRanges(before$second$experiment)), c(1040, 1020))
  expect_equal(mainExpName(before$second$experiment), "protein")
  kept <- withoutAltExp(es)
  expect_equal(seenBy(kept, names), before)
  expect_equal(subsetRownames(kept, "second"), c("x", "y"))

  # and the reference sequences of a TreeSummarizedExperiment
  es <- makeAdtEs(cleanClr = FALSE)
  adt <- TreeSummarizedExperiment(list(counts = assay(altExp(es, "ADT"))))
  altExp(es, "ADT") <- adt
  es <- createSubset(es, "adt", rows = c(3, 1), altExp = "ADT")
  sequences <- DNAStringSet(c("A", "CC", "GGG", "TTTT"))
  names(sequences) <- rownames(adt)
  referenceSeq(adt) <- sequences
  altExp(es, "ADT") <- adt
  before <- seenBy(es, "adt")
  expect_equal(as.character(referenceSeq(before$adt$experiment)),
               c(CD8 = "GGG", CD3 = "A"))
  kept <- withoutAltExp(es)
  expect_equal(seenBy(kept, "adt"), before)
  expect_equal(as.character(referenceSeq(getSubsetExperiment(kept, "adt"))),
               c(CD8 = "GGG", CD3 = "A"))
})

test_that("An altExp that only a subset stores can go too (#127)", {
  es <- makeAdtEs(cleanClr = FALSE)
  # clean's own whole ADT outlives the main one
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[c(4, 1, 2), ]
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  es <- createSubset(es, "antibodies", rows = c(3, 1), cols = c(7, 2),
                     parentAssay = "clean", altExp = "ADT")
  es <- createSubset(es, "one", rows = 2, parentAssay = "antibodies")
  altExp(es, "ADT") <- NULL
  before <- seenBy(es, c("antibodies", "one"))
  messages <- c(
    "Subset 'antibodies' now stores its own assay 'counts'.\n",
    "Subset 'antibodies' now stores its own rowData column 'isotype'.\n"
  )
  kept <- es
  expect_equal(capture_messages(
    altExp(kept, "ADT", subsetName = "clean", dependents = "keep") <- NULL
  ), messages)
  expect_equal(seenBy(kept, c("antibodies", "one")), before)
  expect_equal(ownRows(kept), "antibodies")
  value <- getSubsetExperiment(es, "clean")
  altExp(value, "ADT") <- NULL
  expect_equal(capture_messages(
    kept <- setSubsetExperiment(es, "clean", value, dependents = "keep")
  ), messages)
  expect_equal(seenBy(kept, c("antibodies", "one")), before)
  expect_equal(altExpNames(kept, subsetName = "clean"), character(0))
})

test_that("removeSubset() can keep what had its altExp's rows (#127)", {
  # clean's own whole ADT, where the main one has other rows, another
  # class, or is gone
  es <- makeAdtEs(cleanClr = FALSE)
  cleanAdt <- altExp(es, "ADT", subsetName = "clean")[c(4, 1, 2), ]
  suppressMessages(
    altExp(es, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  colData(es, subsetName = "clean")$type <- letters[1:12]
  es <- createSubset(es, "antibodies", rows = c(3, 1), cols = c(7, 2, 5),
                     parentAssay = "clean", altExp = "ADT")
  es <- createSubset(es, "one", rows = 2, cols = 3:2,
                     parentAssay = "antibodies")
  gone <- es
  altExp(gone, "ADT") <- NULL
  otherClass <- es
  sameRows <- altExp(es, "ADT")[c(4, 1, 2), ]
  plain <- as(sameRows, "SummarizedExperiment")
  rownames(plain) <- rownames(sameRows)
  altExp(otherClass, "ADT") <- plain
  for (x in list(es, gone, otherClass)) {
    before <- seenBy(x, c("antibodies", "one"))
    said <- capture_messages(
      kept <- removeSubset(x, "clean", dependents = "keep")
    )
    expect_equal(said, c(
      "Subset 'antibodies' now stores its own assay 'counts'.\n",
      "Subset 'antibodies' now stores its own rowData column 'isotype'.\n",
      "Subset 'antibodies' now stores its own colData column 'type'.\n"
    ))
    expect_equal(seenBy(kept, c("antibodies", "one")), before)
    expect_equal(ownRows(kept), "antibodies")
    expect_equal(subsetParent(kept, "antibodies"), list("ADT/counts"))
    expect_match(summaryLine(kept, "antibodies"), "ADT/counts (own copy)",
                 fixed = TRUE)
  }
  # the main ADT with the same rows: still linked to it
  linked <- makeKeepEs()
  before <- seenBy(linked, fromAdt)
  kept <- suppressMessages(removeSubset(linked, "clean", dependents = "keep"))
  expect_equal(seenBy(kept, fromAdt), before)
  expect_equal(ownRows(kept), character(0))
})

test_that("removeSubset() keeps subsets that own their rows (#127)", {
  es <- withoutAltExp(makeKeepEs())
  before <- seenBy(es, fromAdt)
  # the parent goes: its rows stay, its columns move
  said <- capture_messages(
    kept <- removeSubset(es, "clean", dependents = "keep")
  )
  expect_equal(said, paste0("Subset 'antibodies' now stores its own colData ",
                            "column 'type'.\n"))
  expect_equal(seenBy(kept, fromAdt), before)
  expect_equal(ownRows(kept), c("antibodies", "adt2"))
  # it goes itself: the one made from it takes its place
  said <- capture_messages(
    kept <- removeSubset(es, "antibodies", dependents = "keep")
  )
  expect_equal(said, c(
    "Subset 'tcell' now stores its own assays 'counts' and 'clr'.\n",
    "Subset 'tcell' now stores its own rowData column 'isotype'.\n"
  ))
  below <- c("tcell", "adt2", "igg")
  expect_equal(seenBy(kept, below), before[below])
  expect_equal(ownRows(kept), c("tcell", "adt2"))
  expect_equal(subsetParent(kept, "tcell"),
               list("clean/ADT/clr", "clean", "counts"))
  # an altExp of that name doesn't change it
  altExp(kept, "ADT") <- altExp(makeAdtEs(), "ADT")[4:1, ]
  expect_equal(seenBy(kept, below), before[below])
})

test_that("Removing a chain at once says only what the last keeps (#127)", {
  # tcell ends up in place of both, linked to the main ADT if its rows are
  # the same as clean's, and with its own if not
  es <- makeKeepEs()
  otherRows <- makeAdtEs(cleanClr = FALSE)
  cleanAdt <- altExp(otherRows, "ADT", subsetName = "clean")[c(4, 1, 2), ]
  suppressMessages(
    altExp(otherRows, "ADT", subsetName = "clean", unlink = TRUE) <- cleanAdt
  )
  otherRows <- createSubset(otherRows, "antibodies", rows = c(3, 1),
                            parentAssay = "clean", altExp = "ADT")
  otherRows <- createSubset(otherRows, "tcell", rows = 2:1, cols = c(5, 2),
                            parentAssay = "antibodies")
  cases <- list(
    list(x = es, owns = character(0), said = c(
      "Subset 'tcell' now stores its own assay 'clr'.\n",
      "Subset 'tcell' now stores its own colData column 'type'.\n"
    )),
    list(x = otherRows, owns = "tcell", said = c(
      "Subset 'tcell' now stores its own assay 'counts'.\n",
      "Subset 'tcell' now stores its own rowData column 'isotype'.\n"
    )),
    list(x = withoutAltExp(es), owns = c("tcell", "adt2"), said = c(
      "Subset 'tcell' now stores its own colData column 'type'.\n",
      "Subset 'tcell' now stores its own assays 'counts' and 'clr'.\n",
      "Subset 'tcell' now stores its own rowData column 'isotype'.\n"
    ))
  )
  for (case in cases) {
    before <- seenBy(case$x, "tcell")
    for (order in list(c("clean", "antibodies"), c("antibodies", "clean"))) {
      said <- capture_messages(
        kept <- removeSubset(case$x, order, dependents = "keep")
      )
      expect_setequal(said, case$said)
      expect_length(said, length(case$said))
      expect_equal(seenBy(kept, "tcell"), before)
      expect_equal(ownRows(kept), case$owns)
    }
  }
})

test_that("Kept subsets follow changes to the object (#127)", {
  es <- withoutAltExp(makeKeepEs())
  before <- seenBy(es, fromAdt)
  # genes aren't their rows, in any order
  expect_equal(seenBy(es[c(9, 2), ], fromAdt), before)
  # cells are cut, also out of order
  cells <- c(15, 1, 7, 11, 4)
  cut <- es[, cells]
  for (name in fromAdt) {
    old <- before[[name]]
    remain <- intersect(old$cols, colnames(cut))
    expect_equal(subsetColnames(cut, name), remain, info = name)
    expect_equal(subsetRownames(cut, name), old$rows, info = name)
    expect_equal(assay(cut, name), assay(es, name)[, remain, drop = FALSE],
                 info = name)
    expect_equal(rowData(cut, subsetName = name), old$rowData, info = name)
  }

  # combined with other cells, or other genes
  cellsOf <- function(names) {
    other <- assay(es, "counts")
    colnames(other) <- names
    SingleCellExperiment(list(counts = other))
  }
  expectKept <- function(out) {
    for (name in fromAdt) {
      old <- before[[name]]
      expect_equal(subsetColnames(out, name), old$cols, info = name)
      expect_equal(subsetRownames(out, name), old$rows, info = name)
      expect_equal(as.matrix(assay(out, name)), assay(es, name), info = name)
      expect_equal(rowData(out, subsetName = name)$isotype,
                   old$rowData$isotype, info = name)
      expect_equal(colData(out, subsetName = name)$cluster,
                   old$colData$cluster, info = name)
    }
  }
  moreCells <- ExperimentSubset(cellsOf(paste0("more", 1:20)))
  moreCells$batch <- "c"
  moreCells$cluster <- 21:40
  expectKept(cbind(moreCells, es))
  expectKept(combineCols(moreCells, es))
  moreGenes <- cellsOf(colnames(es))
  rownames(moreGenes) <- paste0("more", 1:10)
  moreGenes <- ExperimentSubset(moreGenes)
  colData(moreGenes) <- colData(es)
  expectKept(rbind(moreGenes, es))
  # combineRows() returns a class without altExps, which kept subsets
  # don't need, while those linked to one go
  expect_no_warning(stacked <- combineRows(moreGenes, es))
  expectKept(stacked)
  expect_s4_class(storedObject(stacked, "antibodies"), "SingleCellExperiment")
  altExp(es, "ADT") <- altExp(makeAdtEs(), "ADT")
  es <- createSubset(es, "linked", rows = 1:2, altExp = "ADT")
  expect_warning(stacked <- combineRows(moreGenes, es),
                 "Removed subset 'linked'", fixed = TRUE)
  expectKept(stacked)
})

test_that("Kept subsets can be used as others are (#127)", {
  es <- withoutAltExp(makeKeepEs())
  before <- seenBy(es, fromAdt)
  # a subset made from one
  es <- createSubset(es, "more", rows = c("CD4", "CD8"), cols = c(3, 1),
                     parentAssay = "antibodies/counts")
  expect_equal(assay(es, "more"),
               getSubsetAssay(es, "antibodies", "counts")[c("CD4", "CD8"),
                                                          c(3, 1)])
  expect_equal(subsetParent(es, "more"),
               list("antibodies/counts", "antibodies", "clean/ADT/clr",
                    "clean", "counts"))
  # not from an altExp, as its features aren't those of the main object
  altExp(es, "ADT") <- altExp(makeAdtEs(), "ADT")
  expect_error(createSubset(es, "no", parentAssay = "antibodies",
                            altExp = "ADT"),
               "Subset 'antibodies' is made from altExp 'ADT'", fixed = TRUE)
  altExp(es, "ADT") <- NULL
  # a round trip stores nothing new
  for (name in fromAdt) {
    expect_silent(same <- setSubsetExperiment(es, name,
                                              getSubsetExperiment(es, name)))
    expect_equal(seenBy(same, fromAdt), before, info = name)
    expect_equal(assayNames(storedObject(same, name)),
                 assayNames(storedObject(es, name)), info = name)
    expect_equal(storedRows(same, name), storedRows(es, name), info = name)
  }
  # what was linked from the altExp isn't any more, so needs no unlink;
  # from a kept subset, it does
  counts <- getSubsetAssay(es, "antibodies", "counts") + 1L
  expect_silent(changed <- setSubsetAssay(es, "antibodies", counts, "counts"))
  expect_equal(getSubsetAssay(changed, "tcell", "counts"),
               counts[c(3, 1), c(5, 2, 9)])
  expect_error(setSubsetAssay(es, "tcell", assay(es, "tcell") + 1, "clr"),
               "'clr' in subset 'tcell' is linked to", fixed = TRUE)
  rowData(changed, subsetName = "antibodies")$isotype <- 3:1
  expect_equal(rowData(changed, subsetName = "tcell")$isotype, c(1L, 3L))
  # its primary assay is its own, and can't be dropped
  value <- getSubsetExperiment(es, "adt2")
  assays(value) <- list(other = assay(value, "counts") + 1)
  expect_error(setSubsetExperiment(es, "adt2", value, dependents = "keep"),
               "Subset 'adt2' was made from 'counts', which only it stores",
               fixed = TRUE)
})

test_that("Subsets are kept in every class that has altExps (#127)", {
  objects <- list(
    spatial = makeAdtSpatial(),
    spatialAdt = makeAdtSpatial("spe"),
    tree = makeAdtTree()
  )
  for (class in names(objects)) {
    es <- objects[[class]]
    es <- createSubset(es, "half", cols = c(6, 1, 4))
    es <- createSubset(es, "adt", rows = c(3, 1), cols = c(5, 2, 4),
                       altExp = "ADT")
    es <- createSubset(es, "below", rows = 2, cols = 3:2,
                       parentAssay = "adt")
    es <- createSubset(es, "halfAdt", rows = 3:2, cols = c(3, 1),
                       parentAssay = "half", altExp = "ADT")
    names <- c("adt", "below", "halfAdt")
    before <- seenBy(es, names)
    kept <- withoutAltExp(es)
    expect_equal(seenBy(kept, names), before, info = class)
    expect_equal(ownRows(kept), c("adt", "halfAdt"), info = class)
    kept <- suppressMessages(
      removeSubset(kept, c("half", "adt"), dependents = "keep")
    )
    expect_equal(seenBy(kept, c("below", "halfAdt")),
                 before[c("below", "halfAdt")], info = class)
  }
  # an altExp that is a SummarizedExperiment
  es <- makeKeepEs(adt = "se")
  before <- seenBy(es, fromAdt)
  expect_equal(seenBy(withoutAltExp(es), fromAdt), before)
})

test_that("Objects saved before the ownsRows slot still work (#127)", {
  path <- test_path("fixtures", "es-1.25.9.rds")
  old <- readRDS(path)
  updated <- updateObject(readRDS(path))
  expect_false(methods::.hasSlot(ExperimentSubset:::.subsets(old)[["adt"]],
                                 "ownsRows"))
  for (subset in as.list(ExperimentSubset:::.subsets(updated))) {
    expect_true(methods::.hasSlot(subset, "ownsRows"))
    expect_true(validObject(subset))
  }
  expect_equal(ownRows(updated), character(0))
  names <- c("adt", "clean.antibodies", "tcell")
  proteins <- assay(altExp(old, "ADT"), "counts")
  for (es in list(old, updated)) {
    expect_equal(assay(es, "adt"), proteins[c(4, 2), 2:7])
    expect_equal(assay(es, "tcell"), log1p(proteins[c(3, 1), 2:5]))
    before <- seenBy(es, names)
    kept <- withoutAltExp(es)
    expect_equal(seenBy(kept, names), before)
    kept <- suppressMessages(
      removeSubset(kept, c("clean", "clean.antibodies"), dependents = "keep")
    )
    expect_equal(seenBy(kept, c("adt", "tcell")), before[c("adt", "tcell")])
  }
})

test_that("One call can lose an altExp and an assay of another (#127)", {
  es <- makeKeepEs()
  hto <- SingleCellExperiment(list(
    tags = matrix(1:40, nrow = 2, dimnames = list(c("h1", "h2"),
                                                  colnames(es))),
    scaled = matrix(41:80, nrow = 2)
  ))
  altExp(es, "HTO") <- hto
  es <- createSubset(es, "hash", rows = 2:1, cols = c(4, 9),
                     parentAssay = "scaled", altExp = "HTO")
  before <- seenBy(es, c(fromAdt, "hash"))
  assay(hto, "scaled") <- NULL
  error <- es
  expect_error(
    altExps(error) <- list(HTO = hto),
    paste0("altExp 'ADT' is the parent of subsets 'antibodies' and 'adt2'. ",
           "Assay 'HTO/scaled' is the parent assay of subset 'hash'.",
           dependentsHint(3)), fixed = TRUE
  )
  said <- capture_messages(suppressWarnings(
    altExps(es, dependents = "keep") <- list(HTO = hto)
  ))
  expect_true("Subset 'hash' now stores its own assay 'scaled'.\n" %in% said)
  expect_length(said, 5)
  # hash is still linked to HTO
  expect_equal(ownRows(es), c("antibodies", "adt2"))
  expect_equal(seenBy(es, fromAdt), before[fromAdt])
  expect_equal(assay(es, "hash"), before$hash$assays[[2]])
  expect_equal(subsetAssayNames(es, "hash"), c("tags", "scaled"))
})

test_that("A kept subset's parent can have a '/' in its name (#127)", {
  es <- makeAdtEs(cleanClr = FALSE)
  adt <- altExp(es, "ADT")
  assay(adt, "raw/v2") <- assay(adt, "counts") * 2L
  altExp(es, "ADT") <- adt
  es <- createSubset(es, "adt", rows = c(3, 1), cols = 4:2,
                     parentAssay = "raw/v2", altExp = "ADT")
  es <- createSubset(es, "below", rows = 2, parentAssay = "adt")
  before <- seenBy(es, c("adt", "below"))
  kept <- withoutAltExp(es)
  # a subset called like the part before the "/", with such an assay
  kept <- createSubset(kept, "raw", rows = 1:5, cols = 1:6)
  kept <- setSubsetAssay(kept, "raw", assay(kept, "raw") + 100L, "v2")
  expect_equal(seenBy(kept, c("adt", "below")), before)
  expect_equal(subsetParent(kept, "below"), list("adt", "ADT/raw/v2"))
  kept <- suppressMessages(removeSubset(kept, "adt", dependents = "keep"))
  expect_equal(seenBy(kept, "below"), before["below"])
})

test_that("The ownsRows slot is checked (#127)", {
  flag <- "'ownsRows' must be TRUE or FALSE."
  expect_error(ExperimentSubset:::AssaySubset(ownsRows = NA), flag,
               fixed = TRUE)
  expect_error(ExperimentSubset:::AssaySubset(ownsRows = c(TRUE, FALSE)),
               flag, fixed = TRUE)
  expect_error(ExperimentSubset:::AssaySubset(ownsRows = TRUE),
               "'ownsRows' needs an 'altExpName'.", fixed = TRUE)
  expect_true(validObject(
    ExperimentSubset:::AssaySubset(altExpName = "ADT", ownsRows = TRUE)
  ))
})

# What change(es) gives: its value, or its error, with what it says
outcomeOf <- function(change, es) {
  messages <- capture_messages(warnings <- capture_warnings(
    value <- tryCatch(change(es), error = conditionMessage)
  ))
  list(value = value, messages = messages, warnings = warnings)
}

test_that("altExp<- takes dependents when no altExp is named (#162)", {
  objects <- list(
    single = makeKeepEs(),
    spatial = createSubset(makeAdtSpatial(), "adt", rows = c(3, 1),
                           altExp = "ADT"),
    tree = createSubset(makeAdtTree(), "adt", rows = c(3, 1),
                        altExp = "ADT")
  )
  for (class in names(objects)) {
    es <- objects[[class]]
    for (dependents in c("error", "keep", "remove")) {
      info <- paste(class, dependents)
      unnamed <- outcomeOf(function(es) {
        altExp(es, dependents = dependents) <- NULL
        es
      }, es)
      named <- outcomeOf(function(es) {
        altExp(es, "ADT", dependents = dependents) <- NULL
        es
      }, es)
      expect_identical(unnamed, named, info = info)
      # an error is a string, and changes nothing
      expect_identical(is.character(unnamed$value), dependents == "error",
                       info = info)
    }
    # without dependents, it stops too
    unnamed <- outcomeOf(function(es) {
      altExp(es) <- NULL
      es
    }, es)
    expect_match(unnamed$value, "altExp 'ADT' is the parent of subset",
                 fixed = TRUE, info = class)
  }

  # a new value without the assay that a subset was made from
  es <- makeAdtEs(cleanClr = FALSE)
  adt <- altExp(es, "ADT")
  withClr <- adt
  assay(withClr, "clr") <- log1p(assay(adt, "counts"))
  altExp(es, "ADT") <- withClr
  es <- createSubset(es, "adt", rows = c(3, 1), parentAssay = "clr",
                     altExp = "ADT")
  for (dependents in c("error", "keep", "remove")) {
    unnamed <- outcomeOf(function(es) {
      altExp(es, dependents = dependents) <- adt
      es
    }, es)
    named <- outcomeOf(function(es) {
      altExp(es, "ADT", dependents = dependents) <- adt
      es
    }, es)
    expect_identical(unnamed, named, info = dependents)
    expect_identical(is.character(unnamed$value), dependents == "error",
                     info = dependents)
  }
})

test_that("altExp<- without a name follows new rows once (#166)", {
  es <- makeAdtEs(cleanClr = FALSE)
  es <- createSubset(es, "adt", rows = c(3, 1, 2), cols = c(5, 2),
                     altExp = "ADT")
  es <- createSubset(es, "below", rows = 2:3, parentAssay = "adt")
  adt <- altExp(es, "ADT")
  counts <- assay(adt, "counts")
  # each new value gives what it gives with the name
  more <- rbind(adt[4, ], adt[1:3, ])
  rownames(more)[1] <- "CD19"
  values <- list(reordered = adt[4:1, ], fewer = adt[2:4, ], more = more)
  for (rows in names(values)) {
    unnamed <- es
    altExp(unnamed) <- values[[rows]]
    named <- es
    altExp(named, "ADT") <- values[[rows]]
    expect_identical(unnamed, named, info = rows)
  }
  # the other way around: the same values as before
  reordered <- es
  altExp(reordered) <- values$reordered
  expect_equal(assay(reordered, "adt"),
               counts[c("CD8", "CD3", "CD4"), c(5, 2)])
  expect_equal(assay(reordered, "below"), counts[c("CD3", "CD4"), c(5, 2)])
  # without CD3: the other two stay
  fewer <- es
  altExp(fewer) <- values$fewer
  expect_equal(assay(fewer, "adt"), counts[c("CD8", "CD4"), c(5, 2)])
  expect_equal(assay(fewer, "below"), counts["CD4", c(5, 2), drop = FALSE])
  # a new protein first: the same values as before
  added <- es
  altExp(added) <- values$more
  expect_equal(assay(added, "adt"),
               counts[c("CD8", "CD3", "CD4"), c(5, 2)])
  expect_equal(assay(added, "below"), counts[c("CD3", "CD4"), c(5, 2)])
})

test_that("altExp<- without a name sets the first altExp (#162)", {
  es <- makeAdtEs(cleanClr = FALSE)
  adt <- altExp(es, "ADT")
  altExp(es, "HTO") <- adt[1:2, ]
  es <- createSubset(es, "adt", rows = c(3, 1), altExp = "ADT")
  es <- createSubset(es, "hto", rows = 2, altExp = "HTO")
  # only the first goes
  kept <- outcomeOf(function(es) {
    altExp(es, dependents = "keep") <- NULL
    es
  }, es)$value
  expect_s4_class(kept, "SubsetSingleCellExperiment")
  expect_equal(altExpNames(kept), "HTO")
  expect_equal(ownRows(kept), "adt")
  # withDimnames and withColData are passed on
  es <- makeAdtEs(cleanClr = FALSE)
  other <- adt
  colnames(other) <- paste0("other", 1:20)
  expect_no_warning(
    altExp(es, withDimnames = FALSE, dependents = "keep") <- other
  )
  expect_equal(colnames(altExp(es, withDimnames = FALSE)), colnames(other))
  altExp(es, withColData = TRUE) <- altExp(es, withColData = TRUE)
  expect_null(altExp(es)$batch)
  # with no altExps, it gets SingleCellExperiment's name
  altExp(es) <- NULL
  expect_equal(altExpNames(es), character(0))
  altExp(es, dependents = "keep") <- adt
  expect_equal(altExpNames(es), "unnamed1")
})
