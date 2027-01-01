# Store a standalone experiment object back into a subset

Stores what a tool added to an object returned by `getSubsetExperiment`:
new assays, rowData and colData columns, reducedDims, altExps and
metadata.

## Usage

``` r
setSubsetExperiment(x, subsetName, value, unlink = FALSE, dependents = "error")

# S4 method for class 'SubsetSummarizedExperiment'
setSubsetExperiment(x, subsetName, value, unlink = FALSE, dependents = "error")

# S4 method for class 'SubsetRangedSummarizedExperiment'
setSubsetExperiment(x, subsetName, value, unlink = FALSE, dependents = "error")

# S4 method for class 'SubsetSingleCellExperiment'
setSubsetExperiment(x, subsetName, value, unlink = FALSE, dependents = "error")

# S4 method for class 'SubsetTreeSummarizedExperiment'
setSubsetExperiment(x, subsetName, value, unlink = FALSE, dependents = "error")

# S4 method for class 'SubsetSpatialExperiment'
setSubsetExperiment(x, subsetName, value, unlink = FALSE, dependents = "error")
```

## Arguments

- x:

  Input `ExperimentSubset` object.

- subsetName:

  `character(1)` The name of the subset.

- value:

  An object of the main object's class (not a subclass or a parent
  class) with the subset's dimensions and the subset's row and column
  names, in the same order. A tool that drops rows or columns is
  followed by `createSubset` instead. Every assay of `value`, and of its
  altExps, needs a name that is not empty or `NA`.

- unlink:

  `TRUE`, `FALSE` or a character vector of `assay` and column names.
  Store assays, and rowData and colData columns, of `value` that have
  the name of one linked from the subset's parent but different values,
  as with `setSubsetAssay`: with `TRUE`, every such assay and column;
  with a character vector, only those it names. A name applies to an
  assay, a rowData column and a colData column of that name. An assay of
  an altExp is named `"altExpName/assayName"`, such as `"ADT/counts"`.
  Any other such assay or column is an error, and nothing is stored. A
  message names each one that is unlinked. Names that are not linked, or
  unchanged, are ignored, so `unlink = "decontXcounts"` stores a changed
  `decontXcounts` but stops if `counts` was changed too. Default
  `FALSE`.

- dependents:

  `"error"`, `"keep"` or `"remove"`: what happens to the subsets made
  from an assay that `value` no longer has, of the subset or of an
  altExp it stores. See
  [`removeSubset`](https://campbio.github.io/ExperimentSubset/dev/reference/removeSubset.md).
  Default `"error"`.

## Value

Updated `ExperimentSubset` object. Linked assays that are in `value`
hold the same values as what the subset sees (whatever their dimnames,
type or class) are not stored, and neither are linked rowData and
colData columns with the same values (see
[`ExperimentSubset-rowData-colData`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-rowData-colData.md)).
Those missing from `value` stay linked. altExps are stored as `altExp<-`
stores them (see
[`ExperimentSubset-altExp`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-altExp.md)):
only the assays and data that differ from a linked altExp, and a linked
altExp missing from `value` stays linked. Everything else in `value`
replaces the subset's own data: an own assay, reducedDim, altExp or
column that `value` no longer has is removed from the subset; for an
assay another subset was made from, see `dependents`. A subset that
holds its own copy of the assay it was made from, once that is gone from
its parent, such as one kept with `dependents = "keep"`, can't remove
it: that is an error, and nothing is stored. Nothing else is stored: not
row ranges, row and column trees, spatial coordinates, images,
`colPairs`, `rowPairs` or `mainExpName`.

## Examples

``` r
data(sce_chcl, package = "scds")
es <- ExperimentSubset(sce_chcl)
es <- createSubset(es, "subset1", rows = 1:100, cols = 1:50)
subset1 <- getSubsetExperiment(es, "subset1")
# add a reducedDim and a colData column to the standalone object
reducedDim(subset1, "random") <- matrix(rnorm(100), nrow = 50)
subset1$group <- rep(c("a", "b"), 25)
# and store them in the subset
es <- setSubsetExperiment(es, "subset1", subset1)
reducedDimNames(es, subsetName = "subset1")
#> [1] "random"
```
