# rowData and colData of subsets in ExperimentSubset objects

Get or set the `rowData` or `colData` of a subset by naming it with
`subsetName`. Without `subsetName`, these methods act on the main
object, as for the class `x` extends.

A subset sees the columns of the main object, then those of each subset
it was made from, directly or through other subsets, then its own. The
columns of its parents are linked, as assays are: they are looked up at
each read, so a change to them is seen in the subset, and they aren't
stored again. A column hides those of the same name from further up. The
rowData of a subset made with `createSubset(altExp =)` is that altExp's,
as its rows are the altExp's features.

To add one column, use
`colData(x, subsetName = "name")$column <- values`. When setting a
subset's data:

- A linked column with the same values isn't stored. The names of the
  values don't matter, nor whether they are integer or double, or an
  `Rle` or a plain vector. A factor and a character vector do differ.

- A linked column with other values is an error, unless `unlink` allows
  it. The subset then stores its own, with a message, and the subsets
  made from it see that one.

- A linked column that `value` doesn't have stays linked. So it can't be
  removed in a subset, and renaming it stores a copy under the new name.

- The subset's own columns are replaced by those in `value`. Setting one
  to `NULL` removes it, and a linked column of that name is seen again.

- Changes to the metadata of a linked column (its row of `mcols()`)
  aren't stored.

The `sample_id` of a `SpatialExperiment` is always the main object's,
and changing it in a subset is an error, even with `unlink`.

## Usage

``` r
# S4 method for class 'SubsetSummarizedExperiment'
rowData(x, use.names = TRUE, ...)

# S4 method for class 'SubsetSummarizedExperiment'
colData(x, ...)

# S4 method for class 'SubsetSummarizedExperiment'
rowData(x, ...) <- value

# S4 method for class 'SubsetSummarizedExperiment,ANY'
colData(x, ...) <- value

# S4 method for class 'SubsetSummarizedExperiment,DataFrame'
colData(x, ...) <- value

# S4 method for class 'SubsetSummarizedExperiment,NULL'
colData(x, ...) <- value

# S4 method for class 'SubsetSummarizedExperiment,data.frame'
colData(x, ...) <- value

# S4 method for class 'SubsetRangedSummarizedExperiment'
rowData(x, use.names = TRUE, ...)

# S4 method for class 'SubsetRangedSummarizedExperiment'
colData(x, ...)

# S4 method for class 'SubsetRangedSummarizedExperiment'
rowData(x, ...) <- value

# S4 method for class 'SubsetRangedSummarizedExperiment,ANY'
colData(x, ...) <- value

# S4 method for class 'SubsetRangedSummarizedExperiment,DataFrame'
colData(x, ...) <- value

# S4 method for class 'SubsetRangedSummarizedExperiment,NULL'
colData(x, ...) <- value

# S4 method for class 'SubsetRangedSummarizedExperiment,data.frame'
colData(x, ...) <- value

# S4 method for class 'SubsetSingleCellExperiment'
rowData(x, use.names = TRUE, ...)

# S4 method for class 'SubsetSingleCellExperiment'
colData(x, ...)

# S4 method for class 'SubsetSingleCellExperiment'
rowData(x, ...) <- value

# S4 method for class 'SubsetSingleCellExperiment,ANY'
colData(x, ...) <- value

# S4 method for class 'SubsetSingleCellExperiment,DataFrame'
colData(x, ...) <- value

# S4 method for class 'SubsetSingleCellExperiment,NULL'
colData(x, ...) <- value

# S4 method for class 'SubsetSingleCellExperiment,data.frame'
colData(x, ...) <- value

# S4 method for class 'SubsetTreeSummarizedExperiment'
rowData(x, use.names = TRUE, ...)

# S4 method for class 'SubsetTreeSummarizedExperiment'
colData(x, ...)

# S4 method for class 'SubsetTreeSummarizedExperiment'
rowData(x, ...) <- value

# S4 method for class 'SubsetTreeSummarizedExperiment,ANY'
colData(x, ...) <- value

# S4 method for class 'SubsetTreeSummarizedExperiment,DataFrame'
colData(x, ...) <- value

# S4 method for class 'SubsetTreeSummarizedExperiment,NULL'
colData(x, ...) <- value

# S4 method for class 'SubsetTreeSummarizedExperiment,data.frame'
colData(x, ...) <- value

# S4 method for class 'SubsetSpatialExperiment'
rowData(x, use.names = TRUE, ...)

# S4 method for class 'SubsetSpatialExperiment'
colData(x, ...)

# S4 method for class 'SubsetSpatialExperiment'
rowData(x, ...) <- value

# S4 method for class 'SubsetSpatialExperiment,ANY'
colData(x, ...) <- value

# S4 method for class 'SubsetSpatialExperiment,DataFrame'
colData(x, ...) <- value

# S4 method for class 'SubsetSpatialExperiment,NULL'
colData(x, ...) <- value

# S4 method for class 'SubsetSpatialExperiment,data.frame'
colData(x, ...) <- value
```

## Arguments

- x:

  An `ExperimentSubset` object.

- use.names:

  `logical(1)` Whether the `rowData` returned has row names. Default
  `TRUE`.

- ...:

  `subsetName`

  : `character(1)` Name of the subset whose data to get or set. Leave it
    out for the main object's.

  `parentRowData`

  : `logical(1)` For `rowData()` of a subset, whether to include the
    linked columns of its parents; `FALSE` gives only the subset's own.
    Default `TRUE`.

  `parentColData`

  : `logical(1)` The same for `colData()`. Default `TRUE`.

  `unlink`

  : For `rowData<-` and `colData<-` with `subsetName`: `TRUE`, `FALSE`
    or a character vector of column names. Store columns of `value` that
    have the name of a linked column but other values: with `TRUE`,
    every such column; with names, only those. Any other such column is
    an error, and nothing is stored. A message names each column that is
    unlinked. Default `FALSE`. Any other value is an error without
    `subsetName`.

  Without `subsetName`, other arguments are passed on to the method of
  the class `x` extends.

- value:

  A `DataFrame` with one row per row (`rowData<-`) or column
  (`colData<-`) of the subset or the main object, or `NULL` to remove
  all columns, or all of the subset's own (a `SpatialExperiment` keeps
  its `sample_id` column). For a subset, a `data.frame` is also accepted
  and converted to a `DataFrame`; for the main object, `colData<-` with
  a `data.frame` is an error. For a subset, the rownames of `value` must
  be `NULL` or the subset's row names (`rowData<-`) or column names
  (`colData<-`), in the same order.

## Value

`rowData()` and `colData()` return a `DataFrame`. The setters return `x`
with the data set.

## See also

[`subsetRowData`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowData.md),
[`subsetColData`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColData.md),
[`rowData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
[`colData`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)

## Examples

``` r
# an object with 10 genes and 20 cells
set.seed(1)
counts <- matrix(rpois(200, lambda = 5), nrow = 10)
rownames(counts) <- paste0("gene", 1:10)
colnames(counts) <- paste0("cell", 1:20)
es <- ExperimentSubset(list(counts = counts))
# a sample label for every cell of the main object
es$sample <- rep(c("A", "B"), each = 10)
# a subset of the first 5 genes and the first 8 cells
es <- createSubset(es, subsetName = "first", rows = 1:5, cols = 1:8)
# a cluster label for each of the subset's 8 cells
colData(es, subsetName = "first")$cluster <- rep(1:2, times = 4)
# the main object's columns, linked, then the subset's own
colData(es, subsetName = "first")
#> DataFrame with 8 rows and 2 columns
#>            sample   cluster
#>       <character> <integer>
#> cell1           A         1
#> cell2           A         2
#> cell3           A         1
#> cell4           A         2
#> cell5           A         1
#> cell6           A         2
#> cell7           A         1
#> cell8           A         2
# only the subset's own columns
colData(es, subsetName = "first", parentColData = FALSE)
#> DataFrame with 8 rows and 1 column
#>         cluster
#>       <integer>
#> cell1         1
#> cell2         2
#> cell3         1
#> cell4         2
#> cell5         1
#> cell6         2
#> cell7         1
#> cell8         2
# other values for a linked column need unlink
colData(es, subsetName = "first", unlink = "sample")$sample <- "C"
#> Subset 'first' now stores its own 'sample', unlinked from the colData of the main object.
colData(es, subsetName = "first")
#> DataFrame with 8 rows and 2 columns
#>            sample   cluster
#>       <character> <integer>
#> cell1           C         1
#> cell2           C         2
#> cell3           C         1
#> cell4           C         2
#> cell5           C         1
#> cell6           C         2
#> cell7           C         1
#> cell8           C         2
# the main object's column is unchanged
es$sample
#>  [1] "A" "A" "A" "A" "A" "A" "A" "A" "A" "A" "B" "B" "B" "B" "B" "B" "B" "B" "B"
#> [20] "B"
# without its own column, the subset sees the linked one again
colData(es, subsetName = "first")$sample <- NULL
colData(es, subsetName = "first")
#> DataFrame with 8 rows and 2 columns
#>            sample   cluster
#>       <character> <integer>
#> cell1           A         1
#> cell2           A         2
#> cell3           A         1
#> cell4           A         2
#> cell5           A         1
#> cell6           A         2
#> cell7           A         1
#> cell8           A         2
```
