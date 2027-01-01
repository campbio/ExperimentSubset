# Accessor method for rowData from subsets in ExperimentSubset objects

Get `rowData` from a subset.

Set `rowData` to a subset.

## Usage

``` r
subsetRowData(x, subsetName, parentRowData = TRUE)

subsetRowData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetSummarizedExperiment'
subsetRowData(x, subsetName, parentRowData = TRUE)

# S4 method for class 'SubsetSummarizedExperiment'
subsetRowData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetRangedSummarizedExperiment'
subsetRowData(x, subsetName, parentRowData = TRUE)

# S4 method for class 'SubsetRangedSummarizedExperiment'
subsetRowData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetSingleCellExperiment'
subsetRowData(x, subsetName, parentRowData = TRUE)

# S4 method for class 'SubsetSingleCellExperiment'
subsetRowData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetTreeSummarizedExperiment'
subsetRowData(x, subsetName, parentRowData = TRUE)

# S4 method for class 'SubsetTreeSummarizedExperiment'
subsetRowData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetSpatialExperiment'
subsetRowData(x, subsetName, parentRowData = TRUE)

# S4 method for class 'SubsetSpatialExperiment'
subsetRowData(x, subsetName, unlink = FALSE) <- value
```

## Arguments

- x:

  `ExperimentSubset` Input `ExperimentSubset` object.

- subsetName:

  `character(1)` Name of the subset to set `rowData` to.

- parentRowData:

  `logical(1)` Whether to include the linked columns of the main object
  and of the subsets this one was made from, before its own. A column
  hides those of the same name from further up. `FALSE` gives only the
  subset's own columns. Default `TRUE`.

- unlink:

  `TRUE`, `FALSE` or a character vector of column names. Store columns
  of `value` that have the name of a linked column but other values:
  with `TRUE`, every such column; with names, only those. Any other such
  column is an error, and nothing is stored. A message names each column
  that is unlinked. To change one column, use
  `rowData(x, subsetName = "name", unlink = TRUE)$column <- values`: the
  same with `subsetRowData()` is an error, as R also passes `unlink` to
  the getter, which doesn't take it. Default `FALSE`.

- value:

  Input `DataFrame` to store; a `data.frame` is converted to one, and
  `NULL` removes the subset's own `rowData` columns. Its rownames must
  be `NULL` or the subset's row names, in the same order; other rownames
  are an error, since rows are matched by position. To store a table
  with other rownames, such as gene IDs for rows named by symbol, put
  its rows in the subset's order and set `rownames(value) <- NULL`
  first.

## Value

The `rowData` from input object.

Input object with `rowData` stored.

## See also

[`ExperimentSubset-rowData-colData`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-rowData-colData.md),
on linked columns and how setting them works.

## Examples

``` r
data(sce_chcl, package = "scds")
es <- ExperimentSubset(sce_chcl)
es <- createSubset(es,
"subset1",
rows = c(10,11,50,56,98,99,102,105,109, 200),
cols = c(20,21,40,45,90,99,100,123,166,299),
parentAssay = "counts")
subsetRowData(es, "subset1")
#> DataFrame with 10 rows and 1 column
#>                        gene
#>                 <character>
#> OPCML                 OPCML
#> RP11-338K17.8 RP11-338K17.8
#> RP11-770J1.3   RP11-770J1.3
#> NPSR1                 NPSR1
#> AC060835.1       AC060835.1
#> GABRA2               GABRA2
#> PRDM16               PRDM16
#> CAB39                 CAB39
#> LYRM1                 LYRM1
#> RP1-178F10.3   RP1-178F10.3
```
