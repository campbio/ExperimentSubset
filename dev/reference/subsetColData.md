# Accessor method for colData from subsets in ExperimentSubset objects

Get `colData` from a subset.

Set `colData` to a subset.

## Usage

``` r
subsetColData(x, subsetName, parentColData = TRUE)

subsetColData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetSummarizedExperiment'
subsetColData(x, subsetName, parentColData = TRUE)

# S4 method for class 'SubsetSummarizedExperiment'
subsetColData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetRangedSummarizedExperiment'
subsetColData(x, subsetName, parentColData = TRUE)

# S4 method for class 'SubsetRangedSummarizedExperiment'
subsetColData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetSingleCellExperiment'
subsetColData(x, subsetName, parentColData = TRUE)

# S4 method for class 'SubsetSingleCellExperiment'
subsetColData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetTreeSummarizedExperiment'
subsetColData(x, subsetName, parentColData = TRUE)

# S4 method for class 'SubsetTreeSummarizedExperiment'
subsetColData(x, subsetName, unlink = FALSE) <- value

# S4 method for class 'SubsetSpatialExperiment'
subsetColData(x, subsetName, parentColData = TRUE)

# S4 method for class 'SubsetSpatialExperiment'
subsetColData(x, subsetName, unlink = FALSE) <- value
```

## Arguments

- x:

  `ExperimentSubset` Input `ExperimentSubset` object.

- subsetName:

  `character(1)` Name of the subset to set `colData` to.

- parentColData:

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
  `colData(x, subsetName = "name", unlink = TRUE)$column <- values`: the
  same with `subsetColData()` is an error, as R also passes `unlink` to
  the getter, which doesn't take it. Default `FALSE`.

- value:

  Input `DataFrame` to store; a `data.frame` is converted to one, and
  `NULL` removes the subset's own `colData` columns. Its rownames must
  be `NULL` or the subset's column names, in the same order; other
  rownames are an error. Use `subsetColnames<-` to rename columns.

## Value

The `colData` from input object.

Input object with `colData` stored.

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
subsetColData(es, "subset1")
#> DataFrame with 10 rows and 11 columns
#>                      nGene      nUMI    orig.ident hash_maxID hash_secondID
#>                  <integer> <numeric>      <factor>   <factor>      <factor>
#> TTAGTTCTCGTAGGAG       530      1049 SeuratProject     KG1_C         THP1_C
#> GGCTGGTGTCTCGTTC      3340     11522 SeuratProject     K562_A        K562_C
#> TCGCGTTGTTAAGTAG      2511      7012 SeuratProject     K562_A        K562_B
#> GGATGTTGTAGGCATG      3028      8012 SeuratProject     HEK_B         THP1_C
#> AATCGGTTCTGATACG       685      1066 SeuratProject     KG1_B         THP1_C
#> GTTCTCGGTATGAAAC      3206      7977 SeuratProject     HEK_B         K562_B
#> TCCACACTCTTTAGTC      2973      9170 SeuratProject     K562_B        KG1_A 
#> GCGCAGTAGATGCGAC       322       375 SeuratProject     HEK_C         THP1_B
#> CGGACACTCAAGAAGT      2866      8050 SeuratProject     K562_C        THP1_C
#> TGACTTTGTCGCGAAA      1791      3734 SeuratProject     KG1_B         HEK_A 
#>                  hash_margin hto_classification hto_classification_global
#>                    <numeric>           <factor>                  <factor>
#> TTAGTTCTCGTAGGAG    0.675363      KG1_C                          Singlet 
#> GGCTGGTGTCTCGTTC    2.116550      K562_A_K562_C                  Doublet 
#> TCGCGTTGTTAAGTAG    2.332660      K562_A                         Singlet 
#> GGATGTTGTAGGCATG    2.496857      HEK_B                          Singlet 
#> AATCGGTTCTGATACG    0.804983      KG1_B                          Singlet 
#> GTTCTCGGTATGAAAC    2.796861      HEK_B                          Singlet 
#> TCCACACTCTTTAGTC    2.689577      K562_B                         Singlet 
#> GCGCAGTAGATGCGAC    0.501198      Negative                       Negative
#> CGGACACTCAAGAAGT    3.159395      K562_C                         Singlet 
#> TGACTTTGTCGCGAAA    0.764383      KG1_B                          Singlet 
#>                   hash_ID    ident doublet_true_labels
#>                  <factor> <factor>         <character>
#> TTAGTTCTCGTAGGAG KG1_C    Singlet              Singlet
#> GGCTGGTGTCTCGTTC Doublet  Doublet              Doublet
#> TCGCGTTGTTAAGTAG K562_A   Singlet              Singlet
#> GGATGTTGTAGGCATG HEK_B    Singlet              Singlet
#> AATCGGTTCTGATACG KG1_B    Singlet              Singlet
#> GTTCTCGGTATGAAAC HEK_B    Singlet              Singlet
#> TCCACACTCTTTAGTC K562_B   Singlet              Singlet
#> GCGCAGTAGATGCGAC Negative Negative            Negative
#> CGGACACTCAAGAAGT K562_C   Singlet              Singlet
#> TGACTTTGTCGCGAAA KG1_B    Singlet              Singlet
```
