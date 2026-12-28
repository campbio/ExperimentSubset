# Defunct: spatialData of subsets in ExperimentSubset objects

`subsetSpatialData()`, `spatialData(x, subsetName =)` and
`subsetSpatialData<-` are defunct, because `spatialData()` and
`spatialData<-` are deprecated in SpatialExperiment, which now keeps
these columns in `colData`. Use `subsetColData(x, subsetName)` to get
them, which returns all of the subset's colData columns, with
`parentColData = TRUE` to include the main object's, and
`colData(x, subsetName = "name")$column <- values` to add a column to a
subset. `spatialData(x)` without `subsetName` is SpatialExperiment's
method, unchanged.

## Usage

``` r
subsetSpatialData(x, subsetName, parentSpatialData)

subsetSpatialData(x, subsetName) <- value

# S4 method for class 'SubsetSpatialExperiment'
subsetSpatialData(x, subsetName, parentSpatialData)

# S4 method for class 'SubsetSpatialExperiment'
spatialData(x, ...)

# S4 method for class 'SubsetSpatialExperiment'
subsetSpatialData(x, subsetName) <- value
```

## Arguments

- x:

  `ExperimentSubset` Input `ExperimentSubset` object.

- subsetName:

  Ignored: these are defunct.

- parentSpatialData:

  Ignored: the getters are defunct.

- value:

  Ignored: the setter is defunct.

- ...:

  For `spatialData()`: with `subsetName`, ignored, as the method is
  defunct. Without `subsetName`, all arguments are passed on to the
  `SpatialExperiment` method.

## Value

None: these fail with an error.

## See also

[`subsetColData`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColData.md)
