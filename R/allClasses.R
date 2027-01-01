setClassUnion("NullOrCharacter", c("NULL", "character"))
setClassUnion("NullOrNumeric", c("NULL", "numeric"))

#' An S4 class to manage subset representation.
#'
#' Used inside the \code{Subset*} classes; not for direct use.
#' @keywords internal
#' @slot subsetName \code{character(1)} Name of the subset.
#' @slot rowIndices \code{vector("numeric")} Indices of the rows to include in
#'   the subset.
#' @slot colIndices \code{vector("numeric")} Indices of the columns to include
#'   in the subset.
#' @slot parentAssay \code{character(1)} Name of the parent of this subset.
#' @slot internalAssay \code{SummarizedExperiment} An internal experiment object
#'   to store additional subset data.
#' @slot altExpName \code{character(1)} or \code{NULL}. For a subset made
#'   with \code{createSubset(altExp =)}, the name of the altExp whose
#'   features its rows index; \code{NULL} for other subsets (ADR 0007).
#' @slot ownsParent \code{logical(1)}. \code{TRUE} when the subset stores,
#'   as its own assay, the data its \code{parentAssay} names, as that data
#'   is gone from where \code{parentAssay} points; \code{NA} when not
#'   recorded (ADR 0008).
#' @slot ownsRows \code{logical(1)}. \code{TRUE} when the rows of a subset
#'   made with \code{createSubset(altExp =)} are no longer that altExp's,
#'   which is gone, but those of \code{internalAssay}, which stores all that
#'   the subset saw of it; \code{rowIndices} are then \code{1:n} (ADR 0011).
#' @import methods
.AssaySubset <- setClass(
  "AssaySubset",
  slots = representation(
    subsetName = "character",
    rowIndices = "NullOrNumeric",
    colIndices = "NullOrNumeric",
    parentAssay = "NullOrCharacter",
    internalAssay = "ANY",
    altExpName = "NullOrCharacter",
    ownsParent = "logical",
    ownsRows = "logical"
  ),
  prototype = prototype(ownsParent = FALSE, ownsRows = FALSE),
  validity = function(object) {
    if (length(.ownsParentSlot(object)) != 1)
      return("'ownsParent' must be TRUE, FALSE or NA.")
    ownsRows <- .ownsRows(object)
    if (!isTRUE(ownsRows) && !isFALSE(ownsRows))
      return("'ownsRows' must be TRUE or FALSE.")
    if (ownsRows && is.null(.rootAltExp(object)))
      return("'ownsRows' needs an 'altExpName'.")
    TRUE
  }
)

#' An S4 class for \code{SummarizedExperiment} objects with added support for
#'   subsets.
#' @slot subsets A list of \code{AssaySubset} objects.
#' @exportClass SubsetSummarizedExperiment
#' @import methods
#' @importClassesFrom SummarizedExperiment SummarizedExperiment
.SubsetSummarizedExperiment <- setClass(
  Class = "SubsetSummarizedExperiment",
  slots = representation(subsets = "SimpleList"),
  prototype = prototype(subsets = SimpleList()),
  contains = "SummarizedExperiment"
)

#' An S4 class for \code{RangedSummarizedExperiment} objects with added support
#' for subsets.
#' @slot subsets A list of \code{AssaySubset} objects.
#' @exportClass SubsetRangedSummarizedExperiment
#' @import methods
#' @importClassesFrom SummarizedExperiment RangedSummarizedExperiment
.SubsetRangedSummarizedExperiment <- setClass(
  Class = "SubsetRangedSummarizedExperiment",
  slots = representation(subsets = "SimpleList"),
  prototype = prototype(subsets = SimpleList()),
  contains = "RangedSummarizedExperiment"
)

#' An S4 class for \code{SingleCellExperiment} objects with added support for
#'   subsets.
#' @slot subsets A list of \code{AssaySubset} objects.
#' @exportClass SubsetSingleCellExperiment
#' @import methods
#' @importClassesFrom SingleCellExperiment SingleCellExperiment
.SubsetSingleCellExperiment <- setClass(
  Class = "SubsetSingleCellExperiment",
  slots = representation(subsets = "SimpleList"),
  prototype = prototype(subsets = SimpleList()),
  contains = "SingleCellExperiment"
)

#' An S4 class for \code{TreeSummarizedExperiment} objects with added support
#' for subsets.
#' @slot subsets A list of \code{AssaySubset} objects.
#' @exportClass SubsetTreeSummarizedExperiment
#' @import methods
#' @importClassesFrom TreeSummarizedExperiment TreeSummarizedExperiment
.SubsetTreeSummarizedExperiment <- setClass(
  Class = "SubsetTreeSummarizedExperiment",
  slots = representation(subsets = "SimpleList"),
  prototype = prototype(subsets = SimpleList()),
  contains = "TreeSummarizedExperiment"
)

#' An S4 class for \code{SpatialExperiment} objects with added support for
#'   subsets.
#' @slot subsets A list of \code{AssaySubset} objects.
#' @exportClass SubsetSpatialExperiment
#' @import methods
#' @importClassesFrom SpatialExperiment SpatialExperiment
.SubsetSpatialExperiment <- setClass(
  Class = "SubsetSpatialExperiment",
  slots = representation(subsets = "SimpleList"),
  prototype = prototype(subsets = SimpleList()),
  contains = "SpatialExperiment"
)

#' The class of every ExperimentSubset object
#'
#' A virtual class that the five \code{Subset*} classes extend:
#' \code{\linkS4class{SubsetSummarizedExperiment}},
#' \code{\linkS4class{SubsetRangedSummarizedExperiment}},
#' \code{\linkS4class{SubsetSingleCellExperiment}},
#' \code{\linkS4class{SubsetTreeSummarizedExperiment}} and
#' \code{\linkS4class{SubsetSpatialExperiment}}. Use
#' \code{is(x, "ExperimentSubset")} to test whether \code{x} is an
#' \code{ExperimentSubset} object, whichever class it extends. A
#' \code{SubsetSpatialExperiment}, for example, is not a
#' \code{SubsetSingleCellExperiment}, though it extends
#' \code{SingleCellExperiment}.
#'
#' The class is virtual, so there are no objects of the class itself. Create
#' an \code{ExperimentSubset} object with \code{\link{ExperimentSubset}()}.
#' @name ExperimentSubset-class
#' @aliases ExperimentSubset-class
#' @exportClass ExperimentSubset
#' @examples
#' # simulate counts for 10 genes in 20 spots
#' set.seed(1)
#' values <- rpois(200, lambda = 5)
#' counts <- matrix(values, nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("spot", 1:20)
#'
#' # make a SpatialExperiment from the counts
#' spe <- SpatialExperiment(assays = list(counts = counts))
#'
#' # convert it to an ExperimentSubset object
#' es <- ExperimentSubset(spe)
#'
#' # es is an ExperimentSubset: TRUE
#' is(es, "ExperimentSubset")
#'
#' # but not a SubsetSingleCellExperiment, though it extends
#' # SingleCellExperiment: FALSE
#' is(es, "SubsetSingleCellExperiment")
#'
#' # the SpatialExperiment it was made from is not an ExperimentSubset: FALSE
#' is(spe, "ExperimentSubset")
setClassUnion(
  "ExperimentSubset",
  c(
    "SubsetSummarizedExperiment",
    "SubsetRangedSummarizedExperiment",
    "SubsetSingleCellExperiment",
    "SubsetTreeSummarizedExperiment",
    "SubsetSpatialExperiment"
  )
)

# The classes that R/SubsetMethods.R defines the shared methods for: all
# five, and the three that extend SingleCellExperiment for the altExp and
# reducedDim methods. A new Subset* class goes here as well as in the union
.esClasses <- c(
  "SubsetSummarizedExperiment",
  "SubsetRangedSummarizedExperiment",
  "SubsetSingleCellExperiment",
  "SubsetTreeSummarizedExperiment",
  "SubsetSpatialExperiment"
)
.esSCEClasses <- c(
  "SubsetSingleCellExperiment",
  "SubsetTreeSummarizedExperiment",
  "SubsetSpatialExperiment"
)
