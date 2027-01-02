#' @title Subset creation method for ExperimentSubset objects
#' @description Create a subset from an already available \code{assay} in the
#'   input \code{ExperimentSubset} object by specifying the rows and columns to
#'   include in the subset.
#' @param x \code{ExperimentSubset} Specify the object from which a subset
#'   should be created. Use \code{ExperimentSubset()} first to convert another
#'   experiment object.
#' @param subsetName \code{character(1)} Specify the name of the subset to
#'   create. It must differ from the names of existing subsets and assays,
#'   and can't contain \code{"/"}. It can be the name of what a subset was
#'   made from and now stores its own copy of, as \code{dependents = "keep"}
#'   leaves it (see \code{\link{removeSubset}}): that subset keeps reading
#'   its own copy. If that data is gone and the subset has no copy, as in
#'   some objects saved by older versions, the name is refused.
#' @param rows \code{numeric} or \code{character} vector. Specify the rows to
#'   include in this subset. If \code{missing} or \code{NULL}, all rows are
#'   included in the subset. Default \code{NULL}.
#' @param cols \code{numeric} or \code{character} vector. Specify the columns
#'   to include in this subset. If \code{missing} or \code{NULL}, all columns
#'   are included in the subset. Default \code{NULL}.
#' @param parentAssay \code{character(1)} Specify the parent \code{assay} of the
#'   subset: the name of a main \code{assay}, of a subset, or of an assay seen
#'   in a subset written as \code{"subset/assay"}. If \code{NULL}, the first
#'   available main \code{assay} will be marked as parent. Default
#'   \code{NULL}. With \code{altExp}, it names an assay of that altExp
#'   instead; see the section below.
#' @param altExp \code{character(1)} or \code{NULL}. The name of an
#'   alternative experiment (altExp) of the main object, such as
#'   \code{"ADT"}, to make the subset from: \code{rows} then pick its
#'   features. Only for the classes that extend \code{SingleCellExperiment}.
#'   If \code{NULL}, the subset is made from the main object's features.
#'   Default \code{NULL}.
#' @section Subsets made from an altExp:
#'   With \code{altExp = "ADT"}, the subset's rows are features of the
#'   altExp \code{"ADT"}, such as some of its proteins, and its columns are
#'   cells, as for any subset. \code{parentAssay} names an assay of the
#'   altExp, as the main object or a subset sees it:
#'   \itemize{
#'     \item \code{NULL} or \code{"counts"}: the first assay, or the assay
#'       \code{counts}, of the main object's altExp. \code{cols} pick the
#'       main object's cells.
#'     \item \code{"clean"} or \code{"clean/clr"}: the first assay, or the
#'       assay \code{clr}, of the altExp as subset \code{clean} sees it,
#'       with the assays \code{clean} stores in it. \code{cols} pick
#'       \code{clean}'s cells.
#'   }
#'   \code{rows} pick the altExp's features, by position or name. The
#'   subset sees every assay of the altExp as its parent does, linked and
#'   cut to its rows and cells, and stores its own with
#'   \code{setSubsetAssay()}, with the usual \code{unlink} rules. Its
#'   rowData links to the altExp's in the same way, and its colData to that
#'   of the main object and of the subsets it was made from.
#'   \code{getSubsetExperiment()} returns an object of the altExp's class.
#'   Subsets made from it, without \code{altExp}, pick its rows and cells.
#'   It doesn't see the main object's altExps. A row tree doesn't apply to
#'   it; column trees and spatial data are read at its cells.
#'
#'   Changes to the altExp carry along: renaming it, on the main object or
#'   in the subset it was made from, renames what the subset records; if it
#'   gets other rows, the subset keeps the features whose names remain; if
#'   it is removed, the subset and those made from it are dropped, with a
#'   warning. If the assay the subset was made from goes, it behaves as for
#'   a main assay: storing a subset's view of the altExp without that assay
#'   is an error, and a change to the main object's altExp that drops it
#'   leaves the subset without its parent assay.
#' @return An \code{ExperimentSubset} object that now contains the newly created
#'   subset.
#' @rdname createSubset
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' es
#'
#' # an object with 10 genes and 20 cells
#' set.seed(1)
#' counts <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("cell", 1:20)
#' es <- ExperimentSubset(list(counts = counts))
#' # counts of 4 proteins in the same cells, as the altExp "ADT"
#' adtCounts <- matrix(rpois(80, lambda = 20), nrow = 4)
#' rownames(adtCounts) <- c("CD3", "CD4", "CD8", "Isotype")
#' altExp(es, "ADT") <- SingleCellExperiment(list(counts = adtCounts))
#' # a subset of the first 12 cells
#' es <- createSubset(es, subsetName = "clean", cols = 1:12)
#' # a subset of clean's cells without the isotype control
#' es <- createSubset(es, subsetName = "clean.antibodies",
#'                    rows = c("CD3", "CD4", "CD8"),
#'                    parentAssay = "clean", altExp = "ADT")
#' dim(assay(es, "clean.antibodies"))
#' subsetParent(es, "clean.antibodies")
setGeneric(
  name = "createSubset",
  # no braces, so createSubset stays a standardGeneric
  # nolint start: brace_linter.
  def = function(x,
                 subsetName,
                 rows = NULL,
                 cols = NULL,
                 parentAssay = NULL,
                 altExp = NULL)
    standardGeneric("createSubset"),
  # nolint end
  signature = "x"
)

#' @title Name retrieval method for all subset assays in ExperimentSubset
#'   objects
#' @description Retrieves the names of all the subsets as well as the subset
#'   assays.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} If given, list the assays seen in
#'   this subset instead: its own assays and those linked from its parent.
#'   Default \code{NULL}.
#' @return A \code{vector} containing the names of the subsets followed by
#'   each assay stored in a subset as \code{"subset/assay"}, or, with
#'   \code{subsetName}, the names of the assays seen in that subset.
#' @rdname subsetAssayNames
#' @importMethodsFrom SummarizedExperiment assayNames
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' assay(es, "subset1",
#' subsetAssayName = "subset1pAssay") <- assay(es, "subset1")[,] + 1
#' subsetAssayNames(es)
#' subsetAssayNames(es, subsetName = "subset1")
setGeneric(
  name = "subsetAssayNames",
  def = function(x, subsetName = NULL) {
    standardGeneric("subsetAssayNames")
  }
)

#' @title Get names of only the subsets in ExperimentSubset objects
#' @description Retrieves the names of the available subsets (not the subset
#'   assays) in an \code{ExperimentSubset} object.
#' @param x \code{ExperimentSubset} Specify the input ES object.
#' @return A \code{vector} of subset names.
#' @rdname subsetNames
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' subsetNames(es)
setGeneric(
  name = "subsetNames",
  def = function(x) {
    standardGeneric("subsetNames")
  }
)

#' @title Method for storing new assays inside subsets in ExperimentSubset
#'   objects
#' @description Store a new subset \code{assay} inside a specified subset in the
#'   input \code{ExperimentSubset} object.
#' @param x \code{ExperimentSubset} Specify the input object.
#' @param subsetName \code{character(1)} Specify the name of the existing subset
#'   inside which the new subset \code{assay} should be stored.
#' @param inputMatrix A matrix-like object (for example a \code{matrix} or
#'   \code{dgCMatrix}) to store as an \code{assay} in the subset.
#' @param subsetAssayName \code{character(1)} Specify the name of the new
#'   \code{assay} against the \code{inputMatrix} parameter. It can't contain
#'   \code{"/"}, unless the subset already stores an assay of that name, kept
#'   from the main object. A subset sees its parent's assays as linked assays,
#'   so a name linked from the parent (for example a main \code{assay}) needs
#'   \code{unlink}.
#' @param unlink \code{TRUE}, \code{FALSE} or a character vector of
#'   \code{assay} names. Store the \code{assay} even though the subset sees an
#'   assay of that name linked from its parent: with \code{TRUE}, or with a
#'   character vector that contains \code{subsetAssayName}. The subset, and
#'   subsets made from it, then use this \code{assay} instead, and a message
#'   says what was unlinked; the parent's is unchanged. Default
#'   \code{FALSE}.
#' @return Updated \code{ExperimentSubset} object with the new \code{assay}
#'   stored inside the specified subset.
#' @rdname setSubsetAssay
#' @importMethodsFrom SummarizedExperiment assay<-
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' counts1p <- assay(es, "subset1")
#' counts1p[,] <- counts1p[,] + 1
#' es <- setSubsetAssay(es, "subset1", counts1p, "scaledSubset1")
#' es
setGeneric(
  name = "setSubsetAssay",
  def = function(x,
                 subsetName,
                 inputMatrix,
                 subsetAssayName,
                 unlink = FALSE) {
    standardGeneric("setSubsetAssay")
  },
  signature = "x"
)

#' @title Subset parent hierarchy retrieval method for ExperimentSubset objects
#' @description Retrieves a complete 'subset to parent' link from a specified
#'   subset.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Specify the name of the subset, or an
#'   assay stored in a subset as \code{"subset/assay"}, against which the
#'   'subset to parent link' should be retrieved.
#' @return A \code{list} containing the 'subset to parent' link. For a
#'   subset made with \code{createSubset(altExp =)}, the altExp's assay it
#'   was made from is written as \code{"altExp/assay"}, such as
#'   \code{"ADT/counts"}, or as \code{"subset/altExp/assay"} when it was
#'   made from a subset's view of the altExp; the list then goes on through
#'   the subsets its cells come from.
#' @rdname subsetParent
#' @importMethodsFrom SummarizedExperiment assayNames
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' assay(es, "subset1",
#' subsetAssayName = "subset1pAssay") <- assay(es, "subset1")[,] + 1
#' subsetParent(es, "subset1/subset1pAssay")
setGeneric(
  name = "subsetParent",
  def = function(x, subsetName) {
    standardGeneric("subsetParent")
  }
)

#' @title Method for displaying 'child-parent' link structure of subsets in
#'   ExperimentSubset objects
#' @description The function displays the content of an \code{ExperimentSubset}
#'   object including all available main assays, all subsets and the subset
#'   assays inside these subsets. This function also depicts how and in what
#'   order the subsets in the object are linked with their parents. Moreover,
#'   all supplementary data inside the subsets such as \code{reducedDims} and
#'   \code{altExps} are also displayed against each subset entry. A parent
#'   marked \code{(own copy)}, such as \code{counts (own copy)}, is one
#'   that is gone from where the subset was made, while the subset holds its
#'   own copy of it, as \code{dependents = "keep"} leaves it (see
#'   \code{\link{removeSubset}}).
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @return Prints all the available subset information against the input
#'   \code{ExperimentSubset} object.
#' @rdname subsetSummary
#' @importMethodsFrom SingleCellExperiment altExpNames
#' @importMethodsFrom SummarizedExperiment assayNames
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' assay(es, "subset1",
#' subsetAssayName = "subset1pAssay") <- assay(es, "subset1")[,] + 1
#' subsetSummary(es)
setGeneric(
  name = "subsetSummary",
  def = function(x) {
    standardGeneric("subsetSummary")
  }
)

#' @title Get dimensions of subsets in ExperimentSubset objects
#' @description Retrieves the dimensions of the specified subset in an
#'   \code{ExperimentSubset} object.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to retrieve the
#'   dimensions from.
#' @return A \code{vector} containing the dimensions of the specified subset
#'   i.e. the number of rows and the number of columns in the subset.
#' @rdname subsetDim
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' subsetDim(es, "subset1")
setGeneric(
  name = "subsetDim",
  def = function(x, subsetName) {
    standardGeneric("subsetDim")
  },
  signature = "x"
)

#' @title reducedDimNames
#' @description A wrapper to the \code{reducedDimNames} from
#'   \link[SingleCellExperiment]{reducedDims} method with additional support for
#'   subsets.
#' @param x Input \code{ExperimentSubset} object or any object supported by
#'   \code{reducedDimNames} from \link[SingleCellExperiment]{reducedDims}
#'   method.
#' @param ... Only \code{subsetName}, the name of the subset whose
#'   \code{reducedDimNames} to get, given by name. Leave it out for the main
#'   object's. A subset name by position, or any other argument, is an
#'   error.
#' @return The \code{reducedDimNames} from the specified subset or same as
#'   \code{reducedDimNames} from \link[SingleCellExperiment]{reducedDims} when
#'   \code{subsetName} is \code{missing}.
#' @rdname reducedDimNames
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, "subset1",
#' rows = c(1:50), cols = c(1:20),
#' parentAssay = "counts")
#' # two small reduced dimensions, one row per cell in the subset
#' set.seed(1)
#' pca1 <- matrix(rnorm(40), nrow = 20)
#' pca2 <- matrix(rnorm(40), nrow = 20)
#' reducedDims(es, subsetName = "subset1") <- list(PCA_1 = pca1, PCA_2 = pca2)
#' reducedDimNames(es, subsetName = "subset1")
setGeneric(
  name = "reducedDimNames",
  def = function(x, ...) {
    standardGeneric("reducedDimNames")
  }
)

#' @title Subset count method for ExperimentSubset objects
#' @description Get the total count of the available subsets (excluding subset
#'   assays) in an \code{ExperimentSubset} object.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @return A \code{numeric} value representing the total count of the subsets.
#' @rdname subsetCount
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' subsetCount(es)
setGeneric(
  name = "subsetCount",
  def = function(x) {
    standardGeneric("subsetCount")
  }
)

#' @title Count method for subset assays in ExperimentSubset objects
#' @description Get the count of the total available subsets and the subset
#'   assays inside these subsets in an \code{ExperimentSubset} object.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @return A \code{numeric} value representing the sum of the subset count and
#'   subset assay count.
#' @rdname subsetAssayCount
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' assay(es, "subset1",
#' subsetAssayName = "subset1pAssay") <- assay(es, "subset1")[,] + 1
#' subsetAssayCount(es)
setGeneric(
  name = "subsetAssayCount",
  def = function(x) {
    standardGeneric("subsetAssayCount")
  }
)

#' @title Accessor method for rowData from subsets in ExperimentSubset objects
#' @description Get \code{rowData} from a subset.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get
#'   \code{rowData} from.
#' @param parentRowData \code{logical(1)} Whether to include the linked
#'   columns of the main object and of the subsets this one was made from,
#'   before its own. A column hides those of the same name from further up.
#'   \code{FALSE} gives only the subset's own columns. Default \code{TRUE}.
#' @return The \code{rowData} from input object.
#' @seealso \code{\link{ExperimentSubset-rowData-colData}}, on linked
#'   columns and how setting them works.
#' @rdname subsetRowData
#' @importMethodsFrom SingleCellExperiment rowData
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' subsetRowData(es, "subset1")
setGeneric(
  name = "subsetRowData",
  def = function(x, subsetName, parentRowData = TRUE) {
    standardGeneric("subsetRowData")
  },
  signature = "x"
)

#' @title Accessor method for colData from subsets in ExperimentSubset objects
#' @description Get \code{colData} from a subset.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get
#'   \code{colData} from.
#' @param parentColData \code{logical(1)} Whether to include the linked
#'   columns of the main object and of the subsets this one was made from,
#'   before its own. A column hides those of the same name from further up.
#'   \code{FALSE} gives only the subset's own columns. Default \code{TRUE}.
#' @return The \code{colData} from input object.
#' @seealso \code{\link{ExperimentSubset-rowData-colData}}, on linked
#'   columns and how setting them works.
#' @rdname subsetColData
#' @importMethodsFrom SingleCellExperiment colData
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' subsetColData(es, "subset1")
setGeneric(
  name = "subsetColData",
  def = function(x, subsetName, parentColData = TRUE) {
    standardGeneric("subsetColData")
  },
  signature = "x"
)

#' @title Setter method for colData to subsets in ExperimentSubset objects
#' @description Set \code{colData} to a subset.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to set
#'   \code{colData} to.
#' @param value Input \code{DataFrame} to store; a \code{data.frame} is
#'   converted to one, and \code{NULL} removes the subset's own
#'   \code{colData} columns. Its rownames must be \code{NULL} or the
#'   subset's column names, in the same order; other rownames are an error.
#'   Use \code{subsetColnames<-} to rename columns.
#' @param unlink \code{TRUE}, \code{FALSE} or a character vector of column
#'   names. Store columns of \code{value} that have the name of a linked
#'   column but other values: with \code{TRUE}, every such column; with
#'   names, only those. Any other such column is an error, and nothing is
#'   stored. A message names each column that is unlinked. To change one
#'   column, use
#'   \code{colData(x, subsetName = "name", unlink = TRUE)$column <- values}:
#'   the same with \code{subsetColData()} is an error, as R also passes
#'   \code{unlink} to the getter, which doesn't take it. Default
#'   \code{FALSE}.
#' @return Input object with \code{colData} stored.
#' @rdname subsetColData
#' @importMethodsFrom SingleCellExperiment colData
#' @export
setGeneric(
  name = "subsetColData<-",
  def = function(x, subsetName, unlink = FALSE, value) {
    standardGeneric("subsetColData<-")
  },
  signature = "x"
)

#' @title Setter method for rowData to subsets in ExperimentSubset objects
#' @description Set \code{rowData} to a subset.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to set
#'   \code{rowData} to.
#' @param value Input \code{DataFrame} to store; a \code{data.frame} is
#'   converted to one, and \code{NULL} removes the subset's own
#'   \code{rowData} columns. Its rownames must be \code{NULL} or the
#'   subset's row names, in the same order; other rownames are an error,
#'   since rows are matched by position. To store a table with other
#'   rownames, such as gene IDs for rows named by symbol, put its rows in
#'   the subset's order and set \code{rownames(value) <- NULL} first.
#' @param unlink \code{TRUE}, \code{FALSE} or a character vector of column
#'   names. Store columns of \code{value} that have the name of a linked
#'   column but other values: with \code{TRUE}, every such column; with
#'   names, only those. Any other such column is an error, and nothing is
#'   stored. A message names each column that is unlinked. To change one
#'   column, use
#'   \code{rowData(x, subsetName = "name", unlink = TRUE)$column <- values}:
#'   the same with \code{subsetRowData()} is an error, as R also passes
#'   \code{unlink} to the getter, which doesn't take it. Default
#'   \code{FALSE}.
#' @return Input object with \code{rowData} stored.
#' @rdname subsetRowData
#' @importMethodsFrom SingleCellExperiment rowData
#' @export
setGeneric(
  name = "subsetRowData<-",
  def = function(x, subsetName, unlink = FALSE, value) {
    standardGeneric("subsetRowData<-")
  },
  signature = "x"
)

#' @title subsetColnames
#' @description Get \code{colnames} from a subset in the \code{ExperimentSubset}
#'   object.
#' @param x Input \code{ExperimentSubset} object
#' @param subsetName Name of the subset to get \code{colnames} from.
#' @return A \code{vector} of \code{colnames}.
#' @rdname subsetColnames
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' subsetColnames(es, "subset1")
setGeneric(
  name = "subsetColnames",
  def = function(x, subsetName) {
    standardGeneric("subsetColnames")
  },
  signature = "x"
)

#' @title subsetColnames
#' @description Set \code{colnames} to a subset in the \code{ExperimentSubset}
#'   object.
#' @param x Input \code{ExperimentSubset} object.
#' @param subsetName Name of the subset to set \code{colnames} to.
#' @param value Specify the colname values to replace.
#' @return Input object with colnames set to a subset.
#' @rdname subsetColnames
#' @export
setGeneric(
  name = "subsetColnames<-",
  def = function(x, subsetName, value) {
    standardGeneric("subsetColnames<-")
  },
  signature = "x"
)

#' @title subsetRownames
#' @description Get \code{rownames} from a subset in the \code{ExperimentSubset}
#'   object.
#' @param x Input \code{ExperimentSubset} object.
#' @param subsetName Name of the subset to get \code{rownames} from or set
#'   them to.
#' @return A \code{vector} of \code{rownames}.
#' @rdname subsetRownames
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' subsetRownames(es, "subset1")
setGeneric(
  name = "subsetRownames",
  def = function(x, subsetName) {
    standardGeneric("subsetRownames")
  },
  signature = "x"
)

#' @title subsetRownames
#' @description Set \code{rownames} to a subset in the
#'   \code{ExperimentSubset} object.
#' @param x Input \code{ExperimentSubset} object.
#' @param subsetName Name of the subset to get \code{rownames} from or set
#'   them to.
#' @param value Specify the rownames values to replace.
#' @return Input object with rownames set to a subset.
#' @rdname subsetRownames
#' @export
setGeneric(
  name = "subsetRownames<-",
  def = function(x, subsetName, value) {
    standardGeneric("subsetRownames<-")
  },
  signature = "x"
)

#' Get subset assay from an \code{ExperimentSubset} object.
#'
#' @param x Input \code{ExperimentSubset} object.
#' @param subsetName The name of the subset to fetch the assay from, or an
#'   assay seen in a subset written as \code{"subset/assay"}.
#' @param subsetAssayName \code{character(1)} The name of an assay seen in the
#'   subset \code{subsetName}: one stored with \code{setSubsetAssay}, or one
#'   linked from its parent. Default \code{NULL}, which returns the subset's
#'   slice of its \code{parentAssay}.
#' @return Subset assay
#' @importMethodsFrom SummarizedExperiment assay
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es,
#' "subset1",
#' rows = c(10,11,50,56,98,99,102,105,109, 200),
#' cols = c(20,21,40,45,90,99,100,123,166,299),
#' parentAssay = "counts")
#' getSubsetAssay(es, "subset1")
#' # store a changed copy of the subset's counts inside the subset
#' subset1Counts <- getSubsetAssay(es, "subset1")
#' es <- setSubsetAssay(es, "subset1", subset1Counts + 1, "plusOne")
#' getSubsetAssay(es, "subset1", subsetAssayName = "plusOne")
setGeneric(
  name = "getSubsetAssay",
  def = function(x,
                 subsetName,
                 subsetAssayName = NULL) {
    standardGeneric("getSubsetAssay")
  },
  signature = "x"
)

#' @title Take a subset out as a standalone experiment object
#' @description Returns a subset as an object of the main object's class
#'   (for example a \code{SingleCellExperiment}), so that any tool written
#'   for that class can be run on the subset. Store what the tool added with
#'   \code{setSubsetExperiment}.
#' @param x Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} The name of the subset.
#' @param parentData \code{logical(1)} Include the rowData and colData
#'   columns linked from the main object and from the subsets this one was
#'   made from, as with \code{parentRowData} and \code{parentColData} (see
#'   \code{\link{ExperimentSubset-rowData-colData}}).
#'   \code{setSubsetExperiment} doesn't store copies of them. Default
#'   \code{TRUE}.
#' @return An object of the main object's class with the subset's rows and
#'   columns and row and column names. Its assays are every assay the subset
#'   sees, its own and those linked from its parent, under their names, with
#'   the subset's primary assay first. Its rowData and colData are the
#'   subset's, after the linked columns if \code{parentData = TRUE}.
#'   Its altExps are every altExp the subset sees, its own and those linked
#'   from the main object or a parent subset, cut to its columns (see
#'   \code{\link{ExperimentSubset-altExp}}). Its reducedDims and metadata
#'   are the subset's. Everything else,
#'   such as row ranges, row and column trees, spatial coordinates, images,
#'   \code{colPairs} and \code{rowPairs}, comes from the main object.
#' @rdname getSubsetExperiment
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, "subset1", rows = 1:100, cols = 1:50)
#' subset1 <- getSubsetExperiment(es, "subset1")
#' subset1
setGeneric(
  name = "getSubsetExperiment",
  def = function(x, subsetName, parentData = TRUE) {
    standardGeneric("getSubsetExperiment")
  },
  signature = "x"
)

#' @title Store a standalone experiment object back into a subset
#' @description Stores what a tool added to an object returned by
#'   \code{getSubsetExperiment}: new assays, rowData and colData columns,
#'   reducedDims, altExps and metadata.
#' @param x Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} The name of the subset.
#' @param value An object of the main object's class (not a subclass or a
#'   parent class) with the subset's dimensions and the subset's row and
#'   column names, in the same order. A tool that drops rows or columns is
#'   followed by \code{createSubset} instead. Every assay of \code{value},
#'   and of its altExps, needs a name that is not empty or \code{NA}.
#' @param unlink \code{TRUE}, \code{FALSE} or a character vector of
#'   \code{assay} and column names. Store assays, and rowData and colData
#'   columns, of \code{value} that have the name of one linked from the
#'   subset's parent but different values, as with \code{setSubsetAssay}:
#'   with \code{TRUE}, every such assay and column; with a character vector,
#'   only those it names. A name applies to an assay, a rowData column and a
#'   colData column of that name. An assay of an altExp is named
#'   \code{"altExpName/assayName"}, such as \code{"ADT/counts"}. Any other
#'   such assay or column is an error, and nothing is stored. A message
#'   names each one that is unlinked.
#'   Names that are not linked, or unchanged, are ignored, so
#'   \code{unlink = "decontXcounts"} stores a changed \code{decontXcounts}
#'   but stops if \code{counts} was changed too. Default \code{FALSE}.
#' @param dependents \code{"error"}, \code{"keep"} or \code{"remove"}: what
#'   happens to the subsets made from an assay that \code{value} no longer
#'   has, of the subset or of an altExp it stores. See
#'   \code{\link{removeSubset}}. Default \code{"error"}.
#' @return Updated \code{ExperimentSubset} object. Linked assays that are
#'   in \code{value} hold the same values as what the subset sees (whatever
#'   their dimnames, type or class) are not stored, and neither are linked
#'   rowData and colData columns with the same values (see
#'   \code{\link{ExperimentSubset-rowData-colData}}). Those missing from
#'   \code{value} stay linked.
#'   altExps are stored as \code{altExp<-} stores them (see
#'   \code{\link{ExperimentSubset-altExp}}): only the assays and data that
#'   differ from a linked altExp, and a linked altExp missing from
#'   \code{value} stays linked.
#'   Everything else in \code{value} replaces the subset's own data: an own
#'   assay, reducedDim, altExp or column that \code{value} no longer has is
#'   removed from the subset; for an assay another subset was made from, see
#'   \code{dependents}. A subset that holds its own copy of the assay it
#'   was made from, once that is gone from its parent, such as one kept with
#'   \code{dependents = "keep"}, can't remove it: that is an error, and
#'   nothing is stored. Nothing else is stored: not row ranges, row and
#'   column trees, spatial coordinates, images, \code{colPairs},
#'   \code{rowPairs} or \code{mainExpName}.
#' @rdname setSubsetExperiment
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, "subset1", rows = 1:100, cols = 1:50)
#' subset1 <- getSubsetExperiment(es, "subset1")
#' # add a reducedDim and a colData column to the standalone object
#' reducedDim(subset1, "random") <- matrix(rnorm(100), nrow = 50)
#' subset1$group <- rep(c("a", "b"), 25)
#' # and store them in the subset
#' es <- setSubsetExperiment(es, "subset1", subset1)
#' reducedDimNames(es, subsetName = "subset1")
setGeneric(
  name = "setSubsetExperiment",
  def = function(x, subsetName, value, unlink = FALSE,
                 dependents = "error") {
    standardGeneric("setSubsetExperiment")
  },
  signature = "x"
)

#' @title Remove subsets, and what happens to the subsets made from them
#' @description \code{removeSubset} removes subsets from an
#'   \code{ExperimentSubset} object. Its \code{dependents} argument says
#'   what happens to the subsets made from them, and the same argument does
#'   so wherever what a subset was made from can go away:
#'   \itemize{
#'     \item a main assay, removed with \code{assay(x, i) <- NULL} or
#'       \code{assays(x) <- value};
#'     \item an assay of a subset, removed with \code{setSubsetExperiment};
#'     \item an assay of an altExp, removed with \code{altExp<-},
#'       \code{altExps<-} or \code{setSubsetExperiment}, or lost when the
#'       main altExp gets other rows and what a subset stored in it no
#'       longer fits;
#'     \item an altExp that subsets were made from with
#'       \code{createSubset(altExp =)}, removed with \code{altExp<-} or
#'       \code{altExps<-};
#'     \item a subset, removed with \code{removeSubset}.
#'   }
#' @param x Input \code{ExperimentSubset} object.
#' @param subsetName \code{character} The names of one or more subsets to
#'   remove.
#' @param dependents \code{"error"}, \code{"keep"} or \code{"remove"}: what
#'   happens to the subsets made from what is removed.
#'   \itemize{
#'     \item \code{"error"} stops, naming them, and changes nothing.
#'     \item \code{"keep"} keeps them intact: each stores its own copy of
#'       what it saw of what is removed, with a message such as "Subset 's'
#'       now stores its own assay 'counts'.", and sees the same data as
#'       before. That copy isn't linked: an assay of the same name added
#'       later doesn't replace it, and the subset can't remove it with
#'       \code{setSubsetExperiment}. \code{\link{subsetSummary}} marks
#'       its parent \code{(own copy)}, as for a subset that already stored
#'       its own copy of what is removed. For \code{removeSubset}, a subset made
#'       from a removed subset is then made from that subset's parent
#'       instead, with its own copy of the assays, altExps, rowData and
#'       colData columns, spatial coordinates and trees it saw from the
#'       removed subset. When a whole altExp is removed, each subset made
#'       from it with \code{createSubset(altExp =)} stores its own copy of
#'       all the assays, rowData and row ranges it saw of that altExp, and
#'       isn't linked to one of that name added later. So does one made from a
#'       removed subset's altExp, if that subset's parent has no such
#'       altExp, or one with other rows or of another class.
#'     \item \code{"remove"} removes them, and every subset made from them,
#'       with a warning naming them.
#'   }
#'   A subset that only saw a removed assay linked from its parent, but was
#'   made from another one, isn't affected: it no longer sees it. Default
#'   \code{"error"}.
#' @return Updated \code{ExperimentSubset} object, of the same class.
#' @rdname removeSubset
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, subsetName = "subset1", rows = 1:100, cols = 1:50)
#' es <- createSubset(es, subsetName = "subset2", rows = 1:10, cols = 1:5,
#'                    parentAssay = "subset1")
#' # subset2 was made from subset1, so removing subset1 stops unless
#' # dependents says what happens to subset2
#' es2 <- removeSubset(es, subsetName = "subset1", dependents = "keep")
#' subsetNames(es2)
#' # the same for a main assay that subsets were made from
#' assay(es, "counts", dependents = "keep") <- NULL
#' subsetAssayNames(es, subsetName = "subset1")
setGeneric(
  name = "removeSubset",
  def = function(x, subsetName, dependents = "error") {
    standardGeneric("removeSubset")
  },
  signature = "x"
)

#' @title reducedDimNames<-
#' @description A wrapper to the \code{reducedDimNames<-} from
#'   \link[SingleCellExperiment]{reducedDims} method with additional support for
#'   subsets.
#' @param x Input \code{ExperimentSubset} object or any object supported by
#'   \code{reducedDimNames<-} from \link[SingleCellExperiment]{reducedDims}
#'   method.
#' @param subsetName Specify the name of the subset to which the
#'   \code{reducedDimNames<-} should be set to. If \code{missing},
#'   \code{reducedDimNames<-} from \link[SingleCellExperiment]{reducedDims}
#'   method is called on the main object.
#' @param value Input value same as \code{reducedDimNames<-} from
#'   \link[SingleCellExperiment]{reducedDims} method.
#' @return Input object with \code{reducedDimNames<-} set.
#' @rdname reducedDimNames-set
#' @export
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es <- createSubset(es, "subset1",
#' rows = c(1:50), cols = c(1:20),
#' parentAssay = "counts")
#' # two small reduced dimensions, one row per cell in the subset
#' set.seed(1)
#' pca1 <- matrix(rnorm(40), nrow = 20)
#' pca2 <- matrix(rnorm(40), nrow = 20)
#' reducedDims(es, subsetName = "subset1") <- list(PCA_1 = pca1, PCA_2 = pca2)
#' reducedDimNames(es, subsetName = "subset1") <- c("rDim1", "rDim2")
setGeneric(
  name = "reducedDimNames<-",
  def = function(x, subsetName, value) {
    standardGeneric("reducedDimNames<-")
  }
)

#' @title Accessor method for rowLinks from subsets in ExperimentSubset objects
#' @description Get \code{rowLinks} from a subset: the links of its rows to
#'   the nodes of the tree that \code{\link{subsetRowTree}} returns.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get
#'   \code{rowLinks} from.
#' @param parentRowLinkData \code{logical(1)} If \code{TRUE} (the default),
#'   a subset without a row tree of its own, or one it was made from, gets
#'   the links to the main object's row tree. If \code{FALSE}, it gets only
#'   links to a row tree stored by the subset or one it was made from, and
#'   \code{NULL} if there is none.
#' @return The \code{rowLinks} of the subset's rows, with the subset's
#'   rownames, or \code{NULL}.
#' @rdname subsetRowLinks
#' @importMethodsFrom TreeSummarizedExperiment rowLinks
#' @export
#' @examples
#' # a small TreeSummarizedExperiment with a tree on both rows and columns
#' data("tinyTree", package = "TreeSummarizedExperiment")
#' counts <- matrix(1:100, nrow = 10)
#' # name rows and columns after the tips of the tree
#' rownames(counts) <- tinyTree$tip.label
#' colnames(counts) <- tinyTree$tip.label
#' tse <- TreeSummarizedExperiment(assays = list(counts = counts),
#'                                 rowTree = tinyTree, colTree = tinyTree)
#' es <- ExperimentSubset(tse)
#' es <- createSubset(es, "subset1", rows = 1:5, cols = 1:5)
#' subsetRowLinks(es, subsetName = "subset1")
setGeneric(
  name = "subsetRowLinks",
  def = function(x, subsetName, parentRowLinkData = TRUE) {
    standardGeneric("subsetRowLinks")
  },
  signature = "x"
)

#' @title Accessor method for colLinks from subsets in ExperimentSubset objects
#' @description Get \code{colLinks} from a subset: the links of its columns
#'   to the nodes of the tree that \code{\link{subsetColTree}} returns.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get
#'   \code{colLinks} from.
#' @param parentColLinkData \code{logical(1)} If \code{TRUE} (the default),
#'   a subset without a column tree of its own, or one it was made from,
#'   gets the links to the main object's column tree. If \code{FALSE}, it
#'   gets only links to a column tree stored by the subset or one it was
#'   made from, and \code{NULL} if there is none.
#' @return The \code{colLinks} of the subset's columns, with the subset's
#'   column names, or \code{NULL}.
#' @rdname subsetColLinks
#' @importMethodsFrom TreeSummarizedExperiment colLinks
#' @export
#' @examples
#' # a small TreeSummarizedExperiment with a tree on both rows and columns
#' data("tinyTree", package = "TreeSummarizedExperiment")
#' counts <- matrix(1:100, nrow = 10)
#' # name rows and columns after the tips of the tree
#' rownames(counts) <- tinyTree$tip.label
#' colnames(counts) <- tinyTree$tip.label
#' tse <- TreeSummarizedExperiment(assays = list(counts = counts),
#'                                 rowTree = tinyTree, colTree = tinyTree)
#' es <- ExperimentSubset(tse)
#' es <- createSubset(es, "subset1", rows = 1:5, cols = 1:5)
#' subsetColLinks(es, subsetName = "subset1")
setGeneric(
  name = "subsetColLinks",
  def = function(x, subsetName, parentColLinkData = TRUE) {
    standardGeneric("subsetColLinks")
  },
  signature = "x"
)

#' @title Get or set the rowTree of subsets in ExperimentSubset objects
#' @description Get the row tree of a subset: its own, if it stores one;
#'   otherwise that of the nearest subset it was made from that stores one;
#'   otherwise the main object's. TreeSummarizedExperiment's
#'   \code{rowTree} takes no \code{subsetName}, so subsets use
#'   \code{subsetRowTree}.
#'
#'   \code{subsetRowTree<-} stores a tree of the subset's own, linking each
#'   row to the node whose label is the row's name in the subset, without
#'   changing the main object or other subsets. Subsets made from it use
#'   the tree too, unless they store their own. \code{NULL} removes the
#'   subset's own tree. \code{setSubsetExperiment} also stores a row tree
#'   that a tool changed, but not the removal of one, as a subset always
#'   uses its own tree, a parent's or the main object's. A subset's own
#'   tree is its only row tree, so get it with \code{whichTree = 1}.
#'   \code{rbind} and \code{cbind} keep subsets' own trees;
#'   \code{combineCols} and \code{combineRows} return classes without
#'   trees (see \link{ExperimentSubset-combine}).
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get the tree
#'   of, or to store it in.
#' @param whichTree The name or position of the tree to get, as in
#'   \code{rowTree}. Default \code{1}.
#' @param value A \code{phylo} tree whose node labels include every rowname
#'   of the subset, or \code{NULL}.
#' @return For \code{subsetRowTree}, a \code{phylo} tree, or \code{NULL} if
#'   there is none. For \code{subsetRowTree<-}, the input object with the
#'   subset's tree stored.
#' @rdname subsetRowTree
#' @importMethodsFrom TreeSummarizedExperiment rowTree rowTree<-
#' @export
#' @examples
#' # a small TreeSummarizedExperiment with a tree on its rows
#' data("tinyTree", package = "TreeSummarizedExperiment")
#' counts <- matrix(1:100, nrow = 10)
#' rownames(counts) <- tinyTree$tip.label
#' tse <- TreeSummarizedExperiment(assays = list(counts = counts),
#'                                 rowTree = tinyTree)
#' es <- ExperimentSubset(tse)
#' es <- createSubset(es, "subset1", rows = 1:5)
#' # the subset uses the main object's tree
#' subsetRowTree(es, subsetName = "subset1")
#' # store a tree with the same labels on other tips
#' ownTree <- tinyTree
#' ownTree$tip.label <- rev(tinyTree$tip.label)
#' subsetRowTree(es, subsetName = "subset1") <- ownTree
#' subsetRowLinks(es, subsetName = "subset1")
#' # the main object's links are unchanged
#' rowLinks(es)[1:5, ]
setGeneric(
  name = "subsetRowTree",
  def = function(x, subsetName, whichTree = 1) {
    standardGeneric("subsetRowTree")
  },
  signature = "x"
)

#' @rdname subsetRowTree
#' @export
setGeneric(
  name = "subsetRowTree<-",
  def = function(x, subsetName, value) {
    standardGeneric("subsetRowTree<-")
  },
  signature = "x"
)

#' @title Get or set the colTree of subsets in ExperimentSubset objects
#' @description Get the column tree of a subset: its own, if it stores one;
#'   otherwise that of the nearest subset it was made from that stores one;
#'   otherwise the main object's. TreeSummarizedExperiment's
#'   \code{colTree} takes no \code{subsetName}, so subsets use
#'   \code{subsetColTree}.
#'
#'   \code{subsetColTree<-} stores a tree of the subset's own, linking each
#'   column to the node whose label is the column's name in the subset,
#'   without changing the main object or other subsets. Subsets made from
#'   it use the tree too, unless they store their own. \code{NULL} removes
#'   the subset's own tree. \code{setSubsetExperiment} also stores a column
#'   tree that a tool changed, but not the removal of one, as a subset
#'   always uses its own tree, a parent's or the main object's. A subset's
#'   own tree is its only column tree, so get it with \code{whichTree = 1}.
#'   \code{rbind} and \code{cbind} keep subsets' own trees;
#'   \code{combineCols} and \code{combineRows} return classes without
#'   trees (see \link{ExperimentSubset-combine}).
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get the tree
#'   of, or to store it in.
#' @param whichTree The name or position of the tree to get, as in
#'   \code{colTree}. Default \code{1}.
#' @param value A \code{phylo} tree whose node labels include every column
#'   name of the subset, or \code{NULL}.
#' @return For \code{subsetColTree}, a \code{phylo} tree, or \code{NULL} if
#'   there is none. For \code{subsetColTree<-}, the input object with the
#'   subset's tree stored.
#' @rdname subsetColTree
#' @importMethodsFrom TreeSummarizedExperiment colTree colTree<-
#' @export
#' @examples
#' # a small TreeSummarizedExperiment with a tree on its columns
#' data("tinyTree", package = "TreeSummarizedExperiment")
#' counts <- matrix(1:100, nrow = 10)
#' colnames(counts) <- tinyTree$tip.label
#' tse <- TreeSummarizedExperiment(assays = list(counts = counts),
#'                                 colTree = tinyTree)
#' es <- ExperimentSubset(tse)
#' es <- createSubset(es, "subset1", cols = 1:5)
#' # store a tree with the same labels on other tips
#' ownTree <- tinyTree
#' ownTree$tip.label <- rev(tinyTree$tip.label)
#' subsetColTree(es, subsetName = "subset1") <- ownTree
#' subsetColTree(es, subsetName = "subset1")
#' subsetColLinks(es, subsetName = "subset1")
setGeneric(
  name = "subsetColTree",
  def = function(x, subsetName, whichTree = 1) {
    standardGeneric("subsetColTree")
  },
  signature = "x"
)

#' @rdname subsetColTree
#' @export
setGeneric(
  name = "subsetColTree<-",
  def = function(x, subsetName, value) {
    standardGeneric("subsetColTree<-")
  },
  signature = "x"
)

#' @title Get or set spatialCoords of subsets in ExperimentSubset objects
#' @description Get \code{spatialCoords} from a subset, with
#'   \code{subsetSpatialCoords(x, subsetName)} or
#'   \code{spatialCoords(x, subsetName = )}. Without \code{subsetName},
#'   \code{spatialCoords()} returns the main object's, as for
#'   \code{SpatialExperiment}.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get
#'   \code{spatialCoords} from, or to store them in.
#' @param ... For \code{spatialCoords()}: \describe{
#'     \item{\code{subsetName}}{\code{character(1)} Name of the subset to
#'       get \code{spatialCoords} from. Leave it out for the main object's.}
#'   }
#'   Without \code{subsetName}, all arguments are passed on to the
#'   \code{SpatialExperiment} method.
#' @return For \code{subsetSpatialCoords()} and \code{spatialCoords()}, the
#'   \code{spatialCoords} the subset sees.
#' @rdname subsetSpatialCoords
#' @importMethodsFrom SpatialExperiment spatialCoords
#' @export
#' @examples
#' # a small SpatialExperiment with six spots
#' counts <- matrix(1:60, nrow = 10)
#' coords <- cbind(x = 1:6, y = 6:1)
#' spe <- SpatialExperiment(assays = list(counts = counts),
#'                          spatialCoords = coords)
#' es <- ExperimentSubset(spe)
#' es <- createSubset(es, "subset1", cols = 2:4)
#' subsetSpatialCoords(es, "subset1")
#' # the same, through spatialCoords()
#' spatialCoords(es, subsetName = "subset1")
setGeneric(
  name = "subsetSpatialCoords",
  def = function(x, subsetName) {
    standardGeneric("subsetSpatialCoords")
  },
  signature = "x"
)

#' @description \code{subsetSpatialCoords(x, subsetName) <- value} stores
#'   a subset's own \code{spatialCoords}, for example
#'   after a transformation, without changing the main object's. A subset
#'   with its own coordinates returns them from
#'   \code{subsetSpatialCoords()}, \code{spatialCoords(x, subsetName = )}
#'   and \code{getSubsetExperiment()}, and subsets made from it see them,
#'   cut to their spots. A subset without its own coordinates sees those of
#'   the nearest subset it was made from that has them, or else the main
#'   object's.
#' @param value A numeric \code{matrix} with one row for each spot in the
#'   subset and one or more columns. Its rownames must be \code{NULL} or
#'   the subset's column names, in the same order. \code{NULL} removes the
#'   subset's own coordinates, so it sees those of the subset it was made
#'   from, or the main object's, again.
#' @return For \code{subsetSpatialCoords<-}, the input object with the
#'   subset's \code{spatialCoords} stored.
#' @rdname subsetSpatialCoords
#' @export
#' @examples
#' # a small SpatialExperiment with six spots
#' counts <- matrix(1:60, nrow = 10)
#' coords <- cbind(x = 1:6, y = 6:1)
#' spe <- SpatialExperiment(assays = list(counts = counts),
#'                          spatialCoords = coords)
#' es <- ExperimentSubset(spe)
#' es <- createSubset(es, "subset1", cols = 2:4)
#' # store coordinates moved 100 to the right
#' movedCoords <- subsetSpatialCoords(es, subsetName = "subset1")
#' movedCoords[, "x"] <- movedCoords[, "x"] + 100
#' subsetSpatialCoords(es, subsetName = "subset1") <- movedCoords
#' subsetSpatialCoords(es, subsetName = "subset1")
#' # the main object's coordinates are unchanged
#' spatialCoords(es)
setGeneric(
  name = "subsetSpatialCoords<-",
  def = function(x, subsetName, value) {
    standardGeneric("subsetSpatialCoords<-")
  },
  signature = "x"
)

#' @title Accessor method for imgData of subsets in ExperimentSubset objects
#' @description Get the images of a subset: the rows of the main object's
#'   \code{imgData} whose \code{sample_id} is the sample of one or more of
#'   the subset's spots. They are looked up from the main object each time,
#'   so they are always current; subsets don't store images of their own.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName \code{character(1)} Name of the subset to get
#'   \code{imgData} from.
#' @return A \code{DataFrame} of the subset's images, with the columns of
#'   \code{imgData()}.
#' @rdname subsetImgData
#' @importMethodsFrom SpatialExperiment imgData
#' @export
#' @examples
#' # a small SpatialExperiment with six spots in two samples, and an image
#' # of each sample
#' counts <- matrix(1:60, nrow = 10)
#' coords <- cbind(x = 1:6, y = 6:1)
#' sampleIds <- rep(c("A", "B"), each = 3)
#' image <- SpatialImage(as.raster(matrix(c(0, 1, 1, 0), nrow = 2)))
#' images <- DataFrame(sample_id = c("A", "B"), image_id = "lowres",
#'                     data = I(list(image, image)), scaleFactor = 1)
#' spe <- SpatialExperiment(assays = list(counts = counts),
#'                          sample_id = sampleIds,
#'                          spatialCoords = coords,
#'                          imgData = images)
#' es <- ExperimentSubset(spe)
#' # a subset of spots from sample B only
#' es <- createSubset(es, "sampleB", cols = 4:6)
#' subsetImgData(es, subsetName = "sampleB")
setGeneric(
  name = "subsetImgData",
  def = function(x, subsetName) {
    standardGeneric("subsetImgData")
  },
  signature = "x"
)

#' @title Defunct: spatialData of subsets in ExperimentSubset objects
#' @description \code{subsetSpatialData()},
#'   \code{spatialData(x, subsetName =)} and \code{subsetSpatialData<-}
#'   are defunct, because \code{spatialData()} and \code{spatialData<-}
#'   are deprecated in SpatialExperiment, which now keeps these columns in
#'   \code{colData}. Use \code{subsetColData(x, subsetName)} to get them,
#'   which returns all of the colData columns the subset sees, and
#'   \code{colData(x, subsetName = "name")$column <- values} to add a
#'   column to a subset. \code{spatialData(x)} without \code{subsetName}
#'   is SpatialExperiment's method, unchanged.
#' @param x \code{ExperimentSubset} Input \code{ExperimentSubset} object.
#' @param subsetName Ignored: these are defunct.
#' @param parentSpatialData Ignored: the getters are defunct.
#' @param ... For \code{spatialData()}: with \code{subsetName}, ignored, as
#'   the method is defunct. Without \code{subsetName}, all arguments are
#'   passed on to the \code{SpatialExperiment} method.
#' @return None: these fail with an error.
#' @seealso \code{\link{subsetColData}}
#' @rdname subsetSpatialData
#' @importMethodsFrom SpatialExperiment spatialData
#' @export
setGeneric(
  name = "subsetSpatialData",
  def = function(x, subsetName, parentSpatialData) {
    standardGeneric("subsetSpatialData")
  },
  signature = "x"
)

#' @title Defunct: set spatialData of subsets in ExperimentSubset objects
#' @param value Ignored: the setter is defunct.
#' @rdname subsetSpatialData
#' @importMethodsFrom SpatialExperiment spatialData
#' @export
setGeneric(
  name = "subsetSpatialData<-",
  def = function(x, subsetName, value) {
    standardGeneric("subsetSpatialData<-")
  }
)
