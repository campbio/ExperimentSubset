
#' @title AssaySubset constructor
#' @description Constructor for creating a experiment object internally by the
#'   \code{ExperimentSubset} object. Should not be used directly by the user.
#' @param subsetName \code{character(1)} Name of the subset.
#' @param rowIndices \code{vector("numeric")} Indices of the rows to include in
#'   the subset.
#' @param colIndices \code{vector("numeric")} Indices of the columns to include
#'   in the subset.
#' @param parentAssay \code{character(1)} Name of the parent of this subset.
#' @param internalAssay An internal Experiment object to store additional
#'   subset data.
#' @param altExpName \code{character(1)} or \code{NULL}. The altExp whose
#'   features the subset's rows index, for a subset made with
#'   \code{createSubset(altExp =)}.
#' @param ownsParent \code{logical(1)}. Whether the subset stores, as its
#'   own assay, the data its \code{parentAssay} names (ADR 0008); \code{NA}
#'   when not recorded.
#' @param ownsRows \code{logical(1)}. Whether the rows of a subset made with
#'   \code{createSubset(altExp =)} are those of \code{internalAssay}, as
#'   the altExp is gone (ADR 0011).
#' @return A \code{AssaySubset} object.
#' @keywords internal
AssaySubset <- function(subsetName = "subset",
                        rowIndices = NULL,
                        colIndices = NULL,
                        parentAssay = "counts",
                        internalAssay = NULL,
                        altExpName = NULL,
                        ownsParent = FALSE,
                        ownsRows = FALSE) {
  x <- .AssaySubset(
    subsetName = subsetName,
    rowIndices = rowIndices,
    colIndices = colIndices,
    parentAssay = parentAssay,
    internalAssay = internalAssay,
    altExpName = altExpName,
    ownsParent = ownsParent,
    ownsRows = ownsRows
  )

  return(x)
}

#' @title ExperimentSubset constructor
#' @description This constructor function sets up an \code{ExperimentSubset}
#'   object from a \code{SummarizedExperiment},
#'   \code{RangedSummarizedExperiment}, \code{SingleCellExperiment},
#'   \code{TreeSummarizedExperiment} or \code{SpatialExperiment} object, or
#'   from a named \code{list} of assay matrices. A subset can also be created
#'   directly by passing a named \code{list} to the \code{subset} parameter,
#'   with elements named \code{subsetName}, \code{rows}, \code{cols} and
#'   \code{parentAssay}. Assays are found by name, so every assay of
#'   \code{x}, and of its altExps, needs a name that is not empty or
#'   \code{NA}.
#' @param x An experiment object of one of the five supported classes, or a
#'   named \code{list} of assay matrices, which is passed to the
#'   \code{SingleCellExperiment} constructor as its assays. An object of a
#'   subclass of a supported class is converted as the class it extends,
#'   with a warning: the slots and methods that the subclass adds are not
#'   kept. An object that is already an \code{ExperimentSubset} is
#'   returned as is, with the subset from \code{subset}, if given.
#' @param subset A named \code{list} to create a subset from within the
#'   constructor, with elements \code{subsetName} and, optionally,
#'   \code{rows}, \code{cols} and \code{parentAssay}. Leave out
#'   \code{rows}, \code{cols} or \code{parentAssay}, or set them to
#'   \code{NULL}, to use all rows, all columns or the first assay. The
#'   default, a list of \code{NA} values, creates no subset; an \code{NA}
#'   in a list you supply is an error.
#' @return An object of the matching \code{Subset*} class, for example a
#'   \code{SubsetSingleCellExperiment} for a \code{SingleCellExperiment} or
#'   a list of assays. For an \code{ExperimentSubset} object, the same
#'   object, with the new subset if \code{subset} is given.
#' @seealso \code{\linkS4class{ExperimentSubset}}, the class every
#'   \code{Subset*} class extends, for testing whether an object is an
#'   \code{ExperimentSubset}.
#' @export
#' @import Matrix
#' @importFrom SingleCellExperiment SingleCellExperiment
#' @importFrom SummarizedExperiment SummarizedExperiment
#' @examples
#' data(sce_chcl, package = "scds")
#' es <- ExperimentSubset(sce_chcl)
#' es
ExperimentSubset <- function(x,
                             subset = list(
                               subsetName = NA,
                               rows = NA,
                               cols = NA,
                               parentAssay = NA
                             )) {
  if (methods::is(x, "ExperimentSubset")) {
    es <- x
  } else if (!is.list(x)) {
    baseClass <- .baseClass(x)
    if (is.na(baseClass))
      stop("'x' must be a SummarizedExperiment, RangedSummarizedExperiment, ",
           "SingleCellExperiment, TreeSummarizedExperiment or ",
           "SpatialExperiment object, or a named list of assays; it is an ",
           "object of class ", class(x)[1], ".")
    .checkAssayNames(x)
    es <- .asSubsetClass(x, baseClass)
  } else {
    sce <- SingleCellExperiment::SingleCellExperiment(x)
    .checkAssayNames(sce)
    es <- .SubsetSingleCellExperiment(sce)
  }

  # the default subset is all NA, which means no subset
  if (!all(is.na(subset))) {
    if (anyNA(subset))
      stop("'subset' must not contain NA. Leave out rows, cols or ",
           "parentAssay, or set them to NULL, to use all rows, all columns ",
           "or the first assay.")
    es <- createSubset(
      es,
      subsetName = subset$subsetName,
      rows = subset$rows,
      cols = subset$cols,
      parentAssay = subset$parentAssay
    )
  }
  es
}

# x, of a supported class baseClass or a subclass of one, as the
# matching Subset class; a subclass is converted with a warning
.asSubsetClass <- function(x, baseClass = .baseClass(x)) {
  if (!identical(as.character(class(x)), baseClass)) {
    warning("'x' is an object of class ", class(x)[1], ", a subclass of ",
            baseClass,
            ", so it is converted as a ", baseClass, ": the result is a ",
            "Subset", baseClass, ", without the slots and methods that ",
            class(x)[1], " adds.")
    x <- methods::as(x, baseClass, strict = TRUE)
  }
  methods::as(x, paste0("Subset", baseClass))
}

# Stops if x has no assay names, or any assay of x, or with altExps, of
# one of its altExps, has no name (#124)
.checkAssayNames <- function(x, altExps = TRUE) {
  if (is.null(assayNames(x)) || .hasUnnamedAssays(x))
    stop("Experiment objects with unnamed assays are not supported. ",
         "Use assayNames<- setter method to set assay names before ",
         "creating ES object.")
  if (altExps && methods::is(x, "SingleCellExperiment"))
    .checkAltExpAssayNames(list(), altExps(x, withDimnames = FALSE))
}

# Stops if after, a change of before's main assays, has assays without
# names, unless its assays are before's, unchanged, as in an object saved
# with them (#124)
.checkMainAssayNames <- function(before, after) {
  if (.hasUnnamedAssays(after)
      && !.sameAssayList(assays(before, withDimnames = FALSE),
                         assays(after, withDimnames = FALSE)))
    stop("Assays without names are not supported. Name every assay, ",
         "with assayNames<- or assay(x, \"name\") <- value.")
}

#' @title Metadata of subsets in ExperimentSubset objects
#' @description Get or set the \code{metadata} list of a subset by naming
#'   it with \code{subsetName}. Without \code{subsetName}, \code{metadata()}
#'   and \code{metadata<-} act on the main object, as for the class
#'   \code{x} extends.
#' @param x An \code{ExperimentSubset} object.
#' @param ... \describe{
#'     \item{\code{subsetName}}{\code{character(1)} Name of the subset whose
#'       metadata to get or set. Leave it out for the main object's.}
#'   }
#'   Without \code{subsetName}, all arguments are passed on to the method
#'   of the class \code{x} extends.
#' @param value A \code{list} to store as the metadata.
#' @return \code{metadata()} returns a \code{list}. \code{metadata<-}
#'   returns \code{x} with the metadata set.
#' @seealso \code{\link[S4Vectors]{metadata}}
#' @name ExperimentSubset-metadata
#' @examples
#' # an object with 10 genes and 20 cells
#' set.seed(1)
#' counts <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("cell", 1:20)
#' es <- ExperimentSubset(list(counts = counts))
#' # a subset of the first 5 genes and the first 8 cells
#' es <- createSubset(es, subsetName = "first", rows = 1:5, cols = 1:8)
#' # store a note in the subset's metadata
#' metadata(es, subsetName = "first") <- list(note = "the first 8 cells")
#' # read it back
#' metadata(es, subsetName = "first")
#' # the main object's metadata is unchanged
#' metadata(es)
NULL

#' @importMethodsFrom S4Vectors metadata
.metadata <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  metadata(.internalAssay(.subsets(x)[[subsetName]]))
}

#' @title Assays of subsets in ExperimentSubset objects
#' @description Get or set an assay of the main object or of a subset.
#'   Unlike the other methods, \code{assay()} and \code{assay<-} name the
#'   subset with \code{i}, not with \code{subsetName}.
#'
#'   \code{assay(x, i)} returns:
#'   \itemize{
#'     \item a main assay, when \code{i} is its name, as for the class
#'       \code{x} extends;
#'     \item the subset's rows and columns of the assay it was made from,
#'       when \code{i} is a subset name. If the subset, or a subset it was
#'       made from, stored its own assay of that name with
#'       \code{unlink}, that assay is returned instead;
#'     \item an assay as a subset sees it, when \code{i} is
#'       \code{"subset/assay"}, or a subset name with
#'       \code{subsetAssayName = "assay"}: either one stored in the subset,
#'       or one linked from its parent, cut to the subset's rows and
#'       columns.
#'   }
#'   \code{assay(x, i) <- value} stores \code{value} in a subset when
#'   \code{i} is \code{"subset/assay"}, or a subset name with
#'   \code{subsetAssayName}, as \code{\link{setSubsetAssay}} does. A name
#'   with a \code{"/"} is read as \code{"subset/assay"} unless it is the
#'   name of a main assay, and a subset name without
#'   \code{subsetAssayName} is an error. Any other name stores a main
#'   assay.
#'
#'   Removing a main assay that subsets were made from, with
#'   \code{assay(x, i) <- NULL} or \code{assays(x) <- value}, stops unless
#'   \code{dependents} says what happens to them (see
#'   \code{\link{removeSubset}}). Renaming main assays, with
#'   \code{assayNames<-} or an \code{assays<-} that only renames them
#'   (the same assays in the same order), renames them in what the
#'   subsets made from them record as their parent, so those subsets keep
#'   reading the same data. A subset that stores its own copy of the assay
#'   it was made from keeps reading that copy. A main assay can't take the
#'   name of a subset, or the name of an assay that a subset seeing it, or
#'   a subset that one was made from, stores itself. While subsets exist,
#'   a rename can't give main assays names that are empty, \code{NA} or
#'   used twice.
#'
#'   Every main assay needs a name that is not empty or \code{NA}:
#'   \code{assays<-}, and \code{assay(x, i) <-} with a position, stop if
#'   any assay would be left without one. An object saved with such
#'   assays works until its assays change.
#' @param x An \code{ExperimentSubset} object.
#' @param i \code{character(1)} The name of a main assay, a subset name, or
#'   \code{"subset/assay"}.
#' @param withDimnames \code{logical(1)} As for \code{SummarizedExperiment}:
#'   \code{TRUE} gives the assay returned the row and column names of the
#'   main object or the subset, and \code{FALSE} keeps the names stored
#'   with the assay, if any. When setting a main assay, passed on to the
#'   method of the class \code{x} extends. Default \code{TRUE}.
#' @param ... \describe{
#'     \item{\code{subsetAssayName}}{\code{character(1)} With a subset name
#'       in \code{i}, the name of the assay to get from or store in that
#'       subset. It is an error with any other \code{i}, including
#'       \code{"subset/assay"}. Default \code{NULL}.}
#'     \item{\code{unlink}}{\code{TRUE}, \code{FALSE} or a character
#'       vector of assay names. When storing in a subset, store the assay
#'       even though the subset sees an assay of that name linked from its
#'       parent, with \code{TRUE} or a vector that contains its name, as for
#'       \code{\link{setSubsetAssay}}. It is an error when storing a main
#'       assay. Default \code{FALSE}.}
#'     \item{\code{dependents}}{\code{"error"}, \code{"keep"} or
#'       \code{"remove"}: what happens to the subsets made from a main
#'       assay that is removed; see \code{\link{removeSubset}}. Default
#'       \code{"error"}.}
#'   }
#'   For a main assay, other arguments are passed on to the method of the
#'   class \code{x} extends.
#' @param value A matrix-like assay with the main object's dimensions, or,
#'   to store it in a subset, the subset's.
#' @return \code{assay()} returns a matrix-like assay. \code{assay<-}
#'   returns \code{x} with the assay stored, and \code{assays<-} with the
#'   main assays replaced.
#' @seealso \code{\link{getSubsetAssay}}, \code{\link{setSubsetAssay}},
#'   \code{\link[SummarizedExperiment]{assay}}
#' @name ExperimentSubset-assay
#' @examples
#' # an object with 10 genes and 20 cells
#' set.seed(1)
#' counts <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("cell", 1:20)
#' es <- ExperimentSubset(list(counts = counts))
#' # a subset of the first 5 genes and the first 8 cells
#' es <- createSubset(es, subsetName = "first", rows = 1:5, cols = 1:8)
#' # the subset's 5 x 8 part of the counts
#' firstCounts <- assay(es, "first")
#' # store a new assay in the subset
#' assay(es, "first", subsetAssayName = "logcounts") <- log1p(firstCounts)
#' # read it back
#' assay(es, "first/logcounts")
NULL

# Why assay() or assay<- can't take subsetAssayName with i, which is not a
# subset name: i already names an assay as "subset/assay" (qualified), or
# it names something other than a subset. The caller says which, from the
# test it already made. Shared so both give the same reason (#76)
.subsetAssayNameMisuse <- function(i, qualified) {
  if (qualified)
    return(paste0("'subsetAssayName' can't be used with \"subset/assay\"; '",
                  i, "' already names the assay."))
  paste0("'subsetAssayName' is only used when 'i' is a subset name; '", i,
         "' is not a subset.")
}

# The two names in i, "subset/assay"; stops unless the subset exists.
# Used by assay() and assay<- so both say the same (#76)
.qualifiedParts <- function(x, i) {
  parts <- .splitQualified(i)
  if (is.null(parts) || !parts[1] %in% subsetNames(x))
    stop("'", i, "' is not \"subset/assay\" for an existing subset.")
  parts
}

.assay <- function(x, i, ...) {
  .checkAssayI(i)
  args <- list(...)
  withDimnames <- !isFALSE(args$withDimnames)
  # assay(x, "subset", subsetAssayName = "a") means "subset/a"
  if (!is.null(args$subsetAssayName)) {
    # NA would become "subset/NA" (#85)
    if (!.isOneString(args$subsetAssayName))
      stop("'subsetAssayName' must be a single character string.")
    if (!i %in% subsetNames(x)) {
      qualified <- grepl("/", i, fixed = TRUE) && !i %in% assayNames(x)
      # as for the setter, a "/" name must first be "subset/assay" for an
      # existing subset
      if (qualified)
        .qualifiedParts(x, i)
      stop(.subsetAssayNameMisuse(i, qualified))
    }
    i <- paste0(i, "/", args$subsetAssayName)
  }
  ref <- .resolveAssay(x, i)
  if (is.null(ref))
    stop("'", i, "' is not the name of an assay, a subset or an assay ",
         "seen in a subset.")
  #look at main assays
  if (ref$kind == "main")
    return(callNextMethod(x, i, ...))
  #an assay as seen in a subset, its own or linked
  if (ref$kind == "visible")
    return(.subsetAssayView(x, ref$subset, ref$assay, withDimnames))
  #a subset: its view of the assay its parentAssay refers to, which is
  #its own if it, or a subset on the way, stored one with unlink
  subsetName <- ref$subset
  if (is.null(.parentAssay(.subsets(x)[[subsetName]]))) {
    internal <- .internalAssay(.subsets(x)[[subsetName]])
    return(assay(x = internal, i = "counts", ...))
  }
  .subsetAssayView(x, subsetName, .primaryAssayName(x, subsetName),
                   withDimnames)
}

.createSubset <- function(x,
                          subsetName,
                          rows,
                          cols,
                          parentAssay,
                          altExp = NULL) {
  x <- .qualifyParents(x)
  # clean the name before the uniqueness check and use it as the key
  if (is.character(subsetName) && any(grepl("\\s", subsetName))) {
    subsetName <- gsub("\\s", "", subsetName)
    warning("Removing spaces from the specified subsetName.")
  }

  .subsetParamsValidity(x,
                        subsetName,
                        rows,
                        cols,
                        parentAssay)

  if (!is.null(altExp))
    return(.createAltExpSubset(x, subsetName, rows, cols, parentAssay,
                               altExp))

  if (is.null(parentAssay)) {
    parentAssay <- assayNames(x)[1]
    # NULL with no assays or no names, "" with an unnamed first assay
    if (!.isOneString(parentAssay) || !nzchar(parentAssay))
      stop("'parentAssay' is needed: 'x' has no named first assay to make ",
           "the subset from.")
    ref <- .resolveAssay(x, parentAssay)
  } else {
    # .resolveAssay() itself stops for a bare name of an assay stored in a
    # subset
    ref <- .resolveAssay(x, parentAssay)
    if (is.null(ref))
      stop("'parentAssay' must be NULL or name an assay, a subset or a ",
           "\"subset/assay\"; '", parentAssay, "' is none of these.")
  }
  # a parent subset must still see the assay it was made from, as when
  # assay(x, parentAssay) was built here; one from before parents were
  # recorded reads its own "counts"
  if (ref$kind == "subset") {
    parent <- .subsets(x)[[ref$subset]]
    if (is.null(.parentAssay(parent))) {
      .checkSeesAssay(ref$subset, "counts",
                      assayNames(.internalAssay(parent)))
    } else {
      .checkSeesAssay(ref$subset, .primaryAssayName(x, ref$subset),
                      names(.assayOwners(x, ref$subset)))
    }
  }

  rows <- .selectIndices(x, rows, parentAssay, ref, "row")
  cols <- .selectIndices(x, cols, parentAssay, ref, "col")
  scs <- AssaySubset(
    subsetName = subsetName,
    rowIndices = rows,
    colIndices = cols,
    parentAssay = parentAssay,
    internalAssay = .newInternal(x, rows, cols, parentAssay, ref)
  )

  .subsets(x)[[subsetName]] <- scs
  return(x)
}

# The internal object of a new subset with rows and cols of parentAssay
# (ref is .resolveAssay(x, parentAssay)), with no data: of the class the
# main object extends, with its names, or, below a subset made from an
# altExp, of that subset's class, with its names
.newInternal <- function(x, rows, cols, parentAssay, ref) {
  if (ref$kind != "main" && !is.null(.rowRoot(x, ref$subset)))
    return(.emptyCut(.internalAssay(.subsets(x)[[ref$subset]]), rows, cols))
  # rows and cols are relative to the parent; names come from the main object
  rootRows <- .liftIndices(x, parentAssay, rows, .rowIndices)
  rootCols <- .liftIndices(x, parentAssay, cols, .colIndices)

  a <- list(Matrix(
    nrow = length(rows),
    ncol = length(cols),
    data = 0,
    sparse = TRUE
  ))
  names(a) <- "temp"

  internalAssay <- SingleCellExperiment(assays = a)
  if (inherits(x, "SpatialExperiment"))
    internalAssay$sample_id <- x$sample_id[rootCols]
  internalAssay <- as(internalAssay, .baseClass(x))

  rownames(internalAssay) <- rownames(x)[rootRows]
  colnames(internalAssay) <- colnames(x)[rootCols]
  assay(internalAssay, withDimnames = FALSE, "temp") <- NULL
  internalAssay
}

# createSubset() with altExp: a subset whose rows are features of the
# altExp as parentAssay's subset sees it (the main object's altExp if
# parentAssay is NULL or a bare assay name), and whose columns are
# relative to that subset's, or the main object's
.createAltExpSubset <- function(x, subsetName, rows, cols, parentAssay,
                                altExp) {
  start <- .altExpStart(x, altExp, parentAssay)
  .checkAltExpParent(x, subsetName, altExp, start)
  ref <- list(kind = "altExp", object = start$object)
  rows <- .selectIndices(x, rows, start$parentAssay, ref, "row")
  cols <- .selectIndices(x, cols, start$parentAssay, ref, "col")
  scs <- AssaySubset(subsetName = subsetName, rowIndices = rows,
                     colIndices = cols, parentAssay = start$parentAssay,
                     internalAssay = .emptyCut(start$object, rows, cols),
                     altExpName = altExp)
  .subsets(x)[[subsetName]] <- scs
  x
}

# Stops if start (from .altExpStart()) is an assay of the main object's
# altExp whose name has a "/" and would be read as an assay of a subset:
# the new one, subsetName, or one that x has
.checkAltExpParent <- function(x, subsetName, altExp, start) {
  parts <- .splitQualified(start$parentAssay)
  if (is.null(start$container) && !is.null(parts)
      && parts[1] %in% c(subsetNames(x), subsetName))
    stop("'", start$parentAssay, "' of altExp '", altExp, "' can't be ",
         "'parentAssay': it would be read as assay '", parts[2],
         "' of subset '", parts[1], "'. Rename that assay, or use another ",
         "name for the subset.")
  invisible(NULL)
}

# Checks altExp and parentAssay for createSubset(altExp =) and returns
# where the subset starts: its parentAssay, recorded as an assay of the
# main object's altExp ("counts") or of a subset's view of it
# ("clean/clr"), that altExp as the main object or subset sees it, and the
# subset as container, NULL for the main object
.altExpStart <- function(x, altExp, parentAssay) {
  if (!methods::is(x, "SingleCellExperiment"))
    stop("'altExp' needs an object with altExps, such as a ",
         "SubsetSingleCellExperiment; 'x' is a ", class(x)[1], ".")
  if (!.isOneString(altExp) || !nzchar(altExp))
    stop("'altExp' must be NULL or a single, non-empty character string.")
  container <- NULL
  assayName <- parentAssay
  if (!is.null(parentAssay)) {
    parts <- .splitQualified(parentAssay)
    if (parentAssay %in% subsetNames(x)) {
      container <- parentAssay
      assayName <- NULL
    } else if (!is.null(parts) && parts[1] %in% subsetNames(x)) {
      container <- parts[1]
      assayName <- parts[2]
    }
  }
  if (!is.null(container)) {
    root <- .rowRoot(x, container)
    if (!is.null(root))
      stop("Subset '", container, "' is made from altExp '", root$altExp,
           "', so a subset of it can't use 'altExp'; leave 'altExp' out ",
           "to subset its rows.")
  }
  where <- if (is.null(container)) "the main object" else
    paste0("subset '", container, "'")
  object <- .altExpView(x, container, altExp)
  if (is.null(object))
    stop("'", altExp, "' is not an altExp of ", where, ".")
  if (!altExp %in% altExpNames(x))
    stop("'", altExp, "' is stored only in subsets; a subset can be made ",
         "only from an altExp of the main object.")
  source <- paste0("altExp '", altExp, "'")
  if (!is.null(container))
    source <- paste0(source, " of subset '", container, "'")
  if (is.null(assayName)) {
    assayName <- assayNames(object)[1]
    if (!.isOneString(assayName) || !nzchar(assayName))
      stop("'parentAssay' is needed: ", source, " has no named first ",
           "assay to make the subset from.")
  }
  if (!assayName %in% assayNames(object))
    stop("'", assayName, "' is not an assay of ", source, ".")
  if (!is.null(container))
    assayName <- paste0(container, "/", assayName)
  list(parentAssay = assayName, object = object, container = container)
}

# object cut to rows and cols, without its assays, rowData, colData,
# reducedDims, altExps, row and column pairs, trees, spatial coordinates,
# images or metadata: the internal object of a subset made from an altExp,
# of the altExp's class
#' @importMethodsFrom SpatialExperiment imgData<-
.emptyCut <- function(object, rows, cols) {
  out <- object
  assays(out, withDimnames = FALSE) <- S4Vectors::SimpleList()
  out <- out[rows, cols]
  rowData(out) <- NULL
  # a SpatialExperiment's colData must keep sample_id
  colData(out) <- colData(out)[, colnames(colData(out)) == "sample_id",
                               drop = FALSE]
  metadata(out) <- list()
  if (methods::is(out, "SingleCellExperiment")) {
    SingleCellExperiment::reducedDims(out) <- list()
    SingleCellExperiment::altExps(out) <- list()
    SingleCellExperiment::rowPairs(out) <- list()
    SingleCellExperiment::colPairs(out) <- list()
    SingleCellExperiment::int_metadata(out)[[.piecesKey]] <- NULL
  }
  if (methods::is(out, "SpatialExperiment")) {
    spatialCoords(out) <- matrix(numeric(0), nrow = ncol(out), ncol = 0)
    imgData(out) <- NULL
  }
  if (methods::is(out, "TreeSummarizedExperiment")) {
    rowTree(out) <- NULL
    colTree(out) <- NULL
  }
  out
}

.subsetAssayNames <- function(x, subsetName = NULL) {
  # the assays seen in one subset, own and linked
  if (!is.null(subsetName)) {
    .isSubset(x, subsetName)
    return(names(.assayOwners(x, subsetName)))
  }
  # the subsets, then every subset's own assays as "subset/assay"
  tempNames <- names(.subsets(x))
  for (subset in names(.subsets(x))) {
    own <- assayNames(.internalAssay(.subsets(x)[[subset]]))
    if (length(own) > 0)
      tempNames <- c(tempNames, paste0(subset, "/", own))
  }
  return(tempNames)
}

.show <- function(object) {
  callNextMethod()
  cat("subsets(", length(subsetNames(object)), "): ",
      sep = "")
  cat(subsetNames(object))
  cat("\nsubsetAssays(", length(subsetAssayNames(object)), "): ",
      sep = "")
  cat(subsetAssayNames(object))
}

.setSubsetAssay <- function(x,
                            subsetName,
                            inputMatrix,
                            subsetAssayName = NULL,
                            unlink = FALSE,
                            quiet = FALSE) {

  .isSubset(x, subsetName)
  x <- .qualifyParents(x)
  if (!is.character(subsetAssayName) || length(subsetAssayName) != 1
      || is.na(subsetAssayName) || !nzchar(subsetAssayName))
    stop("'subsetAssayName' must be a single, non-empty character string.")
  # one kept from the main object can have it (dependents = "keep")
  if (grepl("/", subsetAssayName, fixed = TRUE)
      && !subsetAssayName %in%
        assayNames(.internalAssay(.subsets(x)[[subsetName]])))
    stop("'subsetAssayName' can't contain '/', which separates a subset ",
         "from an assay name.")
  .checkUnlink(unlink)
  # a name linked from the parent is protected unless unlink allows it
  source <- .checkLinked(x, .assayOwners(x, subsetName), subsetName,
                         subsetAssayName, unlink)

  internal <- .internalAssay(.subsets(x)[[subsetName]])
  if (!identical(as.integer(dim(inputMatrix)), as.integer(dim(internal))))
    stop("'inputMatrix' must have the same dimensions as subset '",
         subsetName, "' (", nrow(internal), " x ", ncol(internal), ").")
  # the subset keeps its own names; inputMatrix may have none or the same
  .checkInputNames(rownames(inputMatrix), rownames(internal),
                   "rownames", subsetName)
  .checkInputNames(colnames(inputMatrix), colnames(internal),
                   "colnames", subsetName)

  # a subset of an object without names takes the input's names
  if (is.null(rownames(internal)))
    rownames(internal) <- rownames(inputMatrix)
  if (is.null(colnames(internal)))
    colnames(internal) <- colnames(inputMatrix)
  assay(internal, withDimnames = FALSE, subsetAssayName) <- inputMatrix
  .internalAssay(.subsets(x)[[subsetName]]) <- internal
  if (!quiet)
    .unlinkMessages(subsetName, source)

  return(x)
}

# Stops unless unlink is TRUE, FALSE or a character vector of names, which
# are of what the setter takes: "assay names", "column names" or both
.checkUnlink <- function(unlink, what = "assay names") {
  validLogical <- is.logical(unlink) && length(unlink) == 1 && !is.na(unlink)
  validNames <- is.character(unlink) && !anyNA(unlink) && all(nzchar(unlink))
  if (!validLogical && !validNames)
    stop("'unlink' must be TRUE, FALSE or a character vector of ", what,
         ".")
  invisible(NULL)
}

# TRUE if unlink allows storing the assay or column name over a linked one
.unlinks <- function(unlink, name) {
  isTRUE(unlink) || (is.character(unlink) && name %in% unlink)
}

# Says that subsetName now stores its own assay or column of each name in
# sources (from .checkUnlinked()), and where it was linked from
.unlinkMessages <- function(subsetName, sources) {
  for (i in seq_along(sources))
    message("Subset '", subsetName, "' now stores its own '",
            names(sources)[i], "', unlinked from ", sources[[i]], ".")
}

# For the assays in assayNames that subsetName sees linked from its
# parent (owners is .assayOwners(x, subsetName)), stops unless unlink
# allows storing its own, naming every one it doesn't, and returns where
# each is linked from, as .linkedSources() does
.checkLinked <- function(x, owners, subsetName, assayNames, unlink) {
  .checkUnlinked(.linkedSources(x, owners, subsetName, assayNames),
                 subsetName, unlink)
}

# Where each of the assays in assayNames that subsetName sees linked from
# its parent is linked from (for example "the main assay 'counts'", or
# "altExp 'ADT' of subset 'clean'" for a subset made from an altExp),
# named by assay; character(0) when none is linked
.linkedSources <- function(x, owners, subsetName, assayNames) {
  assayNames <- assayNames[assayNames %in% names(owners)]
  assayNames <- assayNames[owners[assayNames] != subsetName]
  if (length(assayNames) == 0)
    return(character(0))
  sources <- paste0("'", owners[assayNames], "/", assayNames, "'")
  main <- owners[assayNames] == ""
  sources[main] <- .rootSources(x, subsetName, assayNames[main])
  names(sources) <- assayNames
  sources
}

# How messages name where each of assayNames, assays of subsetName's root,
# is stored: a main assay, or for a subset made from an altExp, the altExp
# as the main object or a subset stores it
.rootSources <- function(x, subsetName, assayNames) {
  root <- .rowRoot(x, subsetName)
  if (is.null(root))
    return(paste0("the main assay '", assayNames, "'"))
  owners <- .rootAssayHolders(x, root)
  vapply(owners[assayNames], .altExpSource, character(1),
         name = root$altExp, USE.NAMES = FALSE)
}

# Stops unless unlink allows storing everything linked in sources, naming
# all that it doesn't, and returns sources: where each is linked from,
# named by assay ("altExp/assay" for an assay of an altExp), as from
# .linkedSources(), or by rowData or colData column, as from
# .planColumns(). An assay and columns can share a name.
.checkUnlinked <- function(sources, subsetName, unlink) {
  if (length(sources) == 0)
    return(character(0))
  allowed <- vapply(names(sources), .unlinks, logical(1), unlink = unlink)
  if (all(allowed))
    return(sources)
  blocked <- sources[!allowed]
  # with names in unlink, suggest adding these to them
  suggested <- unique(names(blocked))
  if (is.character(unlink))
    suggested <- unique(c(unname(unlink), suggested))
  suggested <- paste(deparse(suggested), collapse = "")
  quoted <- paste0("'", names(blocked), "'")
  linkedTo <- paste0(quoted, " to ", blocked)
  linkedTo[1] <- paste0(quoted[1], " in subset '", subsetName,
                        "' is linked to ", blocked[[1]])
  separate <- if (length(blocked) == 1) "a separate" else "separate"
  what <- paste(separate, .andList(unique(quoted)))
  stop(.andList(linkedTo), ". Set unlink = TRUE or unlink = ", suggested,
       " to store ", what, " computed on the cells of '", subsetName,
       "'.")
}

# Joins words as "a", "a and b" or "a, b and c"
.andList <- function(words) {
  n <- length(words)
  if (n < 2)
    return(paste(words, collapse = ""))
  paste(paste(words[-n], collapse = ", "), "and", words[n])
}

# A subset as a standalone object of the main object's class: the main
# object cut to the subset's rows and columns, which keeps trees, ranges,
# spatial coordinates and sample_id, with the subset's own names, assays
# and data
#' @importMethodsFrom SummarizedExperiment assays assays<-
#' @importMethodsFrom TreeSummarizedExperiment rownames<- colnames<-
.getSubsetExperiment <- function(x, subsetName, parentData = TRUE) {
  .isSubset(x, subsetName)
  .checkParentFlag(parentData, "parentData")
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  root <- .rowRoot(x, subsetName)
  out <- .subsetFrame(x, subsetName, internal, root)
  rownames(out) <- rownames(internal)
  colnames(out) <- colnames(internal)

  # every assay the subset sees, its primary assay first
  assayOrder <- names(.assayOwners(x, subsetName))
  primary <- intersect(.primaryAssayName(x, subsetName), assayOrder)
  assayOrder <- c(primary, setdiff(assayOrder, primary))
  views <- lapply(assayOrder, function(name) {
    .subsetAssayView(x, subsetName, name, withDimnames = FALSE)
  })
  names(views) <- assayOrder
  assays(out, withDimnames = FALSE) <- S4Vectors::SimpleList(views)

  rowData(out) <- .subsetData(x, subsetName, "rowData", parentData)
  colData(out) <- .subsetData(x, subsetName, "colData", parentData)
  if (methods::is(out, "SingleCellExperiment")) {
    SingleCellExperiment::reducedDims(out) <- reducedDims(internal)
    # every altExp the subset sees, its own and linked
    altExps(out, withDimnames = FALSE) <-
      altExps(.withSubsetAltExps(x, subsetName), withDimnames = FALSE)
  }
  metadata(out) <- metadata(internal)
  # coordinates the subset, or one it was made from, stores (#72); for
  # a subset made from an altExp, which stores none, also the main
  # object's
  if (methods::is(out, "SpatialExperiment")
      && (!is.null(root) || !is.null(.spatialCoordsOwner(x, subsetName))))
    spatialCoords(out) <- .subsetSpatialCoords(x, subsetName)
  # trees the subset, or one it was made from, stores (#35)
  if (methods::is(out, "TreeSummarizedExperiment"))
    out <- .withSubsetTrees(x, subsetName, out)
  out
}

# The object .getSubsetExperiment() starts from, without data: the main
# object, or for a subset made from an altExp (root from .rowRoot()) what
# its rows index (.rootObject()), cut to the subset's rows and columns
.subsetFrame <- function(x, subsetName, internal, root) {
  if (!is.null(root)) {
    container <- if (root$own) root$start else root$container
    return(.emptyCut(.rootObject(x, root),
                     .indicesIn(x, subsetName, .rowIndices),
                     .indicesIn(x, subsetName, .colIndices, container)))
  }
  out <- as(x, class(internal))
  # the main object's assays and reduced data are replaced, so not cut;
  # rownames<- and colnames<- are the generics, which keep tree links
  assays(out, withDimnames = FALSE) <- S4Vectors::SimpleList()
  if (methods::is(out, "SingleCellExperiment")) {
    SingleCellExperiment::reducedDims(out) <- list()
    altExps(out) <- list()
  }
  out[.indicesIn(x, subsetName, .rowIndices),
      .indicesIn(x, subsetName, .colIndices)]
}

# Stores what a tool added to an object from .getSubsetExperiment(); value
# replaces the subset's own data, and unchanged linked assays, altExps and
# rowData and colData columns are left out
.setSubsetExperiment <- function(x, subsetName, value, unlink, dependents) {
  .isSubset(x, subsetName)
  .checkUnlink(unlink, "assay names or column names")
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  .checkSubsetValue(internal, subsetName, value)

  # unchanged linked assays are not stored; changed ones only if unlink
  # allows it, checked before anything is stored
  x <- before <- .qualifyParents(x)
  .checkKeepsOwnParent(x, subsetName, value)
  owners <- .assayOwners(x, subsetName)
  stored <- .assaysToStore(x, subsetName, value, owners)
  # the same for the altExps' assays and for the rowData and colData
  # columns, so one error names everything unlink doesn't allow; sources
  # say where each unlinked one was linked from, for the messages once
  # everything is stored
  isSce <- methods::is(internal, "SingleCellExperiment")
  altExpPlan <- list(sources = character(0))
  .checkSubsetAltExpNames(x, subsetName, value)
  if (isSce)
    altExpPlan <- .planAltExps(x, subsetName, altExps(value))
  rowPlan <- .planColumns(x, subsetName, "rowData", rowData(value))
  colPlan <- .planColumns(x, subsetName, "colData", colData(value))
  sources <- c(.linkedSources(x, owners, subsetName, stored),
               altExpPlan$sources, rowPlan$sources, colPlan$sources)
  sources <- .checkUnlinked(sources, subsetName, unlink)

  # own assays that value no longer has are removed; the subsets made from
  # them follow dependents, at the end
  kept <- assayNames(internal) %in% assayNames(value)
  assays(internal, withDimnames = FALSE) <-
    assays(internal, withDimnames = FALSE)[kept]
  .internalAssay(.subsets(x)[[subsetName]]) <- internal
  for (name in stored)
    x <- .setSubsetAssay(x, subsetName, assay(value, name), name,
                         unlink = unlink, quiet = TRUE)

  x <- .storeColumns(x, subsetName, "rowData", rowPlan$columns)
  x <- .storeColumns(x, subsetName, "colData", colPlan$columns)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  if (isSce)
    SingleCellExperiment::reducedDims(internal) <- reducedDims(value)
  metadata(internal) <- metadata(value)
  .internalAssay(.subsets(x)[[subsetName]]) <- internal
  x <- .storeChangedSpatialCoords(x, subsetName, value)
  x <- .storeChangedTrees(x, subsetName, value)
  if (isSce)
    x <- .carryAltExps(before, .applyAltExps(x, subsetName, altExpPlan),
                       subsetName, dependents = dependents)
  else
    x <- .resolveDependents(before, x, dependents)
  .unlinkMessages(subsetName, sources)
  x
}

# Stops if value, for setSubsetExperiment(), lacks the primary assay of
# subsetName when that subset holds its own parent data (ADR 0008): its
# copy is the only one
.checkKeepsOwnParent <- function(x, subsetName, value) {
  if (!.ownsParent(x, subsetName))
    return(invisible(NULL))
  primary <- .primaryAssayName(x, subsetName)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  if (!primary %in% assayNames(internal) || primary %in% assayNames(value))
    return(invisible(NULL))
  stop("Subset '", subsetName, "' was made from '", primary, "', which ",
       "only it stores now. Keep '", primary, "' in 'value', or remove the ",
       "subset with removeSubset().")
}

# .checkAltExpAssayNames() for the altExps of value, for
# setSubsetExperiment(), if it has altExps, against those subsetName sees,
# which are built only when value has one with assays without names (#124)
.checkSubsetAltExpNames <- function(x, subsetName, value) {
  if (!methods::is(value, "SingleCellExperiment"))
    return(invisible(NULL))
  newAltExps <- altExps(value, withDimnames = FALSE)
  if (!any(vapply(as.list(newAltExps), .hasUnnamedAssays, logical(1))))
    return(invisible(NULL))
  seen <- .withSubsetAltExps(x, subsetName)
  .checkAltExpAssayNames(altExps(seen, withDimnames = FALSE), newAltExps)
}

# Names of the assays of value, for setSubsetExperiment(), that subsetName
# stores: those not linked from its parent (owners is
# .assayOwners(x, subsetName)) and linked ones with other values
.assaysToStore <- function(x, subsetName, value, owners) {
  linked <- names(owners)[owners != subsetName]
  stored <- character(0)
  for (name in assayNames(value)) {
    if (!name %in% linked
        || !.sameAssay(assay(value, name),
                       .subsetAssayView(x, subsetName, name)))
      stored <- c(stored, name)
  }
  stored
}

# Stops unless value, for setSubsetExperiment(), has the class, dimensions
# and row and column names of subsetName's internal object, and assays
# that all have names
.checkSubsetValue <- function(internal, subsetName, value) {
  if (!identical(as.character(class(value)), as.character(class(internal))))
    stop("'value' must be a ", class(internal), ", the class of the main ",
         "object, as returned by getSubsetExperiment().")
  if (!identical(as.integer(dim(value)), as.integer(dim(internal))))
    stop("'value' must have the same dimensions as subset '", subsetName,
         "' (", nrow(internal), " x ", ncol(internal), "). To keep fewer ",
         "rows or columns, create a subset with createSubset().")
  # matching names show value's rows and columns weren't reordered
  for (what in c("rownames", "colnames")) {
    getNames <- match.fun(what)
    if (!is.null(getNames(internal))
        && !identical(getNames(value), getNames(internal)))
      stop("The ", what, " of 'value' must be the ", what, " of subset '",
           subsetName, "', in the same order.")
  }
  # assays are stored by name (#132)
  if (.hasUnnamedAssays(value))
    stop("Assays without names are not supported. Name every assay of ",
         "'value' with assayNames<- first.")
  invisible(NULL)
}

# TRUE if two assays hold the same values, whatever their dimnames, type
# (integer or double) or class (for example dense or sparse)
.sameAssay <- function(a, b) {
  dimnames(a) <- NULL
  dimnames(b) <- NULL
  if (identical(a, b))
    return(TRUE)
  # all.equal() has methods for the Matrix package's classes. For others,
  # such as DelayedMatrix, it compares nothing and returns TRUE.
  blocks <- isS4(a) && isS4(b)
  if (blocks)
    blocks <- !methods::is(a, "Matrix") || !methods::is(b, "Matrix")
  compare <- function(a, b) {
    if (blocks)
      return(.sameBlocks(a, b))
    all.equal(a, b, tolerance = 0, check.attributes = FALSE)
  }
  isTRUE(tryCatch(compare(a, b), error = function(e) FALSE))
}

# TRUE if two arrays of any class hold the same values, reading about size
# of them at a time, as a delayed matrix may not fit in memory
.sameBlocks <- function(a, b, size = 1e7) {
  if (!identical(as.integer(dim(a)), as.integer(dim(b))))
    return(FALSE)
  same <- function(a, b) {
    isTRUE(all.equal(a, b, tolerance = 0, check.attributes = FALSE))
  }
  if (length(dim(a)) != 2)
    return(same(as.array(a), as.array(b)))
  width <- max(1, floor(size / max(1, nrow(a))))
  for (first in seq(1, max(1, ncol(a)), by = width)) {
    cols <- seq_len(min(width, ncol(a) - first + 1)) + first - 1
    if (!same(as.matrix(a[, cols, drop = FALSE]),
              as.matrix(b[, cols, drop = FALSE])))
      return(FALSE)
  }
  TRUE
}

# Stops unless inputNames are NULL or the same as the subset's current
# names, in the same order. what is "rownames" or "colnames".
.checkInputNames <- function(inputNames, currentNames, what, subsetName) {
  if (is.null(inputNames) || is.null(currentNames))
    return(invisible(NULL))
  if (!identical(as.character(inputNames), as.character(currentNames)))
    stop("The ", what, " of 'inputMatrix' must be NULL or the same as the ",
         what, " of subset '", subsetName, "', in the same order.")
}

`.assay<-` <- function(x, i, ..., subsetAssayName = NULL, value) {
  .checkAssayI(i)
  # used by assays<-, which assay<- of the main object calls
  .dependentsArg(list(...))
  unlink <- list(...)[["unlink"]]
  if (is.null(unlink))
    unlink <- FALSE
  .checkUnlink(unlink)
  # "subset/assay" stores into that subset
  if (grepl("/", i, fixed = TRUE) && !i %in% assayNames(x)) {
    parts <- .qualifiedParts(x, i)
    if (!is.null(subsetAssayName))
      stop(.subsetAssayNameMisuse(i, qualified = TRUE))
    return(setSubsetAssay(x, parts[1], value, parts[2], unlink = unlink))
  }
  # a subset name stores the assay inside that subset
  if (i %in% subsetNames(x)) {
    if (is.null(subsetAssayName))
      stop("'subsetAssayName' is needed to store an assay inside subset '",
           i, "'.")
    x <- setSubsetAssay(
      x = x,
      subsetName = i,
      inputMatrix = value,
      subsetAssayName = subsetAssayName,
      unlink = unlink
    )
    # only after setSubsetAssay() has checked and stored value
    message("Storing assay inside subset '", i, "'.")
    x
  } else {
    if (!is.null(subsetAssayName))
      stop(.subsetAssayNameMisuse(i, qualified = FALSE))
    if (!isFALSE(unlink) && length(unlink) > 0)
      stop("'unlink' only applies when storing an assay in a subset.")
    callNextMethod(x, i, ..., value = value)
  }
}

.subsetParent <- function(x, subsetName) {
  .checkSubsetName(subsetName)
  ref <- .resolveAssay(x, subsetName)
  if (is.null(ref) || ref$kind == "main") {
    stop(subsetName, " subset does not exist. 'subsetName' must be the ",
         "name of a subset or a \"subset/assay\".")
  }
  current <- ref$subset
  parentList <- list()
  # an assay seen in a subset has that subset as its first parent
  if (ref$kind == "visible")
    parentList <- c(parentList, current)
  else if (is.null(.parentAssay(.subsets(x)[[current]])))
    return(NULL)
  # up the chain from the subset: the parent each subset names, if it is
  # a "P/assay", then the subset P it is in
  chain <- .subsetChain(x, current)
  for (i in rev(seq_along(chain))) {
    subset <- .subsets(x)[[chain[i]]]
    parent <- .parentAssay(subset)
    if (is.null(parent))
      return(parentList)
    # an assay of an altExp, "altExp/assay" or "P/altExp/assay"
    altExp <- .rootAltExp(subset)
    if (!is.null(altExp)) {
      parts <- .splitQualified(parent)
      if (i > 1 && !is.null(parts))
        parent <- paste(parts[1], altExp, parts[2], sep = "/")
      else
        parent <- paste0(altExp, "/", parent)
    }
    # the outermost subset's parent is a main assay, or a name in an old
    # object that resolves to nothing
    if (i == 1)
      return(c(parentList, parent))
    if (parent != chain[i - 1])
      parentList <- c(parentList, parent)
    parentList <- c(parentList, chain[i - 1])
  }
}

.subsetSummary <- function(x) {
  cat("Main assay(s):\n",
      assayNames(x),
      "\n\n")
  cat("Subset(s):\n")
  if (!is.null(subsetNames(x))) {
    nameCol <- list()
    dimCol <- list()
    parentCol <- list()
    assaysCol <- list()
    reducedDimsCol <- list()
    altExpsCol <- list()

    for (i in seq_along(subsetNames(x))) {
      parent <- subsetParent(x, subsetNames(x)[i])
      # a subset that holds its own parent data (ADR 0008)
      if (length(parent) > 0 && .ownsParent(x, subsetNames(x)[i]))
        parent[[1]] <- paste(parent[[1]], "(own copy)")
      nameCol[[i]] <- subsetNames(x)[i]
      parentCol[[i]] <-
        paste(unlist(parent), collapse = " -> ")
      if (is.null(assayNames(.internalAssay(.subsets(x)[[i]])))) {
        assaysCol[[i]] <- ""
      } else {
        assaysCol[[i]] <-
          paste(unlist(assayNames(.internalAssay(.subsets(x)[[i]]))),
                collapse = ", ")
      }
      dimCol[[i]] <-
        paste(unlist(subsetDim(x, subsetNames(x)[i])), collapse = ", ")
      if (inherits(x, "SingleCellExperiment")) {
        reducedDimsCol[[i]] <-
          paste(unlist(reducedDimNames(x, subsetName = subsetNames(x)[i])),
                collapse = ", ")
        altExpsCol[[i]] <-
          paste(unlist(altExpNames(x, subsetName = subsetNames(x)[i])),
                collapse = ", ")
      }
    }

    df <- data.frame(
      Name = as.character(nameCol),
      Dim = as.character(dimCol),
      Parent = as.character(parentCol)
    )

    if (length(which(as.character(assaysCol) == "")) != subsetCount(x)) {
      df <- cbind(df, Assays = as.character(assaysCol))
    }

    if (inherits(x, "SingleCellExperiment")) {
      if (length(which(as.character(altExpsCol) == "")) != subsetCount(x)) {
        df <- cbind(df, AltExperiments = as.character(altExpsCol))
      }

      if (length(which(as.character(reducedDimsCol) == "")) != subsetCount(x)) {
        df <- cbind(df, ReducedDims = as.character(reducedDimsCol))
      }
    }

    print(df)
  } else {
    cat("NULL\n")
  }
}

#' @title Alternative experiments of subsets in ExperimentSubset objects
#' @description Get or set the alternative experiments (\code{altExps}) of
#'   a subset by naming it with \code{subsetName}. Without
#'   \code{subsetName}, these methods act on the main object, as for
#'   \code{SingleCellExperiment}. They exist for the classes that extend
#'   \code{SingleCellExperiment}: \code{SubsetSingleCellExperiment},
#'   \code{SubsetSpatialExperiment} and \code{SubsetTreeSummarizedExperiment}.
#' @details A subset sees the main object's altExps, and those stored on
#'   the subsets it was made from, cut to its own columns (cells). Their
#'   rows (features, such as the proteins of an ADT altExp) are not cut: a
#'   subset's \code{rows} pick features of the main object only. These
#'   altExps are linked, as assays are: the subset sees their current
#'   values, and stores only what it changes.
#'
#'   Storing an altExp in a subset with \code{altExp<-} or \code{altExps<-}
#'   compares it with the linked one of the same name, assay by assay:
#'   \itemize{
#'     \item A new assay is stored as the subset's own, and the linked
#'       assays stay linked.
#'     \item An assay with the values of the linked one is not stored.
#'     \item An assay with other values than the linked one needs
#'       \code{unlink}, named as \code{"altExpName/assayName"}, such as
#'       \code{"ADT/counts"}.
#'     \item rowData, colData, metadata and reducedDims are stored when
#'       they differ from the linked altExp's, and then replace them whole.
#'       An empty one shows the linked one, so a subset can't clear them.
#'       Other parts, such as the altExp's own altExps, \code{colPairs} and
#'       \code{rowPairs}, always come from the linked altExp.
#'     \item An assay the subset already stores itself, after an unlink, is
#'       not linked, so storing it again needs no \code{unlink}.
#'     \item An altExp with other rows, rownames or class than the linked
#'       one replaces it entirely, so every linked assay counts as changed.
#'       It keeps replacing it for as long as the subset stores it, even if
#'       the linked altExp later has the same rows, and so does an altExp a
#'       subset stores while nothing of that name is linked. To add to the
#'       linked altExp instead, remove the subset's with
#'       \code{altExp(x, e, subsetName = s) <- NULL} and store it again.
#'   }
#'   A subset can't remove or rename a linked altExp, or give one of its own
#'   the name of another altExp it sees: an altExp missing
#'   from \code{value} in \code{altExps<-} stays visible, and
#'   \code{altExp(x, e, subsetName = s) <- NULL} removes only what the
#'   subset stores, so the linked altExp shows again.
#'
#'   Changes to a linked altExp carry along to the subsets below it, made
#'   from the main object or from the subset that stores it. Its new values
#'   show in them. Renaming it renames what they store of it. Removing it,
#'   or storing it with other rows or another class, drops what they added
#'   to it, with a warning; an altExp a subset stores whole is kept.
#'
#'   When that removes an assay or an altExp that subsets were made from, it
#'   stops unless \code{dependents} says what happens to them (see
#'   \code{\link{removeSubset}}). The same holds when a subset's
#'   \code{altExp<-} or \code{altExps<-} removes an assay of an altExp it
#'   stores.
#'
#'   Every assay of an altExp needs a name that is not empty or \code{NA},
#'   with or without \code{subsetName}. An altExp with assays without
#'   names can't be added, and one saved with them can be stored again
#'   only with its assays unchanged, for example with new \code{colData}
#'   or under a new name.
#'
#'   A subset can also be made from an altExp, with its own features, by
#'   \code{createSubset(altExp =)}; see \code{\link{createSubset}}. Such a
#'   subset sees only the altExps it, or a subset it was made from, stores.
#' @param x An \code{ExperimentSubset} object.
#' @param e \code{character(1)} or \code{integer(1)} The name or position
#'   of the alternative experiment. Leave it out for the first one. With
#'   \code{subsetName}, positions follow \code{altExpNames()}.
#' @param withDimnames \code{logical(1)} Passed on to
#'   \code{\link[SingleCellExperiment]{altExp<-}} or \code{altExps<-}.
#'   Default \code{TRUE}.
#' @param withColData \code{logical(1)} Passed on to
#'   \code{\link[SingleCellExperiment]{altExp<-}} or \code{altExps<-}.
#'   Default \code{FALSE}.
#' @param ... \describe{
#'     \item{\code{subsetName}}{\code{character(1)} Name of the subset whose
#'       alternative experiments to get or set. Leave it out for the main
#'       object's.}
#'     \item{\code{unlink}}{For \code{altExp<-} and \code{altExps<-} with
#'       \code{subsetName}: \code{TRUE}, \code{FALSE} or a character vector
#'       of \code{"altExpName/assayName"} names. Store assays of
#'       \code{value} that have the name of a linked altExp assay but
#'       different values: with \code{TRUE}, every such assay; with names,
#'       only those. Any other such assay is an error, and nothing is
#'       stored. A message names each assay that is unlinked. Default
#'       \code{FALSE}. Any other value is an error without
#'       \code{subsetName}.}
#'     \item{\code{dependents}}{For \code{altExp<-} and \code{altExps<-}:
#'       \code{"error"}, \code{"keep"} or \code{"remove"}, what happens to
#'       the subsets made from an assay or an altExp that goes; see
#'       \code{\link{removeSubset}}. Default \code{"error"}.}
#'   }
#'   Other arguments are passed on to the \code{SingleCellExperiment}
#'   method. With \code{subsetName}, \code{altExpNames()} and
#'   \code{altExpNames<-} ignore other arguments.
#' @param value For \code{altExp<-}, a \code{SummarizedExperiment} with one
#'   column per column of the subset (or of the main object). For
#'   \code{altExps<-}, a list of them. For \code{altExpNames<-}, a
#'   \code{character} vector of new names, one for each name
#'   \code{altExpNames()} returns; with \code{subsetName}, they must all
#'   differ, and only the subset's own altExps can get new names.
#' @return \code{altExp()} returns a \code{SummarizedExperiment},
#'   \code{altExps()} a list of them and \code{altExpNames()} a
#'   \code{character} vector. With \code{subsetName}, these are every
#'   altExp the subset sees: the main object's first, then those stored
#'   only on subsets. The setters return \code{x} with the change made.
#' @seealso \code{\link[SingleCellExperiment]{altExps}}
#' @name ExperimentSubset-altExp
#' @examples
#' # an object with 10 genes and 20 cells
#' set.seed(1)
#' counts <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("cell", 1:20)
#' es <- ExperimentSubset(list(counts = counts))
#' # counts of 2 proteins in the same 20 cells, as an altExp
#' adtCounts <- matrix(rpois(40, lambda = 20), nrow = 2)
#' rownames(adtCounts) <- c("CD3", "CD4")
#' altExp(es, "ADT") <- SummarizedExperiment(list(counts = adtCounts))
#' # a subset of the first 5 genes and the first 8 cells
#' es <- createSubset(es, subsetName = "first", rows = 1:5, cols = 1:8)
#' # the subset sees ADT for its 8 cells, with both proteins
#' altExpNames(es, subsetName = "first")
#' adt <- altExp(es, "ADT", subsetName = "first")
#' dim(adt)
#' # add an assay to ADT in the subset only; ADT's counts stay linked
#' assay(adt, "logcounts") <- log1p(assay(adt, "counts"))
#' altExp(es, "ADT", subsetName = "first") <- adt
#' assayNames(altExp(es, "ADT", subsetName = "first"))
#' assayNames(altExp(es, "ADT"))
#' # a changed linked assay needs unlink
#' assay(adt, "counts") <- assay(adt, "counts") + 1L
#' altExp(es, "ADT", subsetName = "first", unlink = "ADT/counts") <- adt
NULL

#' @importMethodsFrom SingleCellExperiment altExp
.altExp <- function(x, e, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist)) {
    if (missing(e))
      return(callNextMethod(x, ...))
    return(callNextMethod(x, e, ...))
  }
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .checkCanStore(.internalAssay(.subsets(x)[[subsetName]]), subsetName,
                 "SingleCellExperiment", "altExps")
  # only the altExp asked for is built; for anything else, all of them,
  # so the SingleCellExperiment method gives its usual error
  visible <- .altExpHolders(x, subsetName)$names
  name <- .altExpName(if (missing(e)) 1L else e, visible)
  if (!is.null(name)) {
    internal <- .withSubsetAltExps(x, subsetName, only = name)
    return(do.call(altExp, c(list(internal, name), .otherArgs(...))))
  }
  internal <- .withSubsetAltExps(x, subsetName)
  # a missing e can't be passed into a second S4 dispatch
  if (missing(e))
    return(do.call(altExp, c(list(internal), .otherArgs(...))))
  do.call(altExp, c(list(internal, e), .otherArgs(...)))
}

# The name of the altExp that e (a name or position) picks in visible;
# NULL if it picks none
.altExpName <- function(e, visible) {
  if (is.character(e) && length(e) == 1 && e %in% visible)
    return(e)
  if (is.numeric(e) && length(e) == 1 && !is.na(e) && e >= 1
      && e <= length(visible) && e == round(e))
    return(visible[e])
  NULL
}

#' @importMethodsFrom SingleCellExperiment altExps
.altExps <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  if (!.holdsSce(x, subsetName))
    return(S4Vectors::SimpleList())
  internal <- .withSubsetAltExps(x, subsetName)
  do.call(altExps, c(list(internal), .otherArgs(...)))
}

#' @importMethodsFrom SingleCellExperiment altExpNames
.altExpNames <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .altExpHolders(x, subsetName)$names
}

#' @importMethodsFrom SingleCellExperiment altExpNames<-
`.altExpNames<-` <- function(x, ..., value) {
  arglist <- list(...)
  # as SingleCellExperiment, which has no method for other values (#105)
  if (!is.character(value))
    stop("'value' must be a character vector of altExp names.")
  if (!"subsetName" %in% names(arglist)) {
    # the method of the class x extends, found by dispatch on that class:
    # from the character method, callNextMethod() can pick the package's
    # own "ANY" method instead, depending on which class unions are
    # loaded, and that method has no next method (#105)
    setAltExpNames <- methods::selectMethod(
      "altExpNames<-", c(.baseClass(x), "character")
    )
    out <- setAltExpNames(x, ..., value = value)
    return(.carryAltExps(x, out, "",
                         .renamed(altExpNames(x), altExpNames(out))))
  }
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .checkCanStore(.internalAssay(.subsets(x)[[subsetName]]), subsetName,
                 "SingleCellExperiment", "altExps")
  visible <- .altExpHolders(x, subsetName)$names
  if (length(value) != length(visible) || anyNA(value)
      || anyDuplicated(value) > 0)
    stop("'value' must give one different name for each of the ",
         length(visible), " altExps of subset '", subsetName, "'.")
  # every linked name is visible, so with names that differ an own altExp
  # can't take a linked name, which it would hide without unlink
  linked <- .altExpHolders(x, subsetName, own = FALSE)
  for (i in which(visible %in% linked$names & visible != value)) {
    holders <- linked$holders[[match(visible[i], linked$names)]]
    stop("Subset '", subsetName, "' can't rename '", visible[i],
         "', which is linked to ",
         .altExpSource(visible[i], holders[1]), ".")
  }
  before <- x
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  own <- altExpNames(internal)
  newOwn <- value[match(own, visible)]
  internal <- .setPieces(internal, .renamePieces(internal, own, newOwn,
                                                 rep(FALSE, length(own))))
  altExpNames(internal) <- newOwn
  .internalAssay(.subsets(x)[[subsetName]]) <- internal
  .carryAltExps(before, x, subsetName,
                .renamed(own, altExpNames(internal)))
}

# New names, named by old name, of the altExps or main assays whose name
# changed; an NA name changes when it becomes a name (#137)
.renamed <- function(oldNames, newNames) {
  changed <- (oldNames != newNames) %in% TRUE |
    is.na(oldNames) != is.na(newNames)
  names(newNames) <- oldNames
  newNames[changed]
}

#' @importMethodsFrom SingleCellExperiment altExp<-
`.altExp<-` <- function(x, e, ..., value) {
  arglist <- list(...)
  unlink <- .unlinkArg(arglist)
  dependents <- .dependentsArg(arglist)
  if (!"subsetName" %in% names(arglist)) {
    # without e, SingleCellExperiment's method calls this setter again for
    # the first altExp, without dependents (#162), and the changes would be
    # carried to the subsets twice (#166)
    if (missing(e) && length(altExpNames(x)) > 0)
      return(`altExp<-`(x, 1L, ..., value = value))
    if (missing(e))
      out <- callNextMethod(x, ..., value = value)
    else
      out <- callNextMethod(x, e, ..., value = value)
    .checkAltExpAssayNames(altExps(x, withDimnames = FALSE),
                           altExps(out, withDimnames = FALSE))
    return(.carryAltExps(x, out, "", dependents = dependents))
  }
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .checkCanStore(.internalAssay(.subsets(x)[[subsetName]]), subsetName,
                 "SingleCellExperiment", "altExps")
  # the SingleCellExperiment method checks value and handles e,
  # withDimnames and withColData on everything the subset sees
  internal <- .withSubsetAltExps(x, subsetName)
  current <- altExps(internal, withDimnames = FALSE)
  if (missing(e))
    args <- c(list(internal), .otherArgs(...), list(value = value))
  else
    args <- c(list(internal, e), .otherArgs(...), list(value = value))
  internal <- do.call(`altExp<-`, args)
  .checkAltExpAssayNames(current, altExps(internal, withDimnames = FALSE))
  .storeAltExps(x, subsetName, altExps(internal, withDimnames = FALSE),
                unlink, dependents)
}

#' @importMethodsFrom SingleCellExperiment altExps<-
`.altExps<-` <- function(x, ..., value) {
  arglist <- list(...)
  unlink <- .unlinkArg(arglist)
  dependents <- .dependentsArg(arglist)
  if (!"subsetName" %in% names(arglist)) {
    out <- callNextMethod(x, ..., value = value)
    .checkAltExpAssayNames(altExps(x, withDimnames = FALSE),
                           altExps(out, withDimnames = FALSE))
    return(.carryAltExps(x, out, "", dependents = dependents))
  }
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .checkCanStore(.internalAssay(.subsets(x)[[subsetName]]), subsetName,
                 "SingleCellExperiment", "altExps")
  internal <- .withSubsetAltExps(x, subsetName)
  current <- altExps(internal, withDimnames = FALSE)
  args <- c(list(internal), .otherArgs(...), list(value = value))
  internal <- do.call(`altExps<-`, args)
  .checkAltExpAssayNames(current, altExps(internal, withDimnames = FALSE))
  .storeAltExps(x, subsetName, altExps(internal, withDimnames = FALSE),
                unlink, dependents)
}

# The unlink argument of the altExp, rowData and colData setters, checked;
# FALSE if not given. It only applies with subsetName. what is as for
# .checkUnlink().
.unlinkArg <- function(arglist, what = "assay names") {
  unlink <- arglist[["unlink"]]
  if (is.null(unlink))
    return(FALSE)
  .checkUnlink(unlink, what)
  if (!"subsetName" %in% names(arglist) && !isFALSE(unlink)
      && length(unlink) > 0)
    stop("'unlink' only applies when storing in a subset.")
  unlink
}

# The altExps a subset sees: their names, the main object's first, then
# those stored only on subsets down the chain; and for each, where it is
# stored, top first: "" for the main object, or a subset name. With
# own = FALSE, what the subset sees linked, without its own altExps. A
# subset made from an altExp, and those made from it, see only the altExps
# stored from that subset down.
#' @importMethodsFrom SingleCellExperiment altExpNames
.altExpHolders <- function(x, subsetName, own = TRUE) {
  root <- .rowRoot(x, subsetName)
  chain <- .rootChain(.subsetChain(x, subsetName), root)
  if (!own)
    chain <- chain[-length(chain)]
  names <- if (is.null(root)) altExpNames(x) else character(0)
  holders <- rep(list(""), length(names))
  for (subset in chain) {
    for (name in .storedAltExpNames(.internalAssay(.subsets(x)[[subset]]))) {
      i <- match(name, names)
      if (is.na(i)) {
        names <- c(names, name)
        holders <- c(holders, list(subset))
      } else {
        holders[[i]] <- c(holders[[i]], subset)
      }
    }
  }
  list(names = names, holders = holders)
}

# How an error or message names where an altExp is stored
.altExpSource <- function(name, holder) {
  if (holder == "")
    return(paste0("the main altExp '", name, "'"))
  paste0("altExp '", name, "' of subset '", holder, "'")
}

# The altExp called name as subsetName sees it, built from the parts
# stored in holders (from .altExpHolders()), top first, each cut to the
# subset's columns. A piece (see .isPiece() and .mergesInto()) adds its
# assays, each hiding one of the same name, and replaces rowData, colData,
# metadata and reducedDims that it has; a whole altExp replaces the
# altExp. Returns the altExp and, named by assay, where each assay with a
# name is stored (.partOwners()).
.subsetAltExpView <- function(x, subsetName, name, holders) {
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  view <- NULL
  owners <- character(0)
  for (holder in holders) {
    if (holder == "") {
      part <- .storedAltExp(x, name)
      part <- part[, .indicesIn(x, subsetName, .colIndices)]
    } else {
      part <- .storedAltExp(.internalAssay(.subsets(x)[[holder]]), name)
      if (holder != subsetName)
        part <- part[, .indicesIn(x, subsetName, .colIndices, holder)]
    }
    partOwners <- .partOwners(holder, part)
    if (!.mergesInto(view, part, .holderRole(x, holder, name))) {
      view <- part
      owners <- partOwners
      next
    }
    view <- .mergeAltExpPart(view, part)
    owners[names(partOwners)] <- partOwners
  }
  if (!is.null(colnames(internal)))
    colnames(view) <- colnames(internal)
  list(altExp = view, owners = owners)
}

# The altExp called name as stored in object, without its dimnames set
#' @importMethodsFrom SingleCellExperiment altExps
.storedAltExp <- function(object, name) {
  altExps(object, withDimnames = FALSE)[[match(name, altExpNames(object))]]
}

# TRUE if a subset's part of an altExp adds to the linked one rather than
# replacing it: the same class, number of rows and rownames
.sameAltExpShape <- function(linked, part) {
  identical(class(linked), class(part)) && nrow(linked) == nrow(part) &&
    identical(rownames(linked), rownames(part))
}

# The linked altExp with a subset's part of the same shape merged in
.mergeAltExpPart <- function(view, part) {
  for (name in assayNames(part))
    assay(view, name, withDimnames = FALSE) <-
      assay(part, name, withDimnames = FALSE)
  if (ncol(rowData(part)) > 0)
    rowData(view) <- rowData(part)
  if (ncol(colData(part)) > 0)
    colData(view) <- colData(part)
  if (length(metadata(part)) > 0)
    metadata(view) <- metadata(part)
  if (methods::is(part, "SingleCellExperiment")
      && length(SingleCellExperiment::reducedDims(part)) > 0)
    SingleCellExperiment::reducedDims(view, withDimnames = FALSE) <-
      SingleCellExperiment::reducedDims(part, withDimnames = FALSE)
  view
}

# A copy of subsetName's internal object holding every altExp the subset
# sees, or only the one called only, for the SingleCellExperiment altExp
# methods to run on
.withSubsetAltExps <- function(x, subsetName, only = NULL) {
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  visible <- .altExpHolders(x, subsetName)
  if (!is.null(only)) {
    i <- match(only, visible$names)
    visible <- list(names = only, holders = visible$holders[i])
  }
  views <- lapply(seq_along(visible$names), function(i) {
    .subsetAltExpView(x, subsetName, visible$names[i],
                      visible$holders[[i]])$altExp
  })
  names(views) <- visible$names
  SingleCellExperiment::altExps(internal, withDimnames = FALSE) <- views
  internal
}

# Stores value, every altExp subsetName should see, as the subset's own
# altExps, with the unlink rule for changed linked assays, and says which
# assays are unlinked; the subsets made from an assay that goes follow
# dependents
.storeAltExps <- function(x, subsetName, value, unlink,
                          dependents = "error") {
  plan <- .planAltExps(x, subsetName, value)
  sources <- .checkUnlinked(plan$sources, subsetName, unlink)
  x <- .carryAltExps(x, .applyAltExps(x, subsetName, plan), subsetName,
                     dependents = dependents)
  .unlinkMessages(subsetName, sources)
  x
}

# What subsetName stores to see the altExps in value (a named list): for
# each, NULL if the linked altExp is the same, the value whole if nothing
# is linked under its name or its shape differs, or else a piece with only
# the assays, rowData, colData, metadata and reducedDims that differ; and
# the names of the pieces.
# Also, named "altExp/assay", where each changed linked assay is linked
# from, for the unlink check; an assay the subset already stores itself
# is no longer linked.
# kept is for a subset that dependents = "keep" leaves seeing what it saw
# (.changedAssays()): an altExp that can't be split into a piece because
# of assays without names is stored whole.
.planAltExps <- function(x, subsetName, value, kept = FALSE) {
  linked <- .altExpHolders(x, subsetName, own = FALSE)
  current <- .altExpHolders(x, subsetName)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  parts <- vector("list", length(value))
  names(parts) <- names(value)
  sources <- character(0)
  pieces <- character(0)
  for (i in seq_along(value)) {
    name <- names(value)[i]
    new <- value[[i]]
    j <- match(name, linked$names)
    if (is.na(j)) {
      parts[[i]] <- new
      next
    }
    old <- .subsetAltExpView(x, subsetName, name, linked$holders[[j]])
    changed <- names(old$owners)
    holders <- current$holders[[match(name, current$names)]]
    stored <- holders[length(holders)] == subsetName
    # a whole altExp the subset stores stays whole
    whole <- stored && .storedWhole(.storedAltExp(internal, name),
                                    .isPiece(internal, name))
    own <- NULL
    if (!whole && .sameAltExpShape(old$altExp, new))
      own <- .changedAssays(old$altExp, new, name, kept)
    if (is.null(own)) {
      parts[[i]] <- new
    } else {
      changed <- own
      parts[i] <- list(.altExpPart(old$altExp, new, changed))
      pieces <- c(pieces, name)
    }
    # keep doesn't check unlink
    if (kept)
      next
    # what the subset stores itself is no longer linked
    if (stored) {
      seen <- .subsetAltExpView(x, subsetName, name, holders)$owners
      changed <- intersect(changed, names(seen)[seen != subsetName])
    }
    changed <- intersect(changed, names(old$owners))
    if (length(changed) > 0) {
      changedSources <- vapply(old$owners[changed], .altExpSource,
                               character(1), name = name)
      names(changedSources) <- paste0(name, "/", changed)
      sources <- c(sources, changedSources)
    }
  }
  list(parts = parts, sources = sources, pieces = pieces)
}

# Names of the assays of new that old doesn't have or holds other values
# for. Assays are matched by name, so if either has assays without names,
# stops unless new's assays are old's, unchanged (#121); name is the
# altExp's, for the message. With kept, for a subset that dependents =
# "keep" leaves seeing what it saw, the assays with names are compared as
# usual if those without are unchanged, in the same places, and NULL is
# returned if not, for the altExp to be stored whole (#135).
.changedAssays <- function(old, new, name, kept = FALSE) {
  if (.hasUnnamedAssays(old) || .hasUnnamedAssays(new)) {
    if (!kept) {
      .checkSameAssays(old, new, name)
      return(character(0))
    }
    if (!.sameUnnamedAssays(old, new))
      return(NULL)
  }
  changed <- character(0)
  for (assayName in assayNames(new)[!.unnamedAt(new)]) {
    if (!assayName %in% assayNames(old)
        || !.sameAssay(assay(new, assayName, withDimnames = FALSE),
                       assay(old, assayName, withDimnames = FALSE)))
      changed <- c(changed, assayName)
  }
  changed
}

# TRUE if object has assays and any of them has no name: NULL, "" or NA
.hasUnnamedAssays <- function(object) {
  any(.unnamedAt(object))
}

# For each assay of object, TRUE if it has no name: NULL, "" or NA
.unnamedAt <- function(object) {
  n <- assayNames(object)
  if (is.null(n))
    return(rep(TRUE, length(assays(object, withDimnames = FALSE))))
  .isUnnamed(n)
}

# For each of names, TRUE if it is no name: "" or NA
.isUnnamed <- function(names) {
  is.na(names) | !nzchar(names)
}

# TRUE if old and new have their assays without names in the same places,
# with the same names ("" or NA) and values
.sameUnnamedAssays <- function(old, new) {
  at <- which(.unnamedAt(old))
  identical(at, which(.unnamedAt(new))) &&
    .sameAssayList(assays(new, withDimnames = FALSE)[at],
                   assays(old, withDimnames = FALSE)[at])
}

# Stops if an altExp in value, a named list of altExps, has assays without
# names, unless it is one of current, the altExps before the change, with
# the same assays, as in an object saved with them: under the same name,
# or renamed, under a name of current's that value no longer has. Each of
# current stands for one altExp of value at most, so copies, also under
# the same name, stop (#121, #124). One that changes an altExp current
# has under its name gets #121's message.
.checkAltExpAssayNames <- function(current, value) {
  current <- as.list(current)
  value <- as.list(value)
  currentNames <- names(current)
  if (is.null(currentNames))
    currentNames <- character(0)
  renamable <- !currentNames %in% names(value)
  used <- rep(FALSE, length(current))
  for (i in seq_along(value)) {
    new <- value[[i]]
    if (!.hasUnnamedAssays(new))
      next
    name <- names(value)[i]
    sameName <- which(!used & currentNames == name)
    candidates <- c(sameName, which(!used & renamable))
    newAssays <- assays(new, withDimnames = FALSE)
    same <- vapply(current[candidates], function(old) {
      .sameAssayList(assays(old, withDimnames = FALSE), newAssays)
    }, logical(1))
    if (any(same)) {
      used[candidates[which(same)[1]]] <- TRUE
      next
    }
    if (length(sameName) == 0)
      stop("altExp '", name, "' has assays without names. Name them with ",
           "assayNames<- first.")
    .checkSameAssays(current[[sameName[1]]], new, name)
  }
  invisible(NULL)
}

# Stops unless new has old's assays, with the same names, in the same
# order and with the same values; name is the altExp's
.checkSameAssays <- function(old, new, name) {
  oldAssays <- assays(old, withDimnames = FALSE)
  newAssays <- assays(new, withDimnames = FALSE)
  same <- length(oldAssays) == length(newAssays) &&
    identical(names(oldAssays), names(newAssays)) &&
    all(mapply(.sameAssay, as.list(newAssays), as.list(oldAssays)))
  if (!same)
    stop("altExp '", name, "' has assays without names, so changes to ",
         "its assays can't be stored. Name them with assayNames<- first.")
}

# new, of the same shape as the linked altExp old, without what old
# already has: assays other than own (from .changedAssays()), and rowData,
# colData, metadata and reducedDims that are the same. NULL if nothing
# differs.
.altExpPart <- function(old, new, own) {
  part <- new
  # a logical match, since indexing by character fails when new's assays
  # have no names, even with own empty (#121)
  assays(part, withDimnames = FALSE) <-
    assays(new, withDimnames = FALSE)[assayNames(new) %in% own]
  if (.sameColumns(rowData(new), rowData(old)))
    rowData(part) <- rowData(part)[, 0]
  if (.sameColumns(colData(new), colData(old)))
    colData(part) <- colData(part)[, 0]
  if (identical(metadata(new), metadata(old)))
    metadata(part) <- list()
  hasReducedDims <- methods::is(part, "SingleCellExperiment") &&
    length(SingleCellExperiment::reducedDims(part)) > 0
  sameReducedDims <- hasReducedDims && .sameAssayList(
    SingleCellExperiment::reducedDims(new, withDimnames = FALSE),
    SingleCellExperiment::reducedDims(old, withDimnames = FALSE)
  )
  if (sameReducedDims) {
    SingleCellExperiment::reducedDims(part) <- list()
    hasReducedDims <- FALSE
  }
  if (length(own) == 0 && ncol(rowData(part)) == 0
      && ncol(colData(part)) == 0 && length(metadata(part)) == 0
      && !hasReducedDims)
    return(NULL)
  part
}

# TRUE if two DataFrames have the same columns, whatever their rownames
.sameColumns <- function(a, b) {
  identical(colnames(a), colnames(b)) &&
    identical(lapply(as.list(a), unname), lapply(as.list(b), unname))
}

# TRUE if two lists of matrices have the same names and values, as
# .sameAssay() compares them
.sameAssayList <- function(a, b) {
  a <- as.list(a)
  b <- as.list(b)
  if (!identical(names(a), names(b)) || length(a) != length(b))
    return(FALSE)
  all(vapply(seq_along(a), function(i) .sameAssay(a[[i]], b[[i]]),
             logical(1)))
}

# Stores parts (from .planAltExps()) as subsetName's own altExps, in place
# of those it had, recording which are pieces; NULL parts are left out.
# The subsets made from an assay that goes follow dependents, in
# .carryAltExps().
.applyAltExps <- function(x, subsetName, plan) {
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  parts <- plan$parts[!vapply(plan$parts, is.null, logical(1))]
  internal <- .setPieces(internal, intersect(plan$pieces, names(parts)))
  SingleCellExperiment::altExps(internal, withDimnames = FALSE) <- parts
  .internalAssay(.subsets(x)[[subsetName]]) <- internal
  x
}

# After a change to the altExps stored at holder ("" for the main object,
# or a subset), from before to after, carries along what the subsets below
# holder store of them (.carryAltExpParts()), then the subsets made from
# them (.carryRowRoots()), with dependents for those that lose what they
# were made from. Messages and warnings come only once nothing stops.
.carryAltExps <- function(before, after, holder, renamed = character(0),
                          dependents = "error") {
  .deferConditions({
    after <- .carryAltExpParts(before, after, holder, renamed)
    .carryRowRoots(before, after, holder, renamed, dependents = dependents)
  })
}

# After a change to the altExps at holder, from before to after, carries
# along the subsets made with createSubset(altExp =) that were in before,
# and those made from them (ADR 0007): each follows a rename of its
# altExp (renamed holds new names, named by old name) at holder, the main
# object or a subset its container was made from; follows dependents
# (.resolveDependents()), as every subset that lost what it was made from
# does, when its container no longer sees the altExp; keeps the features
# whose names remain when the altExp's rows change, or, with byPosition,
# those at the same positions; and takes the new class when the altExp's
# changes. Rows that can't be matched are an error, before anything is
# stored. Those that own their rows have no altExp to follow (ADR 0011).
.carryRowRoots <- function(before, after, holder, renamed = character(0),
                           byPosition = FALSE, dependents = "error") {
  isLinked <- function(name) {
    subset <- .subsets(after)[[name]]
    !is.null(.rootAltExp(subset)) && !.ownsRows(subset)
  }
  starts <- Filter(isLinked,
                   intersect(subsetNames(after), subsetNames(before)))
  for (start in starts) {
    subset <- .subsets(after)[[start]]
    oldName <- .rootAltExp(subset)
    container <- .containerOf(after, start)
    # the main object's altExp, or the container's own whole one, which
    # it can rename once the main object's is gone
    upChain <- if (is.null(container)) character(0) else
      .subsetChain(after, container)
    if (oldName %in% names(renamed) && (holder == "" || holder %in% upChain))
      .subsets(after)[[start]] <- .copySubset(
        subset, altExpName = renamed[[oldName]]
      )
  }
  # kept subsets store their copies at the old rows, which they then follow
  after <- .resolveDependents(before, after, dependents)
  for (start in Filter(isLinked, intersect(starts, subsetNames(after)))) {
    subset <- .subsets(after)[[start]]
    name <- .rootAltExp(subset)
    oldName <- .rootAltExp(.subsets(before)[[start]])
    container <- .containerOf(after, start)
    below <- c(start, .subsetsBelow(after, start))
    new <- .rootShape(after, container, name)
    old <- .rootShape(before, container, oldName)
    after <- .followRootRows(after, below, old, new, name, byPosition)
  }
  after
}

# x with the subsets in below, the first made from the altExp called name
# and the rest from it, following that altExp from old to new: its rows,
# by name or with byPosition by position (see .carryRowRoots()), and its
# class
.followRootRows <- function(x, below, old, new, name, byPosition) {
  oldNames <- rownames(old)
  newNames <- rownames(new)
  if (byPosition && !identical(oldNames, newNames))
    x <- .followRootNames(x, below, oldNames, newNames)
  unmatched <- (is.null(oldNames) || is.null(newNames)) &&
    !(identical(oldNames, newNames) && nrow(old) == nrow(new))
  if (!byPosition && unmatched)
    stop("Subset '", below[1], "' can't follow the new rows of altExp '",
         name, "': they have no names to match.")
  if (!byPosition && !identical(oldNames, newNames)) {
    kept <- list(match(newNames, oldNames))
    names(kept) <- below[1]
    x <- .remapFrom(x, x, startRows = kept, only = below)
  }
  if (!identical(class(old), class(new)))
    x <- .convertSubsets(x, below, class(new)[1], name)
  x
}

# x with the stored objects of the subsets in members converted to class,
# that of the altExp called name they were made from, with a warning
# naming those that lose reducedDims or altExps
.convertSubsets <- function(x, members, class, name) {
  lost <- character(0)
  for (member in members) {
    internal <- .internalAssay(.subsets(x)[[member]])
    if (methods::is(internal, "SingleCellExperiment")
        && !methods::extends(class, "SingleCellExperiment")
        && (length(SingleCellExperiment::reducedDims(internal)) > 0
            || length(altExpNames(internal)) > 0))
      lost <- c(lost, member)
    .internalAssay(.subsets(x)[[member]]) <- methods::as(internal, class)
  }
  if (length(lost) > 0)
    warning("Dropped the reducedDims and altExps of subset ",
            .andList(sprintf("'%s'", lost)), ": altExp '", name, "' is now ",
            "a ", class, ", which can't hold them.", call. = FALSE)
  x
}

# The subsets in members, made from an altExp or from one, with the row
# names they store that were the altExp's at their positions, oldNames,
# changed to its new ones there, newNames, when its rows are matched by
# position (as .followNames() does for the main object's, #73)
.followRootNames <- function(x, members, oldNames, newNames) {
  for (member in members) {
    positions <- .indicesIn(x, member, .rowIndices)
    internal <- .internalAssay(.subsets(x)[[member]])
    stored <- rownames(internal)
    followed <- .followNames(stored, oldNames[positions],
                             newNames[positions])
    if (!identical(followed, stored)) {
      rownames(internal) <- followed
      .internalAssay(.subsets(x)[[member]]) <- internal
    }
  }
  x
}

# After a change to the altExps stored at holder ("" for the main object,
# or a subset), from before to after, carries along what the subsets below
# holder store of them: their parts follow a rename (renamed holds new
# names, named by old name), and a part that added to an altExp that is
# now gone, or has other rows or another class, is dropped with a warning.
# A subset's own whole altExp is kept.
.carryAltExpParts <- function(before, after, holder,
                              renamed = character(0)) {
  below <- .subsetsBelow(after, holder)
  for (subset in below[below %in% subsetNames(before)]) {
    # a subset made from an altExp, or from one, doesn't see the altExps
    # stored above it, so what it stores doesn't follow them
    root <- .rowRoot(after, subset)
    seen <- .rootChain(.subsetChain(after, subset), root)
    if (!is.null(root) && (holder == "" || !holder %in% seen))
      next
    internal <- .internalAssay(.subsets(after)[[subset]])
    oldNames <- altExpNames(internal)
    newNames <- oldNames
    moved <- oldNames %in% names(renamed)
    newNames[moved] <- renamed[oldNames[moved]]
    # a new name the subset already stores would join two altExps
    taken <- c(intersect(renamed, oldNames[!moved]),
               newNames[duplicated(newNames)])
    if (length(taken) > 0)
      stop("Subset '", subset, "' already stores an altExp called '",
           taken[1], "'. Rename it first.")
    dropped <- vapply(seq_along(oldNames), function(i) {
      part <- .storedAltExp(internal, oldNames[i])
      role <- .isPiece(internal, oldNames[i])
      .addsToLinked(before, subset, oldNames[i], part, role) &&
        !.addsToLinked(after, subset, newNames[i], part, role)
    }, logical(1))
    if (!any(moved) && !any(dropped))
      next
    internal <- .setPieces(internal, .renamePieces(internal, oldNames,
                                                   newNames, dropped))
    altExpNames(internal) <- newNames
    SingleCellExperiment::altExps(internal, withDimnames = FALSE) <-
      SingleCellExperiment::altExps(internal, withDimnames = FALSE)[!dropped]
    .internalAssay(.subsets(after)[[subset]]) <- internal
    quoted <- .andList(sprintf("'%s'", newNames[dropped]))
    if (any(dropped))
      warning("Dropped what subset '", subset, "' stored in altExp ",
              quoted, ": the altExp it added to was removed, or now has ",
              "other rows or another class.", call. = FALSE)
  }
  after
}

# The pieces internal records (NULL if none), after its altExps oldNames
# are renamed newNames and those where dropped is TRUE are removed
.renamePieces <- function(internal, oldNames, newNames, dropped) {
  pieces <- SingleCellExperiment::int_metadata(internal)[[.piecesKey]]
  if (is.null(pieces))
    return(NULL)
  kept <- oldNames %in% pieces & !dropped
  newNames[kept]
}

# Names of the subsets below holder ("" for the main object, or a subset):
# those made from it, directly or through other subsets, parents first
.subsetsBelow <- function(x, holder) {
  chains <- lapply(subsetNames(x), function(name) .subsetChain(x, name))
  below <- vapply(chains, function(chain) {
    holder == "" || holder %in% chain[-length(chain)]
  }, logical(1))
  subsetNames(x)[below][order(lengths(chains)[below])]
}

# TRUE if part, what subsetName stores of the altExp called name as role
# (from .isPiece()), adds to a linked altExp, rather than replacing it
.addsToLinked <- function(x, subsetName, name, part, role) {
  linked <- .altExpHolders(x, subsetName, own = FALSE)
  j <- match(name, linked$names)
  if (is.na(j))
    return(FALSE)
  .mergesInto(.altExpShape(x, name, linked$holders[[j]]), part, role)
}

# The int_metadata entry of a subset's internal object that names its
# altExps that are pieces: they add to the linked altExp of that name,
# while its other altExps replace it. Objects saved before it was
# recorded don't have it.
.piecesKey <- "ExperimentSubset_altExpPieces"

# TRUE if internal records the altExp called name as a piece, FALSE if as
# whole, NA if it records nothing
.isPiece <- function(internal, name) {
  pieces <- SingleCellExperiment::int_metadata(internal)[[.piecesKey]]
  if (is.null(pieces))
    return(NA)
  name %in% pieces
}

# .isPiece() for the altExp called name stored at holder; NA for the main
# object
.holderRole <- function(x, holder, name) {
  if (holder == "")
    return(NA)
  .isPiece(.internalAssay(.subsets(x)[[holder]]), name)
}

# internal with pieces recorded as the names of its pieces, if pieces
# isn't NULL
.setPieces <- function(internal, pieces) {
  if (is.null(pieces))
    return(internal)
  SingleCellExperiment::int_metadata(internal)[[.piecesKey]] <-
    as.character(pieces)
  internal
}

# TRUE if part, stored as role (from .isPiece()), adds to view, the altExp
# built so far: a piece, or, when nothing is recorded, a part of the same
# class, rows and rownames
.mergesInto <- function(view, part, role) {
  !is.null(view) && .sameAltExpShape(view, part) && !.storedWhole(part, role)
}

# TRUE if part, stored as role (from .isPiece()), replaces the altExp
# built so far whatever its shape: recorded as whole, or with an assay
# without a name, only in an object saved before every assay needed one
# (#124), as its assays can't be merged by name (#140)
.storedWhole <- function(part, role) {
  isFALSE(role) || .hasUnnamedAssays(part)
}

# The stored altExp whose class, rows and rownames give the shape of the
# altExp built from holders, as .subsetAltExpView() builds it, without
# cutting it
.altExpShape <- function(x, name, holders) {
  shape <- NULL
  for (holder in holders) {
    object <- x
    if (holder != "")
      object <- .internalAssay(.subsets(x)[[holder]])
    part <- .storedAltExp(object, name)
    if (!.mergesInto(shape, part, .holderRole(x, holder, name)))
      shape <- part
  }
  shape
}

#' @importMethodsFrom S4Vectors metadata<-
`.metadata<-` <- function(x, ..., value) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ..., value = value))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  metadata(.internalAssay(.subsets(x)[[subsetName]])) <- value
  return(x)
}

# Splits "subset/assay" into its two names, at the first "/", as only an
# assay's name can have one; NULL if name isn't of that form
.splitQualified <- function(name) {
  # substr() keeps names
  name <- unname(name)
  at <- regexpr("/", name, fixed = TRUE)[[1]]
  if (is.na(at) || at <= 1 || at == nchar(name))
    return(NULL)
  c(substr(name, 1, at - 1), substring(name, at + 1))
}

# Where a reference points: a main assay (kind "main"), a subset (kind
# "subset"), or an assay as seen in a subset, named "subset/assay" (kind
# "visible", either the subset's own or linked from its parent). Returns
# NULL if nothing matches. A bare name that is only stored in a subset is
# an error that shows the qualified form.
.resolveAssay <- function(x, name) {
  if (name %in% assayNames(x))
    return(list(kind = "main", subset = NULL, assay = name))
  if (name %in% subsetNames(x))
    return(list(kind = "subset", subset = name, assay = NULL))
  if (grepl("/", name, fixed = TRUE)) {
    parts <- .splitQualified(name)
    found <- !is.null(parts) && parts[1] %in% subsetNames(x)
    if (found && parts[2] %in% names(.assayOwners(x, parts[1])))
      return(list(kind = "visible", subset = parts[1], assay = parts[2]))
    return(NULL)
  }
  holders <- .assayHolders(x, name)
  if (length(holders) > 0)
    stop("'", name, "' is stored in subset ",
         paste0("'", holders, "'", collapse = ", "), ", not in the main ",
         "object; name it as \"", holders[1], "/", name, "\" (assay() and ",
         "getSubsetAssay() also take subsetAssayName =).")
  NULL
}

# Names of the subsets that store an assay called name
.assayHolders <- function(x, name) {
  holders <- character(0)
  for (subset in subsetNames(x)) {
    if (name %in% assayNames(.internalAssay(.subsets(x)[[subset]])))
      holders <- c(holders, subset)
  }
  holders
}

# The container a parentAssay points into: NULL for the main object, or a
# subset name for a subset ("P") or an assay seen in a subset ("P/assay").
# Objects saved before parents were qualified may hold a bare stored-assay
# name; it resolves when one subset stores it. NULL if nothing matches.
# With altExp, parentAssay names an assay of that altExp: a bare name is
# the main object's altExp's, and only "P/assay" points into a subset.
# With ownsMain, parentAssay is that of a subset that holds that main or
# altExp assay itself (.ownsMainParent()), so it names no subset, whatever
# subsets x has (ADR 0009).
.parentSubsetName <- function(x, parentAssay, altExp = NULL,
                              ownsMain = FALSE) {
  if (is.null(parentAssay) || ownsMain)
    return(NULL)
  parts <- .splitQualified(parentAssay)
  if (!is.null(altExp)) {
    if (!is.null(parts) && parts[1] %in% subsetNames(x))
      return(parts[1])
    return(NULL)
  }
  if (parentAssay %in% assayNames(x))
    return(NULL)
  if (parentAssay %in% subsetNames(x))
    return(unname(parentAssay))
  if (grepl("/", parentAssay, fixed = TRUE)) {
    if (!is.null(parts) && parts[1] %in% subsetNames(x))
      return(parts[1])
    return(NULL)
  }
  holders <- .assayHolders(x, parentAssay)
  if (length(holders) > 1)
    stop("The parent '", parentAssay, "' is stored in subsets ",
         paste0("'", holders, "'", collapse = ", "), ".")
  if (length(holders) == 1)
    return(holders)
  NULL
}

# The subsets that parentAssay is inside, from the outermost down to the
# one it names or points into; character(0) for a main assay. The one walk
# up the parent chain: each step moves up one subset, so a longer walk
# means a cycle. label names where the walk started, in the error. altExp
# is that of the subset whose parent parentAssay is, if it was made from an
# altExp, and ownsMain whether it holds the main assay it was made from
# itself (see .parentSubsetName()).
.containerChain <- function(x, parentAssay, label = parentAssay,
                            altExp = NULL, ownsMain = FALSE) {
  # before the loop changes parentAssay
  force(label)
  chain <- character(0)
  for (step in seq_len(subsetCount(x) + 1)) {
    container <- .parentSubsetName(x, parentAssay, altExp, ownsMain)
    if (is.null(container))
      return(chain)
    chain <- c(container, chain)
    subset <- .subsets(x)[[container]]
    parentAssay <- .parentAssay(subset)
    altExp <- .rootAltExp(subset)
    ownsMain <- .ownsMainParent(x, container)
  }
  stop("The parent chain of '", label, "' does not lead to a main assay.")
}

# Subset names from the outermost container down to subsetName
.subsetChain <- function(x, subsetName) {
  subset <- .subsets(x)[[subsetName]]
  chain <- .containerChain(x, .parentAssay(subset), subsetName,
                           .rootAltExp(subset),
                           .ownsMainParent(x, subsetName))
  c(chain, subsetName)
}

# Where subsetName's rows come from: NULL for the main object's rows; for a
# subset made with createSubset(altExp =), or one made from it, a list
# with start (the subset made with altExp), altExp (the altExp's name),
# container (the subset whose view of the altExp start was made from, or
# NULL for the main object's altExp) and own. own is TRUE when that altExp
# is gone and the rows are those of start's own stored object, which then
# has all it saw of the altExp (ADR 0011): one of that name isn't looked
# up. Columns always lead to the main object's.
.rowRoot <- function(x, subsetName) {
  chain <- .subsetChain(x, subsetName)
  for (i in rev(seq_along(chain))) {
    subset <- .subsets(x)[[chain[i]]]
    altExp <- .rootAltExp(subset)
    if (!is.null(altExp)) {
      container <- if (i > 1) chain[i - 1] else NULL
      return(list(start = chain[i], altExp = altExp, container = container,
                  own = .ownsRows(subset)))
    }
  }
  NULL
}

# The object whose rows the rows of a subset with row root root (from
# .rowRoot()) index: the main object, or the altExp as the root's
# container sees it, cut to the container's columns, or what the root
# itself stores, if it owns its rows
.rootObject <- function(x, root) {
  if (is.null(root))
    return(x)
  if (root$own)
    return(.internalAssay(.subsets(x)[[root$start]]))
  .altExpView(x, root$container, root$altExp)
}

# The altExp called name as container sees it: the main object's when
# container is NULL, or else the subset's view of it, cut to its columns.
# NULL if it sees no altExp of that name.
.altExpView <- function(x, container, name) {
  if (!methods::is(x, "SingleCellExperiment"))
    return(NULL)
  if (is.null(container)) {
    if (!name %in% altExpNames(x))
      return(NULL)
    return(SingleCellExperiment::altExp(x, name))
  }
  visible <- .altExpHolders(x, container)
  i <- match(name, visible$names)
  if (is.na(i))
    return(NULL)
  .subsetAltExpView(x, container, name, visible$holders[[i]])$altExp
}

# The stored altExp called name whose class, rows and rownames the altExp
# has as container sees it (NULL for the main object), without building
# or cutting it; NULL if it sees no altExp of that name
.rootShape <- function(x, container, name) {
  if (!methods::is(x, "SingleCellExperiment"))
    return(NULL)
  if (is.null(container)) {
    if (!name %in% altExpNames(x))
      return(NULL)
    return(.storedAltExp(x, name))
  }
  visible <- .altExpHolders(x, container)
  i <- match(name, visible$names)
  if (is.na(i))
    return(NULL)
  .altExpShape(x, name, visible$holders[[i]])
}

# Where the root of a subset with row root root (from .rowRoot()) is
# stored, top first: "" for the main object or its altExp, then the
# subsets that store a part of that altExp, as root's container sees it.
# None for a root that owns its rows: it is a subset in the chain, whose
# assays and rowData are found as those of the others.
.rootHolders <- function(x, root) {
  if (is.null(root))
    return("")
  if (root$own)
    return(character(0))
  if (is.null(root$container))
    return("")
  visible <- .altExpHolders(x, root$container)
  visible$holders[[match(root$altExp, visible$names)]]
}

# The assays of the root of a subset with row root root (from .rowRoot()),
# named by assay, with where each is stored: "" for the main object or its
# altExp, or the subset whose part of the altExp stores it. Read from the
# stored parts without cutting them, merged as .subsetAltExpView() merges
# them. An assay without a name, only in an object saved before every
# assay needed one (#124), is left out: subsets find assays by name
# (#134).
.rootAssayHolders <- function(x, root) {
  shape <- NULL
  owners <- character(0)
  for (holder in .rootHolders(x, root)) {
    object <- if (holder == "") x else .internalAssay(.subsets(x)[[holder]])
    part <- if (is.null(root)) object else .storedAltExp(object, root$altExp)
    partOwners <- .partOwners(holder, part)
    role <- if (is.null(root)) NA else .holderRole(x, holder, root$altExp)
    if (!.mergesInto(shape, part, role)) {
      shape <- part
      owners <- partOwners
    } else {
      owners[names(partOwners)] <- partOwners
    }
  }
  owners
}

# holder, named by each assay of part that has a name: where those assays
# are stored. An assay without a name, only in an object saved before
# every assay needed one (#124), is left out: subsets find assays by name
# (#134).
.partOwners <- function(holder, part) {
  named <- assayNames(part)[!.unnamedAt(part)]
  owners <- rep(holder, length(named))
  names(owners) <- named
  owners
}

# The subsets in chain (from .subsetChain()) whose rows a subset with row
# root root sees data of: all of them for the main object's rows, or else
# those from root$start down
.rootChain <- function(chain, root) {
  if (is.null(root))
    return(chain)
  chain[seq_along(chain) >= match(root$start, chain)]
}

# Stops unless subset subsetName sees assayName: seen is the names of the
# assays it sees, its own and linked. An assayName without a name is the
# primary assay of a subset made from a main assay without a name, as
# versions that recorded the first assay's name as the default parent
# saved it; naming that assay carries the subset along (#137).
.checkSeesAssay <- function(subsetName, assayName, seen) {
  if (.isUnnamed(assayName))
    stop("Subset '", subsetName, "' was made from a main assay without a ",
         "name. Name it with assayNames<- first.")
  if (!assayName %in% seen)
    stop("'", assayName, "' is not an assay of subset '", subsetName, "'.")
}

# Assays visible in a subset: a named vector from assay name to where it is
# stored, "" for the main object or a subset name. Each subset's own
# assays hide those of the same name linked from further up the chain.
# root (from .rowRoot()) and chain (from .subsetChain()) can be given, to
# read x's assays along the subset's chain in another object.
.assayOwners <- function(x, subsetName, root = .rowRoot(x, subsetName),
                         chain = .subsetChain(x, subsetName)) {
  rootAssays <- names(.rootAssayHolders(x, root))
  owners <- rep("", length(rootAssays))
  names(owners) <- rootAssays
  for (subset in .rootChain(chain, root)) {
    own <- assayNames(.internalAssay(.subsets(x)[[subset]]))
    owners[own] <- subset
  }
  owners
}

# Indices relative to parentAssay as positions in the rows or columns of
# container, a subset up the chain, or of the root when container is NULL.
# getIndices is .rowIndices or .colIndices. altExp is that of the subset
# whose parent parentAssay is. The root of the columns is the main object;
# the root of the rows is the main object, or the altExp of the subset
# made with createSubset(altExp =), where lifting rows stops. ownsMain
# is that of the subset whose parent parentAssay is (.ownsMainParent()).
.liftIndices <- function(x, parentAssay, indices, getIndices,
                         container = NULL, label = parentAssay,
                         altExp = NULL, ownsMain = FALSE) {
  force(label)
  rows <- identical(getIndices, .rowIndices)
  if (rows && !is.null(altExp))
    return(indices)
  chain <- .containerChain(x, parentAssay, label, altExp, ownsMain)
  if (!is.null(container))
    chain <- chain[seq_along(chain) > match(container, chain)]
  for (subset in rev(chain)) {
    subset <- .subsets(x)[[subset]]
    indices <- getIndices(subset)[indices]
    if (rows && !is.null(.rootAltExp(subset)))
      break
  }
  indices
}

# Indices of a subset within the rows or columns of container (a subset
# up its chain, or itself), or of its root when container is NULL (see
# .liftIndices())
.indicesIn <- function(x, subsetName, getIndices, container = NULL) {
  subset <- .subsets(x)[[subsetName]]
  if (identical(container, subsetName))
    return(seq_along(getIndices(subset)))
  .liftIndices(x, .parentAssay(subset), getIndices(subset), getIndices,
               container, label = subsetName, altExp = .rootAltExp(subset),
               ownsMain = .ownsMainParent(x, subsetName))
}

# An assay as seen in a subset: its own, or a view of the nearest
# container up the chain that stores it, sliced to the subset
.subsetAssayView <- function(x, subsetName, assayName, withDimnames = TRUE) {
  owners <- .assayOwners(x, subsetName)
  .checkSeesAssay(subsetName, assayName, names(owners))
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  owner <- owners[[assayName]]
  if (owner == subsetName)
    return(assay(internal, assayName, withDimnames = withDimnames))
  if (owner == "") {
    # the root: the main object, or the part of the altExp the rows come
    # from that stores the assay, uncut, at the main object or a subset
    root <- .rowRoot(x, subsetName)
    holder <- .rootAssayHolders(x, root)[[assayName]]
    container <- if (holder == "") NULL else holder
    object <- if (holder == "") x else
      .internalAssay(.subsets(x)[[holder]])
    if (!is.null(root))
      object <- .storedAltExp(object, root$altExp)
    source <- assay(object, assayName, withDimnames = FALSE)
  } else {
    container <- owner
    ownerInternal <- .internalAssay(.subsets(x)[[owner]])
    source <- assay(ownerInternal, assayName, withDimnames = FALSE)
  }
  rows <- .indicesIn(x, subsetName, .rowIndices,
                     if (owner == "") NULL else container)
  cols <- .indicesIn(x, subsetName, .colIndices, container)
  out <- source[rows, cols, drop = FALSE]
  if (withDimnames && !is.null(rownames(internal)))
    rownames(out) <- rownames(internal)
  if (withDimnames && !is.null(colnames(internal)))
    colnames(out) <- colnames(internal)
  out
}

# The name of a subset's primary assay: the assay its parentAssay refers
# to, followed through parent subsets ("filtered" for a subset of subset
# "clean" whose own parent is "filtered/decontaminated" is
# "decontaminated")
.primaryAssayName <- function(x, subsetName) {
  chain <- .subsetChain(x, subsetName)
  for (i in rev(seq_along(chain))) {
    parent <- .parentAssay(.subsets(x)[[chain[i]]])
    container <- if (i > 1) chain[i - 1] else NULL
    if (!isTRUE(parent == container))
      break
  }
  if (is.null(parent))
    return("counts")
  .assayPart(parent, container)
}

# The assay that parentAssay parent names, for a subset made from subset
# container, or from the main object or its altExp when that is NULL:
# "assay" of "container/assay". All of parent otherwise, as an assay's own
# name can have a "/".
.assayPart <- function(parent, container) {
  prefix <- paste0(container, "/")
  if (is.null(container) || !isTRUE(startsWith(parent, prefix)))
    return(parent)
  substring(parent, nchar(prefix) + 1)
}

# Rewrites parents recorded as a bare stored-assay name, in objects saved
# before parents were qualified, to "subset/assay", so that later subsets
# or assays with that name can't change what they point to. Also records
# ownsParent where it isn't (.ownsParent()), in objects saved before the
# slot existed, so a change can't change what it is derived as.
.qualifyParents <- function(x) {
  for (name in subsetNames(x)) {
    subset <- .subsets(x)[[name]]
    if (is.na(.ownsParentSlot(subset))) {
      subset <- .copySubset(subset, ownsParent = .ownsParent(x, name))
      .subsets(x)[[name]] <- subset
    }
    parent <- .parentAssay(subset)
    # only a bare name that nothing has can be a stored assay's
    missing <- .missingParent(x, name)
    if (is.null(missing) || !isTRUE(missing == parent))
      next
    holders <- .assayHolders(x, parent)
    if (length(holders) != 1)
      next
    .subsets(x)[[name]] <- .copySubset(
      subset, parentAssay = paste0(holders, "/", parent)
    )
  }
  x
}

#' @title Combine ExperimentSubset objects by columns or rows
#' @description \code{cbind(...)} and \code{rbind(...)} combine objects as
#'   for the class they extend, and keep the subsets of every object, with
#'   their own assays, rowData, colData, reducedDims and altExps. Subsets
#'   of the second and later objects are moved to where that object's
#'   columns (for \code{cbind}) or rows (for \code{rbind}) are in the
#'   result. Subset names must be unique across the objects, and
#'   differ from the assay names of all of them, and from the parent of a
#'   subset in another object if that parent is gone and the subset has no
#'   copy of it (see \code{\link{createSubset}}).
#'
#'   \code{combineCols(x, ...)} and \code{combineRows(x, ...)} combine
#'   objects whose rows (for \code{combineCols}) or columns (for
#'   \code{combineRows}) differ, as for the class they extend: the result
#'   has all of the rows (or columns), matched by name, and fills the
#'   gaps. They keep the subsets of every object too, matching each
#'   subset's rows (or columns) by name to the result's, or by position
#'   with \code{use.names = FALSE}.
#' @details For some classes, \code{combineCols()} and \code{combineRows()}
#'   of the class the objects extend return a different class:
#'   \code{combineCols()} of a \code{TreeSummarizedExperiment} or
#'   \code{SpatialExperiment} returns a \code{SingleCellExperiment}, and
#'   \code{combineRows()} of a \code{SingleCellExperiment},
#'   \code{TreeSummarizedExperiment} or \code{SpatialExperiment} returns a
#'   \code{RangedSummarizedExperiment}. The result is then the matching
#'   \code{ExperimentSubset} class, such as
#'   \code{SubsetSingleCellExperiment}, and each subset is converted to
#'   that class too, so it loses what the class can't hold, as the main
#'   object does: for example its reducedDims and altExps in a
#'   \code{SubsetRangedSummarizedExperiment}.
#'
#'   \code{combineCols()} and \code{combineRows()} use the method for the
#'   class of \code{x} only, so if \code{x} is a plain object, such as a
#'   \code{SingleCellExperiment}, the result is a plain object without
#'   subsets. Convert it with \code{ExperimentSubset()} first.
#' @param ... \code{ExperimentSubset} objects of the same class, which must
#'   have the same rows for \code{cbind} or the same columns for
#'   \code{rbind}. Convert a plain object, such as a
#'   \code{SingleCellExperiment}, with \code{ExperimentSubset()} first,
#'   which keeps all of its data: combining it as it is makes R warn about
#'   "multiple direct matches", and if it comes first, the result is a
#'   plain object without subsets. For \code{combineCols} and
#'   \code{combineRows}, the objects to combine with \code{x}.
#' @param deparse.level Passed on to the method of the class the objects
#'   extend. Default \code{1}.
#' @param x For \code{combineCols} and \code{combineRows}, the first
#'   \code{ExperimentSubset} object to combine.
#' @param delayed,fill Passed on to the method of the class the objects
#'   extend: whether to combine assays as \code{DelayedArray} objects, and
#'   the value for the gaps. Defaults \code{TRUE} and \code{NA}.
#' @param use.names Whether to match rows (for \code{combineCols}) or
#'   columns (for \code{combineRows}) by name, as the method of the class
#'   the objects extend does; if \code{FALSE}, they are matched by position
#'   and the objects must have the same number of them. Default
#'   \code{TRUE}.
#' @return For \code{cbind} and \code{rbind}, an object of the same class
#'   as the objects in \code{...}. For \code{combineCols} and
#'   \code{combineRows}, the \code{ExperimentSubset} class matching the
#'   result of the method of the class \code{x} extends; see Details.
#' @name ExperimentSubset-combine
#' @examples
#' # two objects with the same 10 genes and 20 cells each
#' set.seed(1)
#' counts1 <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts1) <- paste0("gene", 1:10)
#' colnames(counts1) <- paste0("cellA", 1:20)
#' counts2 <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts2) <- paste0("gene", 1:10)
#' colnames(counts2) <- paste0("cellB", 1:20)
#' es1 <- ExperimentSubset(list(counts = counts1))
#' es2 <- ExperimentSubset(list(counts = counts2))
#' # a subset in each object
#' es1 <- createSubset(es1, subsetName = "firstA", rows = 1:5, cols = 1:8)
#' es2 <- createSubset(es2, subsetName = "firstB", rows = 1:5, cols = 1:8)
#' # combine the cells of both objects
#' esBoth <- cbind(es1, es2)
#' # both subsets are kept
#' subsetNames(esBoth)
#' subsetColnames(esBoth, subsetName = "firstB")
#'
#' # a third object, with genes 6 to 10 and 5 genes the others don't have
#' counts3 <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts3) <- paste0("gene", 6:15)
#' colnames(counts3) <- paste0("cellC", 1:20)
#' es3 <- ExperimentSubset(list(counts = counts3))
#' # a subset of the genes only the third object has
#' es3 <- createSubset(es3, subsetName = "newGenes", rows = 6:10)
#' # combine the cells, keeping the genes of both; the gaps are NA
#' esAll <- combineCols(es1, es3)
#' dim(esAll)
#' # the subsets of both objects are kept
#' subsetNames(esAll)
#' # the new subset keeps its genes
#' subsetRownames(esAll, subsetName = "newGenes")
NULL

# Whether each of objects is an ExperimentSubset object, with subsets
.hasSubsets <- function(objects) {
  vapply(objects, methods::is, logical(1), "ExperimentSubset")
}

# The supported class that x is or extends, found from its class
# hierarchy, so a subclass gets the class it extends, not its own (#89);
# NA if x extends none. For an ExperimentSubset object, it is the class
# that the stored objects of its subsets have
.baseClass <- function(x) {
  supported <- c("SummarizedExperiment", "RangedSummarizedExperiment",
                 "SingleCellExperiment", "TreeSummarizedExperiment",
                 "SpatialExperiment")
  # closest class first
  classes <- methods::extends(class(x))
  classes[classes %in% supported][1]
}

# Checks that subset names are unique across the objects to combine, and
# differ from the assay names of the other objects (#67, #73)
.checkSubsetNames <- function(objects) {
  hasSubsets <- .hasSubsets(objects)
  allNames <- unlist(lapply(objects[hasSubsets], subsetNames))
  repeated <- unique(allNames[duplicated(allNames)])
  if (length(repeated) > 0)
    stop("Subset names must be unique across the objects to combine; ",
         paste0("'", repeated, "'", collapse = ", "),
         if (length(repeated) == 1) " is" else " are", " in more than ",
         "one. Create the subsets under different names before combining.")
  # combineCols() and combineRows() keep the assays of every object, so a
  # subset named as another object's assay would be hidden by it (#73)
  for (k in which(hasSubsets)) {
    otherAssays <- unlist(lapply(objects[-k],
                                 SummarizedExperiment::assayNames))
    clashes <- intersect(subsetNames(objects[[k]]), otherAssays)
    if (length(clashes) > 0)
      stop(paste0("'", clashes, "'", collapse = ", "),
           if (length(clashes) == 1) " is a subset" else " are subsets",
           " in one object and an assay in another; subset names must ",
           "differ from assay names. Rename one of them before combining.")
  }
  # nor that of a parent whose data is gone in another object, which the
  # subset would take the place of (#153)
  for (k in which(hasSubsets)) {
    object <- .qualifyParents(objects[[k]])
    missing <- .missingParents(object)
    clashes <- which(missing %in% allNames)
    if (length(clashes) > 0)
      stop("'", missing[[clashes[1]]], "' is a subset in one object, and in ",
           "another subset ",
           .missingParentWhy(object, names(missing)[clashes[1]],
                             "that object", "it"),
           " Create the subset under a different name before combining.")
  }
  invisible(NULL)
}

# Checks objects before cbind() (along = "cols") or rbind() ("rows")
# combines them, so nothing is copied when they can't be: subset names
# must be unique across the objects, and for cbind() each object with
# subsets must have the first object's rows, in the same order, since its
# subsets keep their row indices. rbind() already requires the same
# column names (#67)
.checkCombine <- function(objects, along) {
  .checkSubsetNames(objects)
  if (along == "cols") {
    for (k in which(.hasSubsets(objects))) {
      if (!identical(rownames(objects[[k]]), rownames(objects[[1]])))
        stop("cbind() needs the same rows, in the same order, in each ",
             "object with subsets; object ", k, " has different rows ",
             "from object 1.")
    }
  }
  invisible(NULL)
}

# Where the rows and columns of each object with subsets are in out, the
# result of combining objects along "cols" (cbind(), combineCols()) or
# "rows" (rbind(), combineRows()): list(rows =, cols =), each a list with
# a vector of positions in out per object, or NULL where they don't
# change. Along the combined dimension, each object follows the objects
# before it; on the other, positions are matched by name when useNames is
# TRUE, as combineCols() and combineRows() do, and don't change otherwise
.combineMaps <- function(objects, out, along, useNames) {
  byCols <- along == "cols"
  getSize <- if (byCols) ncol else nrow
  getOtherNames <- if (byCols) rownames else colnames
  sizes <- vapply(objects, getSize, integer(1))
  offsets <- cumsum(c(0L, sizes[-length(sizes)]))
  shifted <- matched <- vector("list", length(objects))
  for (k in which(.hasSubsets(objects))) {
    shifted[[k]] <- seq_len(sizes[k]) + offsets[k]
    if (isTRUE(useNames))
      matched[[k]] <- match(getOtherNames(objects[[k]]),
                            getOtherNames(out))
  }
  if (byCols)
    list(rows = matched, cols = shifted)
  else
    list(rows = shifted, cols = matched)
}

# The names a subset stores on one dimension, after its object's names
# there, from, became to in the combined object: combineCols() and
# combineRows() with use.names = FALSE match by position and keep the
# first object's names. Stored names that are still the object's follow;
# names set with subsetRownames<- or subsetColnames<- stay (#73)
.followNames <- function(stored, from, to) {
  if (is.null(from))
    return(if (is.null(stored)) to else stored)
  if (is.null(stored))
    return(stored)
  if (is.null(to))
    return(if (isTRUE(all(stored == from))) NULL else stored)
  same <- which(stored == from)
  stored[same] <- to[same]
  stored
}

# out, the result of combineCols() or combineRows() of objects, as the
# matching Subset class. The altExps of the inputs that aren't
# ExperimentSubset objects are checked, rather than out's, so altExps
# saved with assays without names stay (#124)
.asCombined <- function(out, objects) {
  .checkAssayNames(out, altExps = FALSE)
  for (object in objects) {
    if (!methods::is(object, "ExperimentSubset"))
      .checkAssayNames(object)
  }
  .asSubsetClass(out)
}

# Gives out, the result of combining objects along "cols" or "rows", the
# subsets of every object. cbind() and rbind() of the parent class keep
# only the first object's subsets (#67); combineCols() and combineRows()
# keep none, and return a new object of the class they extend or one it
# extends, which is wrapped as the matching Subset class (#73). Subsets
# made from a main-object assay move to where their rows and columns are
# in out (see .combineMaps()); subsets of subsets keep their indices,
# which are relative to their parent. Each subset's stored object is
# converted to the class out extends, if that differs, and its names on
# the matched dimension follow out's (see .followNames())
.combineSubsets <- function(out, objects, along, useNames = FALSE) {
  if (!methods::is(out, "ExperimentSubset"))
    out <- .asCombined(out, objects)
  maps <- .combineMaps(objects, out, along, useNames)
  baseClass <- .baseClass(out)
  byCols <- along == "cols"
  getOtherNames <- if (byCols) rownames else colnames
  subsets <- list()
  for (k in which(.hasSubsets(objects))) {
    # explicit parent names, so a bare one can't match another object's
    object <- .qualifyParents(objects[[k]])
    # matched by position, out has the first object's names (#73)
    renamed <- !isTRUE(useNames) &&
      !identical(getOtherNames(object), getOtherNames(out))
    for (name in subsetNames(object)) {
      subset <- .subsets(object)[[name]]
      rows <- .rowIndices(subset)
      cols <- .colIndices(subset)
      altExp <- .rootAltExp(subset)
      # rows of a subset made from an altExp follow the altExp's rows
      # later, in .carryCombined()
      if (is.null(.containerOf(object, name))) {
        if (!is.null(maps$rows[[k]]) && is.null(altExp))
          rows <- maps$rows[[k]][rows]
        if (!is.null(maps$cols[[k]]))
          cols <- maps$cols[[k]][cols]
      }
      internal <- .internalAssay(subset)
      # a subset made from an altExp, and those below it, keep its class
      fromAltExp <- !is.null(.rowRoot(object, name))
      if (!fromAltExp
          && !identical(as.character(class(internal)), baseClass)) {
        internal <- methods::as(internal, baseClass)
        # without spatial data, the stored copy of sample_id would be the
        # subset's own column rather than the main object's (#50)
        if (methods::is(object, "SpatialExperiment")
            && !methods::is(out, "SpatialExperiment"))
          internal$sample_id <- NULL
      }
      if (renamed && !(byCols && fromAltExp))
        internal <- .followCombinedNames(object, out, name, internal, byCols)
      subsets[[name]] <- .copySubset(
        subset,
        rowIndices = rows,
        colIndices = cols,
        internalAssay = internal
      )
    }
  }
  .subsets(out) <- S4Vectors::SimpleList(subsets)
  # SpatialExperiment's cbind() renames sample_ids repeated across the
  # objects; each subset's stored copy follows the main object's
  if (methods::is(out, "SpatialExperiment")) {
    subsets <- .subsets(out)
    for (name in names(subsets)) {
      # a subset made from an altExp stores no copy
      if (!is.null(.rowRoot(out, name)))
        next
      rootCols <- .indicesIn(out, name, .colIndices)
      internal <- .internalAssay(subsets[[name]])
      internal$sample_id <- out$sample_id[rootCols]
      .internalAssay(subsets[[name]]) <- internal
    }
    .subsets(out) <- subsets
  }
  .carryCombined(out, objects, useNames)
}

# internal, the stored object of subset name of object, with its names on
# the dimension matched when combining into out by position (the rows if
# byCols, else the columns) following out's (see .followNames())
.followCombinedNames <- function(object, out, name, internal, byCols) {
  getIndices <- if (byCols) .rowIndices else .colIndices
  getNames <- if (byCols) rownames else colnames
  positions <- .indicesIn(object, name, getIndices)
  stored <- getNames(internal)
  followed <- .followNames(stored, getNames(object)[positions],
                           getNames(out)[positions])
  if (identical(followed, stored))
    return(internal)
  if (byCols)
    rownames(internal) <- followed
  else
    colnames(internal) <- followed
  internal
}

# After objects are combined into out, carries along what their subsets
# store of the main altExps, which combineCols() can give other rows, and
# the subsets made from them. combineRows() can return a class without
# altExps, which removes those subsets, with a warning, as dependents =
# "remove" does. With useNames FALSE, altExp rows are matched by
# position.
.carryCombined <- function(out, objects, useNames = TRUE) {
  for (object in objects[.hasSubsets(objects)]) {
    if (methods::is(out, "SingleCellExperiment"))
      out <- .carryAltExpParts(object, out, "")
    out <- .carryRowRoots(object, out, "", byPosition = !isTRUE(useNames),
                          dependents = "remove")
  }
  out
}

#' @title Subset an ExperimentSubset object by rows or columns
#' @description \code{x[i, j]} keeps rows \code{i} and columns \code{j} of
#'   the main object, as for the class it extends, and also updates every
#'   subset. Each subset keeps the rows and columns that remain, in its own
#'   order, together with its own assays, rowData, colData, reducedDims and
#'   altExps. A subset none of whose rows or columns remain is kept with no
#'   rows or no columns. If \code{i} or \code{j} repeats a row or column,
#'   subsets keep one copy of it.
#' @param x An \code{ExperimentSubset} object.
#' @param i,j Rows and columns to keep: positions, names or logical vectors,
#'   as for the class \code{x} extends. Leave one out to keep all rows or
#'   all columns.
#' @param ... Passed on to the method of the class \code{x} extends.
#' @param drop Ignored, as for \code{SummarizedExperiment}. Default
#'   \code{TRUE}.
#' @return An object of the same class as \code{x}.
#' @name ExperimentSubset-subsetting
#' @examples
#' # an object with 10 genes and 20 cells
#' set.seed(1)
#' counts <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("cell", 1:20)
#' es <- ExperimentSubset(list(counts = counts))
#' # a subset of the first 5 genes and the first 8 cells
#' es <- createSubset(es, subsetName = "first", rows = 1:5, cols = 1:8)
#' # keep genes 3 to 10 of the main object
#' esSmaller <- es[3:10, ]
#' # the subset keeps genes 3 to 5
#' subsetRownames(esSmaller, subsetName = "first")
NULL

# Updates the subsets of out, the result of x[i, j], to the rows and
# columns that remain; i or j may be missing. Subsets are visited parents
# first, so each is matched against what remains of its parent.
.remapSubsets <- function(x, out, i, j) {
  if (missing(i) && missing(j))
    return(out)
  rows <- NULL
  if (!missing(i)) {
    positions <- seq_len(nrow(x))
    names(positions) <- rownames(x)
    rows <- S4Vectors::normalizeSingleBracketSubscript(i, positions)
  }
  cols <- NULL
  if (!missing(j)) {
    positions <- seq_len(ncol(x))
    names(positions) <- colnames(x)
    cols <- S4Vectors::normalizeSingleBracketSubscript(j, positions)
  }
  .remapFrom(.qualifyParents(x), out, rows, cols)
}

# Updates the subsets of out, those of x after rows or columns changed:
# mainRows and mainCols are the positions in the main object's old rows
# and columns that remain, in their new order (NULL when all remain in
# place). The rows of a subset made from an altExp aren't the main
# object's: they change only with startRows, a list giving, for such a
# subset, the positions in its altExp's old rows that remain. Only the
# subsets in only are updated, parents first, each matched against what
# remains of its parent.
.remapFrom <- function(x, out, mainRows = NULL, mainCols = NULL,
                       startRows = list(), only = subsetNames(x)) {
  chains <- lapply(only, function(name) .subsetChain(x, name))
  names(chains) <- only
  depth <- vapply(chains, length, integer(1))
  # positions in each subset's old rows and columns that remain, in order;
  # NULL when all remain
  keptRows <- list()
  keptCols <- list()
  for (name in names(chains)[order(depth)]) {
    subset <- .subsets(x)[[name]]
    chain <- chains[[name]]
    container <- if (length(chain) > 1) chain[length(chain) - 1] else NULL
    if (!is.null(.rootAltExp(subset)))
      parentRows <- startRows[[name]]
    else if (is.null(container))
      parentRows <- mainRows
    else
      parentRows <- keptRows[[container]]
    parentCols <- if (is.null(container)) mainCols else keptCols[[container]]
    newRows <- .keepIndices(.rowIndices(subset), parentRows)
    newCols <- .keepIndices(.colIndices(subset), parentCols)
    keptRows[name] <- list(newRows$kept)
    keptCols[name] <- list(newCols$kept)
    internal <- .internalAssay(subset)
    internalRows <- newRows$kept
    if (is.null(internalRows))
      internalRows <- seq_len(nrow(internal))
    internalCols <- newCols$kept
    if (is.null(internalCols))
      internalCols <- seq_len(ncol(internal))
    .subsets(out)[[name]] <- .copySubset(
      subset,
      rowIndices = newRows$indices,
      colIndices = newCols$indices,
      internalAssay = internal[internalRows, internalCols]
    )
  }
  out
}

# Remaps indices into a container whose remaining positions, in their new
# order, are parentKept (NULL when all remain in place). Returns the new
# indices and the positions in indices that remain (NULL when all do).
.keepIndices <- function(indices, parentKept) {
  if (is.null(parentKept))
    return(list(indices = indices, kept = NULL))
  newIndices <- match(indices, parentKept)
  kept <- which(!is.na(newIndices))
  list(indices = newIndices[kept], kept = kept)
}

# How to read, store and trace a subset's rowData or colData, as what
# says: the indices that lead to its parents' rows, and the names of its
# own, with the word for them in messages
.columnKind <- function(what) {
  if (what == "rowData")
    return(list(get = rowData, set = `rowData<-`, indices = .rowIndices,
                names = rownames, word = "row"))
  list(get = colData, set = `colData<-`, indices = .colIndices,
       names = colnames, word = "column")
}

# A subset's rowData or colData (what): the columns it sees from its
# parents, looked up at each read, then its own, or only its own if parent
# is FALSE (#50, ADR 0010)
.subsetData <- function(x, subsetName, what, parent = TRUE) {
  kind <- .columnKind(what)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  own <- kind$get(internal)
  # not the copy the subset stores, which can be out of date
  if (what == "colData" && .hasMainSamples(x, subsetName))
    own$sample_id <- x$sample_id[.indicesIn(x, subsetName, .colIndices)]
  if (!parent)
    return(own)
  linked <- .linkedData(x, subsetName, what)$data
  # only sample_id is in both
  own <- own[, !colnames(own) %in% colnames(linked), drop = FALSE]
  out <- cbind(linked, own)
  # the subset's own names, which subsetRownames<- and subsetColnames<- may
  # have changed, and metadata, so the parents' isn't stored with them
  rownames(out) <- kind$names(internal)
  metadata(out) <- metadata(own)
  out
}

# Stops unless value, given as the argument called name, is TRUE or FALSE
.checkParentFlag <- function(value, name) {
  if (!isTRUE(value) && !isFALSE(value))
    stop("'", name, "' must be TRUE or FALSE.")
  invisible(NULL)
}

# TRUE if subsetName's sample_id is the main object's: that of a
# SpatialExperiment, unless the subset was made from an altExp, whose
# samples may be others. SpatialExperiment needs a sample_id, so the
# subset stores a copy, which is never read.
.hasMainSamples <- function(x, subsetName) {
  methods::is(x, "SpatialExperiment") && is.null(.rowRoot(x, subsetName))
}

# The rowData or colData (what) that subsetName sees, uncut, in the parts
# that store it: the main object's, or for rowData of a subset made from
# an altExp the altExp's, then those of the subsets down its chain, its
# own last. Each is a list with owner ("" for the main object, or a
# subset's name), source (how messages name it), container (the subset
# whose rows data has, NULL for the root's) and data, without the columns
# that a nearer part hides.
.columnParts <- function(x, subsetName, what) {
  kind <- .columnKind(what)
  root <- .rowRoot(x, subsetName)
  chain <- .subsetChain(x, subsetName)
  top <- list(owner = "", data = kind$get(x),
              source = paste("the", what, "of the main object"))
  if (what == "rowData" && !is.null(root)) {
    chain <- .rootChain(chain, root)
    top <- .rootRowData(x, root)
  }
  parts <- c(list(top), lapply(chain, function(subset) {
    list(owner = subset, container = subset,
         data = kind$get(.internalAssay(.subsets(x)[[subset]])),
         source = paste0("the ", what, " of subset '", subset, "'"))
  }))
  if (what == "colData" && methods::is(x, "SpatialExperiment")) {
    # only the main object's sample_id, or, from the subset made from an
    # altExp down, only those the subsets store (.hasMainSamples())
    without <- if (is.null(root)) seq_along(chain) + 1 else
      seq_len(match(root$start, chain))
    for (i in without) {
      data <- parts[[i]]$data
      parts[[i]]$data <- data[, colnames(data) != "sample_id", drop = FALSE]
    }
  }
  seen <- character(0)
  for (i in rev(seq_along(parts))) {
    data <- parts[[i]]$data
    parts[[i]]$data <- data[, !colnames(data) %in% seen, drop = FALSE]
    seen <- c(seen, colnames(data))
  }
  parts
}

# The rowData of the altExp that a subset with row root root (from
# .rowRoot()) was made from, as a part for .columnParts(). It is stored
# whole at one holder, as .mergeAltExpPart() merges the parts. No columns
# for a root that owns its rows, which stores them itself.
.rootRowData <- function(x, root) {
  if (root$own)
    return(list(owner = "", source = "",
                data = S4Vectors::make_zero_col_DFrame(
                  nrow(.rootObject(x, root))
                )))
  shape <- NULL
  for (holder in .rootHolders(x, root)) {
    object <- if (holder == "") x else .internalAssay(.subsets(x)[[holder]])
    part <- .storedAltExp(object, root$altExp)
    replaces <- !.mergesInto(shape, part, .holderRole(x, holder, root$altExp))
    if (replaces)
      shape <- part
    if (replaces || ncol(rowData(part)) > 0)
      top <- list(owner = holder, data = rowData(part),
                  source = paste("the rowData of",
                                 .altExpSource(root$altExp, holder)))
  }
  top
}

# The rowData or colData (what) columns subsetName sees from its parents:
# data, cut to its rows, and for each column its owner and source, as in
# .columnParts()
.linkedData <- function(x, subsetName, what) {
  parts <- .columnParts(x, subsetName, what)
  # the first gives the number of rows, so it stays when it has no columns
  parts <- c(parts[1], Filter(function(part) ncol(part$data) > 0,
                              parts[-c(1, length(parts))]))
  views <- lapply(parts, function(part) {
    rows <- .indicesIn(x, subsetName, .columnKind(what)$indices,
                       part$container)
    data <- part$data
    # cutting the names too would take most of the time
    rownames(data) <- NULL
    data[rows, , drop = FALSE]
  })
  list(data = do.call(cbind, views),
       owners = .perColumn(parts, "owner"),
       sources = .perColumn(parts, "source"))
}

# The element called name of parts (from .columnParts()), once for each of
# their columns
.perColumn <- function(parts, name) {
  rep(vapply(parts, `[[`, character(1), name),
      vapply(parts, function(part) ncol(part$data), integer(1)))
}

# Where each rowData or colData (what) column that subsetName sees is
# stored, its own included, named by column, as .assayOwners() gives it
# for assays: "" for the main object or its altExp, or a subset's name
.columnOwners <- function(x, subsetName, what) {
  parts <- .columnParts(x, subsetName, what)
  owners <- .perColumn(parts, "owner")
  names(owners) <- unlist(lapply(parts, function(part) colnames(part$data)))
  owners
}

# Stores value as subsetName's rowData or colData (what), with the unlink
# rule for changed linked columns, and says which are unlinked
.setSubsetData <- function(x, subsetName, what, value, unlink) {
  plan <- .planColumns(x, subsetName, what, value)
  sources <- .checkUnlinked(plan$sources, subsetName, unlink)
  x <- .storeColumns(x, subsetName, what, plan$columns)
  .unlinkMessages(subsetName, sources)
  x
}

# What subsetName stores to see value as its rowData or colData (what):
# columns, those of value that aren't linked with the same values; and
# sources, named by column, where each changed linked one is linked from,
# for the unlink check. Columns that share a name are compared together.
.planColumns <- function(x, subsetName, what, value) {
  kind <- .columnKind(what)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  size <- nrow(kind$get(internal))
  value <- .asSubsetData(value)
  if (is.null(value))
    value <- S4Vectors::make_zero_col_DFrame(size)
  # rowData<- repeats a shorter value whose rows divide the subset's, so
  # what it stores is what is compared
  if (what == "rowData" && nrow(value) > 0 && nrow(value) < size
      && size %% nrow(value) == 0) {
    value <- value[rep_len(seq_len(nrow(value)), size), , drop = FALSE]
    rownames(value) <- NULL
  }
  value <- .keepSubsetNames(value, kind$names(internal), subsetName,
                            kind$word)
  # of the wrong size: rowData<- or colData<- gives the error
  if (nrow(value) != size)
    return(list(columns = value, sources = character(0)))
  linked <- .linkedData(x, subsetName, what)
  linkedNames <- colnames(linked$data)
  shared <- intersect(colnames(value), linkedNames)
  changed <- shared[!vapply(shared, function(name) {
    .sameFrame(value[, colnames(value) == name, drop = FALSE],
               linked$data[, linkedNames == name, drop = FALSE])
  }, logical(1))]
  unchanged <- setdiff(shared, changed)
  if (what == "colData" && .hasMainSamples(x, subsetName)) {
    if ("sample_id" %in% changed)
      stop("'sample_id' of subset '", subsetName, "' is always the main ",
           "object's, so it can't be changed in a subset. Change it with ",
           "colData(x)$sample_id.")
    # stored all the same, as SpatialExperiment needs it
    unchanged <- setdiff(unchanged, "sample_id")
  }
  sources <- linked$sources[match(changed, linkedNames)]
  names(sources) <- changed
  list(columns = value[, !colnames(value) %in% unchanged, drop = FALSE],
       sources = sources)
}

# x with columns, a DataFrame, as all of the rowData or colData (what)
# that subsetName itself stores
.storeColumns <- function(x, subsetName, what, columns) {
  kind <- .columnKind(what)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  # colData<- takes the subset's column names from the rownames, and
  # rowData<- ignores them and matches rows by position (#100)
  columns <- .keepSubsetNames(columns, kind$names(internal), subsetName,
                              kind$word)
  S4Vectors::mcols(columns) <- .ownColumnInfo(S4Vectors::mcols(columns))
  .internalAssay(.subsets(x)[[subsetName]]) <-
    kind$set(internal, value = columns)
  x
}

# The metadata of a subset's own columns, info, without the entries that
# are NA for all of them, which cbind() fills in next to linked columns
# that have them; NULL if none is left
.ownColumnInfo <- function(info) {
  if (is.null(info))
    return(NULL)
  empty <- vapply(seq_len(ncol(info)), function(i) {
    # is.na() has no method for some classes, which can't hold NA either
    isTRUE(tryCatch(all(is.na(info[[i]])), error = function(e) FALSE))
  }, logical(1))
  if (all(empty))
    return(NULL)
  info[, !empty, drop = FALSE]
}

# A subset's rowData or colData: a DataFrame, a data.frame (converted) or
# NULL, as rowData<- and colData<- with subsetName take (#97)
.asSubsetData <- function(value) {
  if (is.data.frame(value))
    return(S4Vectors::DataFrame(value, check.names = FALSE))
  if (!is.null(value) && !methods::is(value, "DataFrame"))
    stop("'value' must be a DataFrame, a data.frame or NULL.")
  value
}

# TRUE if two data frames have the same column names and values
.sameFrame <- function(a, b) {
  identical(dim(a), dim(b)) && identical(colnames(a), colnames(b)) &&
    all(vapply(seq_len(ncol(a)), function(i) .sameColumn(a[[i]], b[[i]]),
               logical(1)))
}

# TRUE if two rowData or colData columns hold the same values, whatever
# their names, or the row names of a matrix or data frame, and whether
# integer or double, or an Rle or a plain vector. A factor and a character
# vector differ, so that converting a linked column isn't dropped with no
# message.
.sameColumn <- function(a, b) {
  isFrame <- function(column) {
    is.data.frame(column) || methods::is(column, "DataFrame")
  }
  if (isFrame(a) || isFrame(b))
    return(isFrame(a) && isFrame(b) && .sameFrame(a, b))
  a <- .plainColumn(a)
  b <- .plainColumn(b)
  # a sparse or delayed matrix, compared as assays are
  if (length(dim(a)) == 2 && length(dim(b)) == 2 && (isS4(a) || isS4(b)))
    return(identical(dim(a), dim(b)) && identical(colnames(a), colnames(b))
           && .elementType(a) == .elementType(b) && .sameAssay(a, b))
  if (methods::is(a, "XStringSet") && methods::is(b, "XStringSet")
      && !methods::is(a, "QualityScaledXStringSet"))
    return(identical(class(a), class(b))
           && identical(S4Vectors::mcols(a), S4Vectors::mcols(b))
           && identical(as.character(a), as.character(b)))
  .sameObject(a, b)
}

# TRUE if a and b are identical, with what is behind any external pointer
# in them, such as the sequences of a DNAStringSet in a list: identical()
# itself compares only the pointers' addresses, which can be the same for
# different sequences. Serializing writes the sequences.
.sameObject <- function(a, b) {
  if (identical(a, b, extptr.as.ref = TRUE))
    return(TRUE)
  identical(a, b) && identical(serialize(a, NULL, version = 2),
                               serialize(b, NULL, version = 2))
}

# The type of a matrix's values, of any class, with integer as double
.elementType <- function(x) {
  type <- typeof(as.vector(x[0, , drop = FALSE]))
  if (type == "integer") "double" else type
}

# column without names, or row names if it is a matrix, an Rle as a plain
# vector, integers as doubles, and without the mark of I()
.plainColumn <- function(column) {
  if (methods::is(column, "Rle"))
    column <- S4Vectors::decode(column)
  if (!isS4(column) && inherits(column, "AsIs"))
    oldClass(column) <- setdiff(oldClass(column), "AsIs")
  if (length(dim(column)) == 2) {
    # rownames<- leaves an empty list of dimnames, which isn't NULL
    columnNames <- colnames(column)
    dimnames(column) <- if (!is.null(columnNames)) list(NULL, columnNames)
  } else if (!is.null(names(column))) {
    names(column) <- NULL
  }
  if (is.integer(column) && !is.factor(column))
    storage.mode(column) <- "double"
  column
}

# Setting a subset's colData must not rename its columns, nor its rowData
# put values against other rows: value's rownames must be NULL, and are
# then filled in, or the same as the subset's names. what is "row" or
# "column". A value of the wrong size is left for rowData<- or colData<-
# to reject, so its error is about the size, not the names.
.keepSubsetNames <- function(value, currentNames, subsetName, what) {
  if (is.null(value) || nrow(value) != length(currentNames))
    return(value)
  if (is.null(rownames(value))) {
    rownames(value) <- currentNames
  } else if (!is.null(currentNames)
             && !identical(rownames(value), currentNames)) {
    stop("The rownames of 'value' must be NULL or the ", what, " names of ",
         "subset '", subsetName, "', in the same order.")
  }
  value
}

#' @title Reduced dimensions of subsets in ExperimentSubset objects
#' @description Get or set the reduced dimensions, such as a PCA or UMAP,
#'   of a subset by naming it with \code{subsetName}. Without
#'   \code{subsetName}, these methods act on the main object, as for
#'   \code{SingleCellExperiment}. They exist for the classes that extend
#'   \code{SingleCellExperiment}: \code{SubsetSingleCellExperiment},
#'   \code{SubsetSpatialExperiment} and \code{SubsetTreeSummarizedExperiment}.
#'   \code{\link{reducedDimNames}} and \code{\link{reducedDimNames<-}}
#'   have their own pages.
#' @param x An \code{ExperimentSubset} object.
#' @param type \code{character(1)} or \code{integer(1)} The name or
#'   position of the reduced dimension. Leave it out for the first one.
#' @param withDimnames \code{logical(1)} Passed on to
#'   \code{\link[SingleCellExperiment]{reducedDim<-}} or
#'   \code{\link[SingleCellExperiment]{reducedDims<-}}. Default \code{TRUE}.
#' @param ... \describe{
#'     \item{\code{subsetName}}{\code{character(1)} Name of the subset whose
#'       reduced dimensions to get or set. Leave it out for the main
#'       object's. Give it by name: for \code{reducedDims<-}, a subset name
#'       in second place is \code{withDimnames}, and an error.}
#'   }
#'   Other arguments are passed on to the \code{SingleCellExperiment}
#'   method, for the subset or the main object.
#' @param value For \code{reducedDim<-}, a matrix with one row per column
#'   of the subset (or of the main object). For \code{reducedDims<-}, a
#'   named list of such matrices, which replaces all of them.
#' @return \code{reducedDim()} returns a matrix and \code{reducedDims()} a
#'   list of them. \code{reducedDim<-} and \code{reducedDims<-} return
#'   \code{x} with the reduced dimensions stored.
#' @seealso \code{\link[SingleCellExperiment]{reducedDims}}
#' @name ExperimentSubset-reducedDim
#' @examples
#' # an object with 10 genes and 20 cells
#' set.seed(1)
#' counts <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("cell", 1:20)
#' es <- ExperimentSubset(list(counts = counts))
#' # a subset of the first 5 genes and the first 8 cells
#' es <- createSubset(es, subsetName = "first", rows = 1:5, cols = 1:8)
#' # a 2-dimensional embedding of the subset's 8 cells
#' embedding <- matrix(rnorm(16), ncol = 2)
#' # store it in the subset
#' reducedDim(es, "PCA", subsetName = "first") <- embedding
#' # read it back
#' reducedDim(es, "PCA", subsetName = "first")
#' # all of the subset's reduced dimensions
#' reducedDims(es, subsetName = "first")
#' # replace them all with a list of two
#' reducedDims(es, subsetName = "first") <- list(PCA = embedding,
#'                                               UMAP = embedding * 2)
#' reducedDimNames(es, subsetName = "first")
NULL

#' @importMethodsFrom SingleCellExperiment reducedDim
.reducedDim <- function(x, type, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, type, ...))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  .checkCanStore(internal, subsetName, "SingleCellExperiment", "reducedDims")
  # a missing type can't be passed into a second S4 dispatch
  if (missing(type))
    return(do.call(reducedDim, c(list(internal), .otherArgs(...))))
  do.call(reducedDim, c(list(internal, type), .otherArgs(...)))
}

#' @importMethodsFrom SingleCellExperiment reducedDim<-
`.reducedDim<-` <- function(x, type, ..., value) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, type, ..., value = value))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  .checkCanStore(internal, subsetName, "SingleCellExperiment", "reducedDims")
  if (missing(type))
    args <- c(list(internal), .otherArgs(...), list(value = value))
  else
    args <- c(list(internal, type), .otherArgs(...), list(value = value))
  .internalAssay(.subsets(x)[[subsetName]]) <- do.call(`reducedDim<-`, args)
  return(x)
}

#' @importMethodsFrom SingleCellExperiment reducedDims
.reducedDims <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  if (!methods::is(internal, "SingleCellExperiment"))
    return(S4Vectors::SimpleList())
  do.call(reducedDims, c(list(internal), .otherArgs(...)))
}

# Exported so ExperimentSubset::`reducedDims<-` still works; it is now
# SingleCellExperiment's generic, with the methods in R/Subset*.R (#26).
#' @importMethodsFrom SingleCellExperiment reducedDims<-
#' @exportMethod reducedDims<-
`.reducedDims<-` <- function(x, ..., value) {
  arglist <- list(...)
  # the package's old generic took subsetName second, where SCE's has
  # withDimnames, so reducedDims(x, "name") <- value now lands there (#26)
  if (is.character(arglist[["withDimnames"]]))
    stop("'withDimnames' must be TRUE or FALSE, not a subset name. To set ",
         "the reducedDims of a subset, name the subset with subsetName =, ",
         "as in reducedDims(x, subsetName = \"", arglist[["withDimnames"]][1],
         "\") <- value.")
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ..., value = value))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  .checkCanStore(internal, subsetName, "SingleCellExperiment", "reducedDims")
  args <- c(list(internal), .otherArgs(...), list(value = value))
  .internalAssay(.subsets(x)[[subsetName]]) <- do.call(`reducedDims<-`, args)
  x
}

# The package keeps its own reducedDimNames generics: SingleCellExperiment's
# have no ..., so subsetName can't pass through them (#26). Calls without
# subsetName go to SingleCellExperiment's unchanged.

#' @rdname reducedDimNames
setMethod(
  f = "reducedDimNames",
  signature = "ANY",
  definition = function(x, ...) {
    .checkReducedDimNamesArgs(x, ...)
    arglist <- list(...)
    if (!"subsetName" %in% names(arglist))
      return(SingleCellExperiment::reducedDimNames(x))
    subsetName <- arglist[["subsetName"]]
    .isSubset(x, subsetName)
    internal <- .internalAssay(.subsets(x)[[subsetName]])
    if (!methods::is(internal, "SingleCellExperiment"))
      return(character(0))
    SingleCellExperiment::reducedDimNames(internal)
  }
)

# SingleCellExperiment's reducedDimNames() takes only x, so anything in ...
# other than a named subsetName would be dropped without a message (#82).
.checkReducedDimNamesArgs <- function(x, ...) {
  nSubsetNames <- sum(names(list(...)) == "subsetName")
  if (nSubsetNames > 1L)
    stop("reducedDimNames() takes one 'subsetName', not several.")
  others <- .otherArgs(...)
  if (length(others) == 0L)
    return(invisible(NULL))
  otherNames <- names(others)
  if (is.null(otherNames))
    otherNames <- rep("", length(others))
  first <- others[[1]]
  # a lone string by position is a subset name; say how to give it, or,
  # for an x without subsets, give .isSubset()'s error that it has none
  if (nSubsetNames == 0L && length(others) == 1L && otherNames == ""
      && is.character(first) && length(first) == 1L) {
    if (!.hasSubsets(list(x)))
      .isSubset(x, first)
    stop("To get the reducedDimNames of a subset, name the subset with ",
         "subsetName =, as in reducedDimNames(x, subsetName = \"", first,
         "\").")
  }
  otherNames[otherNames == ""] <- "an unnamed argument"
  stop("reducedDimNames() takes only 'x' and 'subsetName'. Remove: ",
       paste(unique(otherNames), collapse = ", "), ".")
}

#' @rdname reducedDimNames-set
setReplaceMethod(
  f = "reducedDimNames",
  signature = "ANY",
  definition = function(x, subsetName, value) {
    if (missing(subsetName)) {
      SingleCellExperiment::reducedDimNames(x) <- value
      return(x)
    }
    .isSubset(x, subsetName)
    internal <- .internalAssay(.subsets(x)[[subsetName]])
    .checkCanStore(internal, subsetName, "SingleCellExperiment",
                   "reducedDims")
    SingleCellExperiment::reducedDimNames(internal) <- value
    .internalAssay(.subsets(x)[[subsetName]]) <- internal
    x
  }
)

#' @title rowData and colData of subsets in ExperimentSubset objects
#' @description Get or set the \code{rowData} or \code{colData} of a subset
#'   by naming it with \code{subsetName}. Without \code{subsetName}, these
#'   methods act on the main object, as for the class \code{x} extends.
#'
#'   A subset sees the columns of the main object, then those of each subset
#'   it was made from, directly or through other subsets, then its own. The
#'   columns of its parents are linked, as assays are: they are looked up at
#'   each read, so a change to them is seen in the subset, and they aren't
#'   stored again. A column hides those of the same name from further up.
#'   The rowData of a subset made with \code{createSubset(altExp =)} is that
#'   altExp's, as its rows are the altExp's features.
#'
#'   To add one column, use
#'   \code{colData(x, subsetName = "name")$column <- values}. When setting a
#'   subset's data:
#'   \itemize{
#'     \item A linked column with the same values isn't stored. The names of
#'       the values don't matter, nor whether they are integer or double, or
#'       an \code{Rle} or a plain vector. A factor and a character vector do
#'       differ.
#'     \item A linked column with other values is an error, unless
#'       \code{unlink} allows it. The subset then stores its own, with a
#'       message, and the subsets made from it see that one.
#'     \item A linked column that \code{value} doesn't have stays linked. So
#'       it can't be removed in a subset, and renaming it stores a copy
#'       under the new name.
#'     \item The subset's own columns are replaced by those in \code{value}.
#'       Setting one to \code{NULL} removes it, and a linked column of that
#'       name is seen again.
#'     \item Changes to the metadata of a linked column (its row of
#'       \code{mcols()}) aren't stored.
#'   }
#'   The \code{sample_id} of a \code{SpatialExperiment} is always the main
#'   object's, and changing it in a subset is an error, even with
#'   \code{unlink}.
#' @param x An \code{ExperimentSubset} object.
#' @param use.names \code{logical(1)} Whether the \code{rowData} returned
#'   has row names. Default \code{TRUE}.
#' @param ... \describe{
#'     \item{\code{subsetName}}{\code{character(1)} Name of the subset whose
#'       data to get or set. Leave it out for the main object's.}
#'     \item{\code{parentRowData}}{\code{logical(1)} For \code{rowData()}
#'       of a subset, whether to include the linked columns of its parents;
#'       \code{FALSE} gives only the subset's own. Default \code{TRUE}.}
#'     \item{\code{parentColData}}{\code{logical(1)} The same for
#'       \code{colData()}. Default \code{TRUE}.}
#'     \item{\code{unlink}}{For \code{rowData<-} and \code{colData<-} with
#'       \code{subsetName}: \code{TRUE}, \code{FALSE} or a character vector
#'       of column names. Store columns of \code{value} that have the name
#'       of a linked column but other values: with \code{TRUE}, every such
#'       column; with names, only those. Any other such column is an error,
#'       and nothing is stored. A message names each column that is
#'       unlinked. Default \code{FALSE}. Any other value is an error without
#'       \code{subsetName}.}
#'   }
#'   Without \code{subsetName}, other arguments are passed on to the method
#'   of the class \code{x} extends.
#' @param value A \code{DataFrame} with one row per row (\code{rowData<-})
#'   or column (\code{colData<-}) of the subset or the main object, or
#'   \code{NULL} to remove all columns, or all of the subset's own (a
#'   \code{SpatialExperiment} keeps its \code{sample_id} column). For a
#'   subset, a \code{data.frame}
#'   is also accepted and converted to a \code{DataFrame}; for the main
#'   object, \code{colData<-} with a \code{data.frame} is an error. For a
#'   subset, the rownames of \code{value} must be \code{NULL} or the
#'   subset's row names (\code{rowData<-}) or column names
#'   (\code{colData<-}), in the same order.
#' @return \code{rowData()} and \code{colData()} return a \code{DataFrame}.
#'   The setters return \code{x} with the data set.
#' @seealso \code{\link{subsetRowData}}, \code{\link{subsetColData}},
#'   \code{\link[SummarizedExperiment]{rowData}},
#'   \code{\link[SummarizedExperiment]{colData}}
#' @name ExperimentSubset-rowData-colData
#' @examples
#' # an object with 10 genes and 20 cells
#' set.seed(1)
#' counts <- matrix(rpois(200, lambda = 5), nrow = 10)
#' rownames(counts) <- paste0("gene", 1:10)
#' colnames(counts) <- paste0("cell", 1:20)
#' es <- ExperimentSubset(list(counts = counts))
#' # a sample label for every cell of the main object
#' es$sample <- rep(c("A", "B"), each = 10)
#' # a subset of the first 5 genes and the first 8 cells
#' es <- createSubset(es, subsetName = "first", rows = 1:5, cols = 1:8)
#' # a cluster label for each of the subset's 8 cells
#' colData(es, subsetName = "first")$cluster <- rep(1:2, times = 4)
#' # the main object's columns, linked, then the subset's own
#' colData(es, subsetName = "first")
#' # only the subset's own columns
#' colData(es, subsetName = "first", parentColData = FALSE)
#' # other values for a linked column need unlink
#' colData(es, subsetName = "first", unlink = "sample")$sample <- "C"
#' colData(es, subsetName = "first")
#' # the main object's column is unchanged
#' es$sample
#' # without its own column, the subset sees the linked one again
#' colData(es, subsetName = "first")$sample <- NULL
#' colData(es, subsetName = "first")
NULL

.rowData <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  out <- .getSubsetData(x, arglist[["subsetName"]], "rowData", arglist)
  if (isFALSE(arglist$use.names))
    rownames(out) <- NULL
  out
}

.colData <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  .getSubsetData(x, arglist[["subsetName"]], "colData", arglist)
}

# subsetName's rowData or colData (what) for a getter called with the
# arguments in arglist, of which parentRowData or parentColData is TRUE
# if not given
.getSubsetData <- function(x, subsetName, what, arglist = list()) {
  .isSubset(x, subsetName)
  argument <- if (what == "rowData") "parentRowData" else "parentColData"
  parent <- TRUE
  if (argument %in% names(arglist))
    parent <- arglist[[argument]]
  .checkParentFlag(parent, argument)
  .subsetData(x, subsetName, what, parent)
}

#' @importMethodsFrom SummarizedExperiment rowData<-
`.rowData<-` <- function(x, ..., value) {
  arglist <- list(...)
  unlink <- .unlinkArg(arglist, "column names")
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ..., value = value))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .setSubsetData(x, subsetName, "rowData", value, unlink)
}

#' @importMethodsFrom SummarizedExperiment colData<-
`.colData<-` <- function(x, ..., value) {
  arglist <- list(...)
  unlink <- .unlinkArg(arglist, "column names")
  if (!"subsetName" %in% names(arglist)) {
    # as SummarizedExperiment, which has no method for other values (#99)
    if (!is.null(value) && !methods::is(value, "DataFrame"))
      stop("'value' must be a DataFrame or NULL.")
    return(callNextMethod(x, ..., value = value))
  }
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .setSubsetData(x, subsetName, "colData", value, unlink)
}

.subsetColnames <- function(x, subsetName) {
  subsetName <- .owningSubset(x, subsetName)
  colnames(.internalAssay(.subsets(x)[[subsetName]]))
}

`.subsetColnames<-` <- function(x, subsetName, value) {
  subsetName <- .owningSubset(x, subsetName)
  colnames(.internalAssay(.subsets(x)[[subsetName]])) <- value
  return(x)
}

.subsetRownames <- function(x, subsetName) {
  subsetName <- .owningSubset(x, subsetName)
  rownames(.internalAssay(.subsets(x)[[subsetName]]))
}

`.subsetRownames<-` <- function(x, subsetName, value) {
  subsetName <- .owningSubset(x, subsetName)
  rownames(.internalAssay(.subsets(x)[[subsetName]])) <- value
  return(x)
}

# Accessors for the trees of one dimension, "row" or "col", of a
# TreeSummarizedExperiment (#35)
.treeDim <- function(dim) {
  if (dim == "row")
    return(list(name = "rowTree", namesWord = "rowname", tree = rowTree,
                links = rowLinks, indices = .rowIndices, names = rownames,
                parentArg = "parentRowLinkData"))
  list(name = "colTree", namesWord = "column name", tree = colTree,
       links = colLinks, indices = .colIndices, names = colnames,
       parentArg = "parentColLinkData")
}

# The nearest subset in subsetName's chain, itself first, whose internal
# object has() what it looks for, or NULL if none does
.nearestOwner <- function(x, subsetName, has) {
  for (subset in rev(.subsetChain(x, subsetName))) {
    if (has(.internalAssay(.subsets(x)[[subset]])))
      return(subset)
  }
  NULL
}

# Positions in owner, a subset in subsetName's chain, of subsetName's rows
# or columns
.ownerPositions <- function(x, subsetName, owner, getIndices) {
  match(.indicesIn(x, subsetName, getIndices),
        .indicesIn(x, owner, getIndices))
}

# The subset in subsetName's chain that stores the trees along dim that
# apply to it, or NULL if the main object's apply
.treeOwner <- function(x, subsetName, dim) {
  tree <- .treeDim(dim)$tree
  # the internal object of a subset made from an altExp may hold no trees
  .nearestOwner(x, subsetName, function(internal) {
    methods::is(internal, "TreeSummarizedExperiment") &&
      length(tree(internal, NULL)) > 0
  })
}

# Stops for the row tree of a subset made from an altExp, or from one:
# its rows aren't the main object's, which the row tree is for
.checkTreeDim <- function(x, subsetName, dim) {
  if (dim != "row")
    return(invisible(NULL))
  root <- .rowRoot(x, subsetName)
  if (!is.null(root))
    stop("Subset '", subsetName, "' is made from altExp '", root$altExp,
         "'; its rows aren't the main object's, so the row tree doesn't ",
         "apply.")
  invisible(NULL)
}

# TRUE if subsetName's internal object can hold reducedDims and altExps;
# that of a subset made from an altExp that is a plain
# SummarizedExperiment can't
.holdsSce <- function(x, subsetName) {
  methods::is(.internalAssay(.subsets(x)[[subsetName]]),
              "SingleCellExperiment")
}

# The names of the altExps internal stores; none if it can't hold any
.storedAltExpNames <- function(internal) {
  if (!methods::is(internal, "SingleCellExperiment"))
    return(character(0))
  altExpNames(internal)
}

# Stops unless subsetName's internal object, of the class of the altExp a
# subset made from an altExp starts from, is of class, which can store
# what
.checkCanStore <- function(internal, subsetName, class, what) {
  if (!methods::is(internal, class))
    stop("Subset '", subsetName, "' is a ", class(internal)[1],
         ", which can't store ", what, ".")
  invisible(NULL)
}

# The object that holds the trees of owner, from .treeOwner()
.treeHolder <- function(x, owner) {
  if (is.null(owner))
    return(x)
  .internalAssay(.subsets(x)[[owner]])
}

.subsetTree <- function(x, subsetName, dim, whichTree = 1,
                        owner = .treeOwner(x, subsetName, dim)) {
  .isSubset(x, subsetName)
  .checkTreeDim(x, subsetName, dim)
  holder <- .treeHolder(x, owner)
  # a subset made from a TreeSummarizedExperiment altExp of a main object
  # that isn't one has no tree but its own
  if (!methods::is(holder, "TreeSummarizedExperiment"))
    return(NULL)
  .treeDim(dim)$tree(holder, whichTree)
}

# The links of subsetName's rows or columns to the tree that applies to
# them; with parentLinkData FALSE, only to a tree a subset stores
.subsetLinks <- function(x, subsetName, dim, parentLinkData = TRUE,
                         owner = .treeOwner(x, subsetName, dim)) {
  .isSubset(x, subsetName)
  .checkTreeDim(x, subsetName, dim)
  d <- .treeDim(dim)
  if (!isTRUE(parentLinkData) && !isFALSE(parentLinkData))
    stop("'", d$parentArg, "' must be TRUE or FALSE.")
  if (!is.null(owner)) {
    out <- d$links(.treeHolder(x, owner))
    out <- out[.ownerPositions(x, subsetName, owner, d$indices), ,
               drop = FALSE]
  } else if (parentLinkData && methods::is(x, "TreeSummarizedExperiment")
             && !is.null(d$links(x))) {
    out <- d$links(x)[.indicesIn(x, subsetName, d$indices), , drop = FALSE]
  } else {
    return(NULL)
  }
  rownames(out) <- d$names(.internalAssay(.subsets(x)[[subsetName]]))
  out
}

`.subsetTree<-` <- function(x, subsetName, dim, value) {
  .isSubset(x, subsetName)
  if (!is.null(value) && !inherits(value, "phylo"))
    stop("'value' must be a phylo tree or NULL.")
  .checkTreeDim(x, subsetName, dim)
  d <- .treeDim(dim)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  .checkCanStore(internal, subsetName, "TreeSummarizedExperiment",
                 paste("a", d$name))
  labels <- d$names(internal)
  if (!is.null(value)) {
    if (is.null(labels))
      stop("Subset '", subsetName, "' has no ", d$namesWord, "s to match ",
           "to the node labels of 'value'.")
    nodeLabels <- c(value$tip.label, value$node.label)
    notFound <- unique(labels[!labels %in% nodeLabels])
    if (length(notFound))
      stop("Every ", d$namesWord, " of subset '", subsetName, "' must be ",
           "a node label of 'value'. Not found: ", .listNames(notFound), ".")
    repeated <- .repeatedLabels(value, labels)
    if (length(repeated))
      stop("Each ", d$namesWord, " of subset '", subsetName, "' must be ",
           "the label of only one node of 'value'. Repeated: ",
           .listNames(repeated), ".")
  }
  .internalAssay(.subsets(x)[[subsetName]]) <-
    .replaceTree(internal, dim, value, labels)
  x
}

# Those of labels that label more than one node of tree; rows are linked
# by label, so such a row could go to the wrong node
.repeatedLabels <- function(tree, labels) {
  nodeLabels <- c(tree$tip.label, tree$node.label)
  unique(labels[labels %in% nodeLabels[duplicated(nodeLabels)]])
}

# Up to ten of names, comma-separated
.listNames <- function(names) {
  shown <- paste(names[seq_len(min(10, length(names)))], collapse = ", ")
  if (length(names) > 10) paste0(shown, ", ...") else shown
}

# object with tree, linking each row or column to the node labelled by
# labels, as its only tree along dim; a NULL tree removes them all.
# Setting the names again gives the links the names changeTree() drops
#' @importFrom TreeSummarizedExperiment changeTree
.replaceTree <- function(object, dim, tree, labels) {
  if (dim == "row") {
    rowTree(object) <- NULL
    if (!is.null(tree)) {
      object <- changeTree(object, rowTree = tree, rowNodeLab = labels)
      rownames(object) <- rownames(object)
    }
  } else {
    colTree(object) <- NULL
    if (!is.null(tree)) {
      object <- changeTree(object, colTree = tree, colNodeLab = labels)
      colnames(object) <- colnames(object)
    }
  }
  object
}

# out, from .getSubsetExperiment(), with the trees that subsetName or a
# subset it was made from stores in place of the main object's
.withSubsetTrees <- function(x, subsetName, out) {
  # a subset made from an altExp starts from the altExp, not the main
  # object, so it gets the main object's column tree here too
  fromAltExp <- !is.null(.rowRoot(x, subsetName))
  for (dim in .treeDims(x, subsetName)) {
    owner <- .treeOwner(x, subsetName, dim)
    if (is.null(owner) && !fromAltExp)
      next
    links <- .subsetLinks(x, subsetName, dim, TRUE, owner)
    if (is.null(links))
      next
    whichTree <- if (is.null(owner)) unique(links$whichTree) else 1
    # TreeSummarizedExperiment stores one tree per dimension here
    if (length(whichTree) == 1)
      out <- .replaceTree(out, dim,
                          .subsetTree(x, subsetName, dim, whichTree, owner),
                          links$nodeLab)
  }
  out
}

# Stores as subsetName's own, for setSubsetExperiment(), a row or column
# tree of value that differs from the one the subset sees; both are
# checked before either is stored
.storeChangedTrees <- function(x, subsetName, value) {
  if (!methods::is(value, "TreeSummarizedExperiment"))
    return(x)
  changed <- Filter(function(dim) .treeChanged(x, subsetName, value, dim),
                    .treeDims(x, subsetName))
  for (dim in changed) {
    d <- .treeDim(dim)
    trees <- d$tree(value, NULL)
    labels <- d$links(value)$nodeLab
    if (length(trees) > 1 || anyNA(labels)
        || (length(trees) && length(.repeatedLabels(trees[[1]], labels))))
      stop("Subset '", subsetName, "' can store only a single ", d$name,
           " with a node label for each of its ", d$namesWord, "s that ",
           "labels only one node.")
  }
  for (dim in changed) {
    d <- .treeDim(dim)
    trees <- d$tree(value, NULL)
    if (!length(trees)) {
      message("Subset '", subsetName, "' keeps its ", d$name, "; a subset ",
              "always uses its own tree, a parent's or the main object's.")
      next
    }
    internal <- .internalAssay(.subsets(x)[[subsetName]])
    .internalAssay(.subsets(x)[[subsetName]]) <-
      .replaceTree(internal, dim, trees[[1]], d$links(value)$nodeLab)
    message("Subset '", subsetName, "' now stores its own ", d$name, ".")
  }
  x
}

# The dims along which subsetName can have trees: not its rows if it was
# made from an altExp, or from one
.treeDims <- function(x, subsetName) {
  if (is.null(.rowRoot(x, subsetName))) c("row", "col") else "col"
}

# Whether value's trees and links along dim differ from those the subset
# sees: the trees its links use, which TreeSummarizedExperiment's [ keeps,
# in any order
.treeChanged <- function(x, subsetName, value, dim) {
  d <- .treeDim(dim)
  trees <- d$tree(value, NULL)
  links <- d$links(value)
  owner <- .treeOwner(x, subsetName, dim)
  seen <- .subsetLinks(x, subsetName, dim, TRUE, owner)
  if (!length(trees) || is.null(seen))
    return(length(trees) > 0 || !is.null(seen))
  held <- d$tree(.treeHolder(x, owner), NULL)
  used <- held[names(held) %in% seen$whichTree]
  byName <- function(trees) trees[order(names(trees))]
  !(identical(byName(trees), byName(used))
    && identical(as.integer(links$nodeNum), as.integer(seen$nodeNum))
    && identical(as.character(links$whichTree),
                 as.character(seen$whichTree)))
}

# The nearest subset in subsetName's chain, itself first, that stores its
# own spatialCoords, or NULL if none does and the main object's apply (#72)
.spatialCoordsOwner <- function(x, subsetName) {
  # the internal object of a subset made from an altExp may have no
  # spatialCoords at all
  .nearestOwner(x, subsetName, function(internal) {
    methods::is(internal, "SpatialExperiment") &&
      isTRUE(ncol(spatialCoords(internal)) > 0)
  })
}

# The coordinates subsetName sees: its own, or those of the nearest subset
# it was made from that has its own, cut to its spots, or else the main
# object's
.subsetSpatialCoords <- function(x, subsetName) {
  .isSubset(x, subsetName)
  rootCols <- .indicesIn(x, subsetName, .colIndices)
  owner <- .spatialCoordsOwner(x, subsetName)
  # a subset made from a SpatialExperiment altExp of a main object that
  # isn't one has no coordinates but its own
  if (is.null(owner) && !methods::is(x, "SpatialExperiment"))
    return(matrix(numeric(0), nrow = length(rootCols), ncol = 0))
  if (is.null(owner))
    return(spatialCoords(x)[rootCols, , drop = FALSE])
  ownerCoords <- spatialCoords(.internalAssay(.subsets(x)[[owner]]))
  out <- ownerCoords[.ownerPositions(x, subsetName, owner, .colIndices), ,
                     drop = FALSE]
  # the subset's own spot names, which subsetColnames<- may have changed
  rownames(out) <- colnames(.internalAssay(.subsets(x)[[subsetName]]))
  out
}

# Stores value as subsetName's own coordinates; NULL removes them (#72)
#' @importMethodsFrom SpatialExperiment spatialCoords<-
`.subsetSpatialCoords<-` <- function(x, subsetName, value) {
  .isSubset(x, subsetName)
  internal <- .internalAssay(.subsets(x)[[subsetName]])
  .checkCanStore(internal, subsetName, "SpatialExperiment", "spatialCoords")
  if (!is.null(value)) {
    if (!is.matrix(value) || !is.numeric(value))
      stop("'value' must be a numeric matrix or NULL.")
    if (ncol(value) == 0)
      stop("'value' must have one or more columns; use NULL to remove ",
           "the subset's own coordinates.")
    if (nrow(value) != ncol(internal))
      stop("'value' must have one row for each of the ", ncol(internal),
           " spots in subset '", subsetName, "'.")
    value <- .keepSubsetNames(value, colnames(internal), subsetName,
                              "column")
  } else {
    # an empty matrix, as a subset without its own coordinates has
    value <- matrix(numeric(0), nrow = ncol(internal), ncol = 0)
  }
  spatialCoords(internal) <- value
  .internalAssay(.subsets(x)[[subsetName]]) <- internal
  x
}

# For setSubsetExperiment(): stores value's coordinates as subsetName's
# own, with a message, if value is a SpatialExperiment whose coordinates
# differ from those subsetName sees, whatever their rownames or type.
# Their rownames may be the main object's, so they are dropped.
.storeChangedSpatialCoords <- function(x, subsetName, value) {
  if (!methods::is(value, "SpatialExperiment"))
    return(x)
  seen <- .subsetSpatialCoords(x, subsetName)
  coords <- spatialCoords(value)
  if (identical(colnames(coords), colnames(seen)) && .sameAssay(coords, seen))
    return(x)
  rownames(coords) <- NULL
  .subsetSpatialCoords(x, subsetName) <- coords
  message("Subset '", subsetName, "' now stores its own spatialCoords.")
  x
}

# The rows of the main object's imgData for the samples of subsetName's
# spots, looked up on each read (#72)
.subsetImgData <- function(x, subsetName) {
  .isSubset(x, subsetName)
  rootCols <- .indicesIn(x, subsetName, .colIndices)
  images <- imgData(x)
  images[images$sample_id %in% x$sample_id[rootCols], , drop = FALSE]
}

#' @importMethodsFrom SpatialExperiment spatialCoords
.spatialCoords <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  subsetName <- arglist[["subsetName"]]
  .isSubset(x, subsetName)
  .subsetSpatialCoords(x, subsetName)
}

# Used by both subsetSpatialData() and spatialData(x, subsetName =), which
# are defunct in step with SpatialExperiment's spatialData(), deprecated
# there (#34, #71). They fail before checking subsetName, as the setter
# does.
.subsetSpatialData <- function() {
  msg <- paste0(
    "subsetSpatialData() and spatialData(x, subsetName =) are defunct, ",
    "as spatialData() is deprecated in SpatialExperiment, which keeps ",
    "these columns in colData. Use subsetColData(x, subsetName) instead, ",
    "which returns all of the colData columns the subset sees.\n",
    "See help(\"Defunct\")"
  )
  # through do.call() so BiocCheck, which flags any .Defunct() call,
  # stays clean (#34)
  do.call(".Defunct", list(msg = msg))
}

#' @importMethodsFrom SpatialExperiment spatialData
.spatialData <- function(x, ...) {
  arglist <- list(...)
  if (!"subsetName" %in% names(arglist))
    return(callNextMethod(x, ...))
  .subsetSpatialData()
}

# Defunct without a deprecation release: it failed for every value, since
# SpatialExperiment's spatialData<- takes no data.frame, and the method
# took no DataFrame (#34)
`.subsetSpatialData<-` <- function(x, subsetName, value) {
  msg <- paste0(
    "subsetSpatialData<- is defunct, as spatialData<- is deprecated in ",
    "SpatialExperiment. Add each column to the subset's colData instead, ",
    "with colData(x, subsetName = \"name\")$column <- values.\n",
    "See help(\"Defunct\")"
  )
  # through do.call() so BiocCheck, which flags any .Defunct() call,
  # stays clean (#34)
  do.call(".Defunct", list(msg = msg))
}

#helpers

# Arguments in ... other than subsetName, unlink and dependents, to pass to
# a subset's internal object, whose methods may not accept them
.otherArgs <- function(...) {
  args <- list(...)
  if (is.null(names(args)))
    return(args)
  args[!names(args) %in% c("subsetName", "unlink", "dependents")]
}

# TRUE if value is one non-NA string, which a name used in if() must be
.isOneString <- function(value) {
  is.character(value) && length(value) == 1L && !is.na(value)
}

# Stops unless subsetName is one non-NA string, before it reaches an if()
# that would fail with a base R error naming no argument (#83)
.checkSubsetName <- function(subsetName) {
  if (!.isOneString(subsetName))
    stop("'subsetName' must be one subset name, a single character string.")
}

# The same for assay()'s i, which names an assay or a subset (#85)
.checkAssayI <- function(i) {
  if (!.isOneString(i))
    stop("'i' must be one name of an assay, a subset or a \"subset/assay\", ",
         "a single character string.")
}

#checks if is a subset
.isSubset <- function(x, subsetName) {
  # only the "ANY" reducedDimNames methods can get such an x (#82); that
  # comes first, as no subsetName would work on it
  if (!.hasSubsets(list(x)))
    stop("'x' is a ", class(x)[1], ", which has no subsets. Convert it ",
         "with ExperimentSubset() before using subsetName =.")
  .checkSubsetName(subsetName)
  if (!subsetName %in% subsetNames(x))
    stop(subsetName, " subset does not exist. 'subsetName' must be the ",
         "name of a subset.")
}

# Name of the subset that holds subsetName: the subset itself, or the
# subset storing an assay of that name. Stops if there is none.
.owningSubset <- function(x, subsetName) {
  .checkSubsetName(subsetName)
  if (subsetName %in% subsetNames(x))
    return(subsetName)
  ref <- .resolveAssay(x, subsetName)
  if (!is.null(ref) && ref$kind == "visible")
    return(ref$subset)
  .isSubset(x, subsetName)
}

#subsets accessor (ExperimentSubset)
.subsets <- function(x) x@subsets

#subsets setter (ExperimentSubset)
`.subsets<-` <- function(x, value) {
  x@subsets <- value
  return(x)
}

#subsetName accessor (AssaySubset)
.subsetName <- function(x) x@subsetName

#rowIndices accessor (AssaySubset)
.rowIndices <- function(x) x@rowIndices

#colIndices accessor (AssaySubset)
.colIndices <- function(x) x@colIndices

#parentAssay accessor (AssaySubset)
.parentAssay <- function(x) x@parentAssay

#internalAssay accessor (AssaySubset)
.internalAssay <- function(x) x@internalAssay

#internalAssay setter (AssaySubset)
`.internalAssay<-` <- function(x, value) {
  x@internalAssay <- value
  return(x)
}

# altExpName accessor (AssaySubset): the altExp whose features the rows of
# a subset made with createSubset(altExp =) index; NULL for other subsets,
# and for objects saved before the slot existed (ADR 0007)
.rootAltExp <- function(x) {
  if (!methods::.hasSlot(x, "altExpName"))
    return(NULL)
  x@altExpName
}

# ownsParent slot (AssaySubset), as recorded: TRUE when the subset stores,
# as its own assay, the data its parentAssay names, as that data is gone
# from where parentAssay points; NA when not recorded, as in objects saved
# before the slot existed (ADR 0008). Read .ownsParent() instead, except
# to copy the slot.
.ownsParentSlot <- function(x) {
  if (!methods::.hasSlot(x, "ownsParent"))
    return(NA)
  x@ownsParent
}

# Whether the rows of a subset made with createSubset(altExp =) are those
# of its own stored object, as its altExp is gone (AssaySubset, ADR 0011).
# FALSE for objects saved before the slot existed, when it couldn't be.
# Only .takeRows() sets it.
.ownsRows <- function(x) {
  if (!methods::.hasSlot(x, "ownsRows"))
    return(FALSE)
  x@ownsRows
}

# Whether subset name of x holds its own parent data (see
# .ownsParentSlot()): the recorded value, or where none is recorded, the
# value derived from its names, as before the slot existed. A subset that
# stores an assay named like its parent, which names no main assay or
# subset, was kept when that main assay was removed (#122). A stored assay
# has a "/" in its name only when kept, so then a subset of the name before
# it doesn't matter.
.ownsParent <- function(x, name) {
  subset <- .subsets(x)[[name]]
  recorded <- .ownsParentSlot(subset)
  if (!is.na(recorded))
    return(recorded)
  parent <- .parentAssay(subset)
  if (is.null(parent) || !is.null(.rootAltExp(subset))
      || !parent %in% assayNames(.internalAssay(subset)))
    return(FALSE)
  if (grepl("/", parent, fixed = TRUE))
    return(!parent %in% assayNames(x))
  !is.null(.missingParent(x, name, owned = FALSE))
}

# Whether subset name of x holds the main or altExp assay it was made from
# itself: it holds its own parent data (.ownsParent()), stored under all of
# its parentAssay. One that holds "P/assay" stores "assay", and is still
# made from subset P. Parent walks check this before looking the parent up
# by name, which another subset may have (ADR 0009).
.ownsMainParent <- function(x, name) {
  subset <- .subsets(x)[[name]]
  parent <- .parentAssay(subset)
  (!is.null(parent) && .ownsParent(x, name)
   && parent %in% assayNames(.internalAssay(subset)))
}

# The subset that subset name of x was made from, or NULL for the main
# object: one step of the parent walk
.containerOf <- function(x, name) {
  subset <- .subsets(x)[[name]]
  .parentSubsetName(x, .parentAssay(subset), .rootAltExp(subset),
                    .ownsMainParent(x, name))
}

# The name that a new subset would take the place of subset name's parent
# with, as the parent names no main assay or subset: "a" for "a", or for
# "a/b", which may be an assay of a subset a. NULL if the parent is found,
# or if the subset holds it itself (owned). A bare parent of a subset made
# from an altExp names the altExp's assay, never a subset.
.missingParent <- function(x, name, owned = .ownsMainParent(x, name)) {
  subset <- .subsets(x)[[name]]
  parent <- .parentAssay(subset)
  if (is.null(parent) || owned)
    return(NULL)
  parent <- unname(parent)
  parts <- .splitQualified(parent)
  fromAltExp <- !is.null(.rootAltExp(subset))
  if (if (fromAltExp) is.null(parts) else parent %in% assayNames(x))
    return(NULL)
  needed <- if (is.null(parts)) parent else parts[1]
  if (needed %in% subsetNames(x)) NULL else needed
}

# .missingParent() of every subset of x that has one, named by subset
.missingParents <- function(x) {
  missing <- lapply(subsetNames(x), function(name) .missingParent(x, name))
  names(missing) <- subsetNames(x)
  unlist(missing)
}

# Why subset name's .missingParent() can't be the name of a new subset,
# for messages: "'s' was made from ...", where object and new are how the
# message calls x and the new subset. An altExp may still have the assay.
.missingParentWhy <- function(x, name, object, new) {
  subset <- .subsets(x)[[name]]
  gone <- ""
  if (is.null(.rootAltExp(subset)))
    gone <- paste0(", which ", object, " no longer has")
  paste0("'", name, "' was made from '", .parentAssay(subset), "'", gone,
         ", and would be read as made from ", new, ".")
}

# subset with the slots named in ... replaced and every other slot kept, so
# a rebuilt subset can't lose one
.copySubset <- function(subset, ...) {
  slots <- list(subsetName = .subsetName(subset),
                rowIndices = .rowIndices(subset),
                colIndices = .colIndices(subset),
                parentAssay = .parentAssay(subset),
                internalAssay = .internalAssay(subset),
                altExpName = .rootAltExp(subset),
                ownsParent = .ownsParentSlot(subset),
                ownsRows = .ownsRows(subset))
  changes <- list(...)
  slots[names(changes)] <- changes
  do.call(AssaySubset, slots)
}

#checks for validity of subset parameters before creating one
.subsetParamsValidity <- function(x,
                                  subsetName,
                                  rows,
                                  cols,
                                  parentAssay) {
  if (!.isOneString(subsetName) || !nzchar(subsetName))
    stop("'subsetName' must be a single, non-empty character string.")

  if (subsetName %in% subsetNames(x))
    stop("'subsetName' must differ from the names of existing subsets; '",
         subsetName, "' is already a subset name.")

  if (grepl("/", subsetName, fixed = TRUE))
    stop("'subsetName' can't contain '/', which separates a subset from an ",
         "assay name.")

  if (subsetName %in% assayNames(x))
    stop("'subsetName' must differ from the names of existing assays; '",
         subsetName, "' is already an assay name.")

  missing <- .missingParents(x)
  if (subsetName %in% missing)
    stop("'subsetName' must differ from '", subsetName, "': subset ",
         .missingParentWhy(x, names(missing)[match(subsetName, missing)],
                           "'x'", "the new subset"))

  testForRows <- is.null(rows) || is.numeric(rows) || is.character(rows)
  if (!testForRows)
    stop("'rows' must be NULL, to include all rows, or a numeric or ",
         "character vector of the rows to include.")

  testForCols <- is.null(cols) || is.numeric(cols) || is.character(cols)
  if (!testForCols)
    stop("'cols' must be NULL, to include all columns, or a numeric or ",
         "character vector of the columns to include.")

  testForParentAssay <- is.null(parentAssay) ||
    (is.character(parentAssay) && length(parentAssay) == 1 &&
       !is.na(parentAssay))
  if (!testForParentAssay)
    stop("'parentAssay' must be NULL, to use the default assay, or a single ",
         "character string naming the assay or subset to make the subset ",
         "from.")

}

# Positions in parentAssay's rows or columns that select picks: all of them
# for NULL, or the numbers or names given, checked. dim is "row" or "col",
# and ref is .resolveAssay(x, parentAssay), or, for createSubset(altExp =),
# list(kind = "altExp", object =) with the altExp the subset starts from.
.selectIndices <- function(x, select, parentAssay, ref, dim) {
  arg <- paste0("'", dim, "s'")
  noun <- if (dim == "row") "row" else "column"
  extent <- .parentExtent(x, parentAssay, ref, dim, is.character(select))
  n <- extent$n
  if (n == 0)
    stop("Parent '", parentAssay, "' has no ", noun, "s, so a subset can't ",
         "be made from it.")
  if (is.character(select)) {
    if (is.null(extent$names))
      stop(arg, " are given as names, but the parent assay has no ", noun,
           " names.")
    indices <- match(select, extent$names)
  } else if (is.null(select)) {
    indices <- seq_len(n)
  } else {
    indices <- select
  }

  outside <- any(indices > n)
  if (is.na(outside) || outside || length(indices) > n)
    stop("Selected ", noun, "s not available in the specified assay.")
  if (length(indices) == 0)
    stop(arg, " must select at least one ", noun, ".")
  if (any(indices < 1) || any(indices != round(indices)))
    stop(arg, " must be positive whole numbers or ", noun, " names.")
  if (anyDuplicated(indices))
    stop(arg, " must not contain duplicates.")
  indices
}

# The number of rows or columns of parentAssay, and their names if
# needNames, without building the assay: a main assay has the main
# object's, a subset or "subset/assay" the subset's, from its internal
# object, and an altExp its own. dim and ref as for .selectIndices().
.parentExtent <- function(x, parentAssay, ref, dim, needNames) {
  holder <- x
  if (ref$kind == "altExp")
    holder <- ref$object
  else if (ref$kind != "main")
    holder <- .internalAssay(.subsets(x)[[ref$subset]])
  dimNames <- if (dim == "row") rownames else colnames
  n <- if (dim == "row") nrow(holder) else ncol(holder)
  names <- NULL
  if (needNames) {
    names <- dimNames(holder)
    # the assays stored in x keep their names after rownames(x) <- NULL,
    # and a subset without names of its own shows them
    if (is.null(names) && ref$kind %in% c("subset", "visible"))
      names <- dimNames(assay(x, parentAssay))
  }
  list(n = n, names = names)
}
