# What happens to the subsets made from what goes away: a main assay, an
# assay of a subset or of an altExp, an altExp, or a subset (#122). Every
# path that can remove one takes dependents: "error" stops, "keep" makes
# each such subset store its own copy of what it saw, and "remove" removes
# them and those made from them.

.dependentsValues <- c("error", "keep", "remove")

# Stops unless dependents is one of .dependentsValues
.checkDependents <- function(dependents) {
  if (!.isOneString(dependents) || !dependents %in% .dependentsValues) {
    quoted <- sprintf("\"%s\"", .dependentsValues)
    stop("'dependents' must be ", quoted[1], ", ", quoted[2], " or ",
         quoted[3], ".")
  }
  invisible(dependents)
}

# The dependents argument in arglist, the arguments in ... of a setter,
# checked; "error" if not given
.dependentsArg <- function(arglist) {
  if (!"dependents" %in% names(arglist))
    return("error")
  .checkDependents(arglist[["dependents"]])
}

# assays<- on the main object, and so assay(x, i) <- NULL, which calls it:
# the subsets made from a removed assay follow dependents. A rename, such
# as from assayNames<-, which also calls it, isn't a removal: the subsets
# made from a renamed assay follow it (#126). Parents are qualified first,
# so a bare stored-assay parent can't be taken by a main assay renamed to
# its name.
`.assays<-` <- function(x, withDimnames = TRUE, ..., value) {
  dependents <- .dependentsArg(list(...))
  x <- .qualifyParents(x)
  out <- callNextMethod(x, withDimnames = withDimnames, ..., value = value)
  taken <- intersect(setdiff(assayNames(out), assayNames(x)), subsetNames(x))
  if (length(taken) > 0)
    stop("Assay names must differ from subset names; '", taken[1],
         "' is a subset.")
  if (!identical(assayNames(x), assayNames(out)) && .renamedOnly(x, out))
    return(.followAssayRenames(x, out))
  .checkMainAssayNames(x, out)
  if (all(assayNames(x) %in% assayNames(out)))
    return(out)
  .resolveDependents(x, out, dependents)
}

# after, before with its main assays renamed, with the parents of the
# subsets made from a renamed assay following it: a bare parent, and
# "P/assay" where P sees that assay linked from the main object. A subset
# that stores its own assay of that name, as dependents = "keep" leaves
# it (#122), keeps reading it and its recorded parent, and now holds its
# own parent data (ADR 0008); one made from subset P records "P/assay",
# where it found its primary assay before (#145), while one without its
# own copy keeps P and follows through it. Subsets made from an altExp
# don't see the main assays. A subset that would see an assay of its own,
# or of a subset above it, in place of a renamed linked one is an error.
.followAssayRenames <- function(before, after) {
  newNames <- assayNames(after)
  if (subsetCount(before) > 0
      && (anyNA(newNames) || !all(nzchar(newNames))
          || anyDuplicated(newNames) > 0))
    stop("Main assays that subsets were made from need names that are ",
         "unique, not empty and not NA.")
  .checkMainAssayNames(before, after)
  renamed <- .renamed(assayNames(before), newNames)
  if (length(renamed) == 0)
    return(after)
  # recorded once every parent is renamed, so chains read in after resolve
  holding <- character(0)
  for (name in subsetNames(before)) {
    if (!is.null(.rowRoot(before, name)))
      next
    owners <- .assayOwners(before, name)
    subset <- .subsets(before)[[name]]
    parent <- .parentAssay(subset)
    linked <- names(renamed)[owners[names(renamed)] %in% ""]
    # a primary assay without a name, of a subset made from it or from a
    # subset made from it, isn't among the assays the subset sees (#134),
    # but is linked like them (#137)
    primary <- .primaryAssayName(before, name)
    if (.isUnnamed(primary) && primary %in% names(renamed))
      linked <- c(linked, primary)
    hidden <- intersect(renamed[match(linked, names(renamed))],
                        names(owners)[owners != ""])
    if (length(hidden) > 0)
      stop("Subset '", owners[[hidden[1]]], "' already stores an assay ",
           "called '", hidden[1], "'. Rename it first.")
    if (is.null(parent))
      next
    container <- .parentSubset(before, name)
    # made from subset P, it found its primary assay through P: if it
    # stores its own copy of a renamed one that P sees linked, it records
    # "P/assay" and holds its own parent data (#145); otherwise it follows
    # the rename through P
    if (isTRUE(parent == container)) {
      if (!.isUnnamed(primary) && primary %in% names(renamed)
          && .assayOwners(before, parent)[primary] %in% ""
          && (.ownsParent(before, name) || owners[primary] %in% name)) {
        .subsets(after)[[name]] <- .copySubset(
          subset, parentAssay = paste0(parent, "/", primary)
        )
        holding[name] <- primary
      }
      next
    }
    assayName <- .assayPart(parent, container)
    if (!assayName %in% names(renamed))
      next
    # P stores its own, which isn't renamed
    if (!is.null(container)
        && !identical(.assayOwners(before, container)[[assayName]], ""))
      next
    if (.ownsParent(before, name) || owners[assayName] %in% name) {
      holding[name] <- assayName
      next
    }
    # matched by position, as [[ never finds "" or NA; of several such
    # names, the first is the assay a version that recorded the first
    # assay's name as the default parent meant (#137)
    newName <- renamed[[match(assayName, names(renamed))]]
    parent <- if (is.null(container)) newName else
      paste0(container, "/", newName)
    .subsets(after)[[name]] <- .copySubset(subset, parentAssay = parent)
  }
  for (name in names(holding))
    after <- .recordOwnsParent(after, name, holding[[name]])
  after
}

# TRUE if new has the assays of old, the same objects in the same order,
# under other names
.renamedOnly <- function(old, new) {
  a <- as.list(assays(old, withDimnames = FALSE))
  b <- as.list(assays(new, withDimnames = FALSE))
  length(a) == length(b) && all(mapply(identical, a, b))
}

# after, a change of before, with what dependents says done to the subsets
# that lost what they were made from (.lostParents()): an error naming the
# topmost of them, each keeping its own copy, or the topmost removed with
# those below them. Those that stored their own copy already now hold
# their own parent data, whatever dependents is, unless a subset up their
# chain keeps a copy (ADR 0008).
.resolveDependents <- function(before, after, dependents = "error") {
  .checkDependents(dependents)
  if (subsetCount(after) == 0)
    return(after)
  parents <- .lostParents(before, after)
  lost <- parents$lost
  if (length(lost) > 0) {
    top <- lost[.topSubsets(before, names(lost))]
    if (dependents == "error")
      .stopLost(top)
    if (dependents == "remove")
      after <- .removeLost(after, top, before)
    else
      after <- .keepLost(before, after, lost)
  }
  # once kept, as a subset up the chain may now store its own copy
  for (name in intersect(parents$held, subsetNames(after)))
    after <- .recordOwnsParent(after, name, .primaryAssayName(before, name),
                               .parentSubset(before, name))
  after
}

# x with subset name, which stores its own copy of its primary assay
# primary, recorded as holding its own parent data (ADR 0008), unless
# what its parentAssay points to still has that assay. The only setter of
# ownsParent: every path that can make it true calls this. Its chain is
# read with the slot set, as its bare parent may name a main assay that
# is gone. container is the subset it is made from, if any: a parentAssay
# that is that subset's name is recorded as "container/primary", so a
# bare parent of a subset that holds its own data never names a subset
# (ADR 0009). It stays as it is, not recorded, if that would name a main
# assay instead.
.recordOwnsParent <- function(x, name, primary, container = NULL) {
  subset <- .subsets(x)[[name]]
  parent <- .parentAssay(subset)
  if (isTRUE(parent == container)) {
    parent <- paste0(container, "/", primary)
    if (parent %in% assayNames(x))
      return(x)
  }
  marked <- x
  .subsets(marked)[[name]] <- .copySubset(subset, parentAssay = parent,
                                          ownsParent = TRUE)
  if (is.null(.linkedHolder(marked, name, primary)))
    return(marked)
  x
}

# The subsets of both before and after that, in after, no longer see what
# they were made from: the altExp they were made from with
# createSubset(altExp =), or their primary assay, where it was stored in
# before. A subset that stored the assay itself hasn't lost it: it wasn't
# made from its own copy. A list of lost and held. lost is a list named
# by subset of list(kind, assay, what): kind is "altExp" or "assay",
# assay the name of the lost assay, and what names what was lost, for
# messages. held names the subsets that stored the assay themselves, not
# yet recorded as holding their own parent data, whose linked one is
# gone from where it was stored: candidates for .recordOwnsParent().
# Chains are read in before: in after, a bare parentAssay naming a
# removed main assay could resolve to a subset that stores an assay of
# that name.
.lostParents <- function(before, after) {
  lost <- list()
  held <- character(0)
  for (name in intersect(subsetNames(after), subsetNames(before))) {
    chain <- .subsetChain(before, name)
    oldRoot <- .rowRoot(before, name)
    root <- .renamedRoot(after, oldRoot)
    if (!is.null(root) && !root$own
        && is.null(.rootShape(after, root$container, root$altExp))) {
      lost[[name]] <- list(kind = "altExp", assay = NULL,
                           what = paste0("altExp '", root$altExp, "'"))
      next
    }
    primary <- .primaryAssayName(before, name)
    owners <- .assayOwners(before, name, oldRoot, chain)
    if (!primary %in% names(owners))
      next
    owner <- owners[[primary]]
    if (owner == name) {
      linked <- .linkedHolder(before, name, primary, chain, oldRoot)
      altExp <- if (!is.null(linked) && linked$root) root$altExp
      if (!.ownsParent(before, name) && !is.null(linked)
          && !primary %in% .heldAssays(after, linked$holder, altExp))
        held <- c(held, name)
      next
    }
    holder <- owner
    altExp <- NULL
    if (owner == "") {
      holder <- .rootAssayHolders(before, oldRoot)[[primary]]
      altExp <- root$altExp
    }
    if (primary %in% .heldAssays(after, holder, altExp))
      next
    lost[[name]] <- list(kind = "assay", assay = primary,
                         what = .assayWords(primary, holder, owner,
                                            oldRoot$altExp))
  }
  list(lost = lost, held = held)
}

# Where subset name of x sees its primary assay primary linked from, or
# would if it didn't store its own: list(holder, root), where holder is
# "" for the main object or a subset name, and root is TRUE when that is
# where the root of its rows (from .rowRoot()) stores it, an altExp's
# part if it has one. NULL if nothing up its chain has it. chain and root
# are .subsetChain(x, name) and .rowRoot(x, name).
.linkedHolder <- function(x, name, primary, chain = .subsetChain(x, name),
                          root = .rowRoot(x, name)) {
  fromRoot <- if (is.null(root)) length(chain) == 1 else root$start == name
  if (!fromRoot) {
    owners <- .assayOwners(x, chain[length(chain) - 1])
    if (!primary %in% names(owners))
      return(NULL)
    if (owners[[primary]] != "")
      return(list(holder = owners[[primary]], root = FALSE))
  }
  holders <- .rootAssayHolders(x, root)
  if (!primary %in% names(holders))
    return(NULL)
  list(holder = holders[[primary]], root = TRUE)
}

# Names of the assays that holder ("" for the main object, or a subset)
# stores in x: its own, or with altExp those of its altExp of that name
.heldAssays <- function(x, holder, altExp = NULL) {
  object <- if (holder == "") x else .internalAssay(.subsets(x)[[holder]])
  if (is.null(altExp))
    return(assayNames(object))
  if (!altExp %in% .storedAltExpNames(object))
    return(character(0))
  assayNames(.storedAltExp(object, altExp))
}

# The row root of a subset in before (from .rowRoot()), with the name its
# altExp has in after, which may have renamed it, and whether it owns its
# rows there; NULL for NULL
.renamedRoot <- function(after, root) {
  if (is.null(root))
    return(NULL)
  start <- .subsets(after)[[root$start]]
  root$altExp <- .rootAltExp(start)
  root$own <- .ownsRows(start)
  root
}

# How a message names a lost assay: stored in holder, where owner is ""
# when it was linked from the root of the rows, and altExp the name of
# the altExp the rows come from, if any
.assayWords <- function(assayName, holder, owner, altExp) {
  if (owner != "")
    return(paste0("assay '", assayName, "' of subset '", holder, "'"))
  if (!is.null(altExp))
    assayName <- paste0(altExp, "/", assayName)
  words <- paste0("assay '", assayName, "'")
  if (holder != "")
    words <- paste0(words, " of subset '", holder, "'")
  words
}

# The names in names that no subset up their chain in x is also in
.topSubsets <- function(x, names) {
  Filter(function(name) {
    chain <- .subsetChain(x, name)
    !any(chain[-length(chain)] %in% names)
  }, names)
}

# "subset 'a'" or "subsets 'a' and 'b'"
.subsetWords <- function(names) {
  paste0(if (length(names) == 1) "subset " else "subsets ",
         .andList(sprintf("'%s'", names)))
}

# The end of the error for dependents = "error", for n subsets
.dependentsHint <- function(n) {
  it <- if (n == 1) c("it", "its") else c("them", "their")
  paste0(" Use dependents = \"keep\" to keep ", it[1], ", with ", it[2],
         " own copy of that data, or dependents = \"remove\" to remove ",
         it[1], " and the subsets made from ", it[1], ".")
}

# Stops, naming each subset in lost (from .lostParents()) and what it was
# made from
.stopLost <- function(lost) {
  whats <- vapply(lost, `[[`, character(1), "what")
  sentences <- vapply(unique(whats), function(what) {
    subsets <- names(lost)[whats == what]
    kind <- lost[[subsets[1]]]$kind
    if (kind != "altExp")
      what <- paste0(toupper(substr(what, 1, 1)), substring(what, 2))
    paste0(what, " is the parent", if (kind == "assay") " assay", " of ",
           .subsetWords(subsets), ".")
  }, character(1))
  stop(paste(sentences, collapse = " "), .dependentsHint(length(lost)))
}

# x without the subsets in lost (from .lostParents()) and those below them
# in chains (the object their chains are read in), with a warning for each
# thing lost that names them, except those in named, which are being
# removed anyway
.removeLost <- function(x, lost, chains = x, named = character(0)) {
  whats <- vapply(lost, `[[`, character(1), "what")
  for (what in unique(whats)) {
    top <- names(lost)[whats == what]
    gone <- c(top, unlist(lapply(top, function(name) {
      .subsetsBelow(chains, name)
    })))
    gone <- subsetNames(x)[subsetNames(x) %in% setdiff(gone, named)]
    x <- .withoutSubsets(x, gone)
    warning("Removed ", .subsetWords(gone), ": the ", what,
            if (length(gone) == 1) " it was" else " they were",
            " made from was removed.", call. = FALSE)
  }
  x
}

# x without the subsets in names
.withoutSubsets <- function(x, names) {
  .subsets(x) <- .subsets(x)[!subsetNames(x) %in% names]
  x
}

# after, with each subset in lost (from .lostParents()) storing as its own
# what it saw of its lost assay in before, or all it saw of its lost
# altExp, whose rows it then owns (.takeRows()), and so holding its own
# parent data (ADR 0008), with a message; parents first, by their chains
# in before, so one that sees its parent's copy needs none.
.keepLost <- function(before, after, lost) {
  chains <- lapply(names(lost), function(name) .subsetChain(before, name))
  names(chains) <- names(lost)
  kept <- character(0)
  for (name in names(lost)[order(lengths(chains))]) {
    chain <- chains[[name]]
    root <- .renamedRoot(after, .rowRoot(before, name))
    if (lost[[name]]$kind == "altExp") {
      # the subsets below the one made from the altExp read through it
      if (root$start != name)
        next
      taken <- .takeRows(before, after, name, .parentSubset(before, name))
      after <- taken$x
      .sayStored(name, "assay", taken$assays)
      .sayStored(name, "rowData column", taken$columns)
      next
    }
    assayName <- lost[[name]]$assay
    if (any(chain[-length(chain)] %in% kept)
        && assayName %in% names(.assayOwners(after, name, root, chain)))
      next
    after <- .storeOwnAssay(after, name, assayName,
                            .subsetAssayView(before, name, assayName,
                                             withDimnames = FALSE))
    after <- .recordOwnsParent(after, name, assayName,
                               .parentSubset(before, name))
    .sayStored(name, "assay", assayName)
    kept <- c(kept, name)
  }
  after
}

# Says that subset name now stores stored, the names of things of the kind
# that what says, such as "assay"; nothing if there are none
.sayStored <- function(name, what, stored) {
  if (length(stored) == 0)
    return(invisible(NULL))
  message("Subset '", name, "' now stores its own ", what,
          if (length(stored) > 1) "s", " ",
          .andList(sprintf("'%s'", stored)), ".")
}

# after, with subset name, made with createSubset(altExp =) or from such a
# subset, owning its rows (ADR 0011): it stores all that it saw in before
# of the assays, rowData and row ranges that come with them, and no longer
# needs the altExp. The only setter of ownsRows. It then holds its own
# parent data (ADR 0008), if it saw that; container is the subset it is
# made from in after, if any. A list of that x and the names of the assays
# and the rowData columns that it didn't store before.
#' @importMethodsFrom SummarizedExperiment rowRanges rowRanges<-
.takeRows <- function(before, after, name, container) {
  subset <- .subsets(after)[[name]]
  internal <- .internalAssay(subset)
  rowData <- .subsetData(before, name, "rowData")
  owners <- .assayOwners(before, name)
  columns <- setdiff(colnames(rowData), colnames(rowData(internal)))
  # what it stored of the altExp when it was made can be out of date
  frame <- .subsetFrame(before, name, internal, .rowRoot(before, name))
  if (methods::is(internal, "RangedSummarizedExperiment")) {
    ranges <- rowRanges(frame)
    names(ranges) <- rownames(internal)
    rowRanges(internal) <- ranges
  }
  if (methods::is(internal, "SingleCellExperiment"))
    SingleCellExperiment::mainExpName(internal) <-
      SingleCellExperiment::mainExpName(frame)
  if (methods::is(internal, "TreeSummarizedExperiment"))
    TreeSummarizedExperiment::referenceSeq(internal) <-
      TreeSummarizedExperiment::referenceSeq(frame)
  views <- lapply(names(owners), function(assayName) {
    .subsetAssayView(before, name, assayName, withDimnames = FALSE)
  })
  names(views) <- names(owners)
  assays(internal, withDimnames = FALSE) <- S4Vectors::SimpleList(views)
  .subsets(after)[[name]] <- .copySubset(
    subset, internalAssay = internal, ownsRows = TRUE,
    rowIndices = seq_len(nrow(internal))
  )
  # replacing the ranges dropped the rowData
  after <- .storeColumns(after, name, "rowData", rowData)
  primary <- .primaryAssayName(before, name)
  if (primary %in% names(owners))
    after <- .recordOwnsParent(after, name, primary, container)
  list(x = after, assays = names(owners)[owners != name], columns = columns)
}

# x with value stored as subset name's own assay assayName
.storeOwnAssay <- function(x, name, assayName, value) {
  internal <- .internalAssay(.subsets(x)[[name]])
  assay(internal, assayName, withDimnames = FALSE) <- value
  .internalAssay(.subsets(x)[[name]]) <- internal
  x
}

# removeSubset(): x without the subsets in subsetName, with dependents
# saying what happens to the subsets made from them
.removeSubset <- function(x, subsetName, dependents = "error") {
  .checkDependents(dependents)
  if (!is.character(subsetName) || length(subsetName) == 0
      || anyNA(subsetName))
    stop("'subsetName' must be one or more subset names.")
  for (name in subsetName)
    .isSubset(x, name)
  x <- .qualifyParents(x)
  named <- unique(subsetName)
  below <- unique(unlist(lapply(named, function(name) {
    .subsetsBelow(x, name)
  })))
  # the subsets made directly from a removed one that stay
  children <- setdiff(below, named)
  children <- children[vapply(children, function(name) {
    .parentSubset(x, name) %in% named
  }, logical(1))]
  if (length(children) == 0)
    return(.withoutSubsets(x, named))
  if (dependents == "keep")
    return(.deferConditions(.removeKeeping(x, named)))
  lost <- lapply(children, function(name) {
    list(kind = "subset", assay = NULL,
         what = paste0("subset '", .parentSubset(x, name), "'"))
  })
  names(lost) <- children
  if (dependents == "error")
    .stopLost(lost)
  lost <- lost[.topSubsets(x, children)]
  .withoutSubsets(.removeLost(x, lost, named = named), named)
}

# The subset subsetName was made from, or NULL for the main object
.parentSubset <- function(x, subsetName) {
  chain <- .subsetChain(x, subsetName)
  if (length(chain) == 1)
    return(NULL)
  chain[length(chain) - 1]
}

# x without the subsets in named, each removed in turn from the top down,
# after the subsets made directly from it are made from its parent instead
# (.reRoot()) and store what they saw from it (.keepSeenAssays(),
# .keepSeen()), or all they saw of the altExp their rows come from, if
# they can't be linked to it any more (.mustTakeRows(), #127). Subsets that
# are removed later say nothing about what they stored.
.removeKeeping <- function(x, named) {
  depth <- vapply(named, function(name) length(.subsetChain(x, name)),
                  integer(1))
  for (removed in named[order(depth)]) {
    children <- Filter(function(name) {
      identical(.parentSubset(x, name), removed)
    }, subsetNames(x))
    before <- x
    up <- .parentSubset(before, removed)
    stored <- list()
    # each child holds what its new parent names before the next is
    # changed, so no parent walk can take a bare one for a subset's name
    for (child in children) {
      x <- .reRoot(before, x, child, removed)
      seen <- if (.mustTakeRows(before, child, removed))
        .takeRows(before, x, child, up)
      else
        .keepSeenAssays(before, x, child, removed)
      x <- seen$x
      stored[[child]] <- seen
      .checkReRooted(.withoutSubsets(x, removed), child, up)
    }
    x <- .withoutSubsets(x, removed)
    for (child in children)
      x <- .keepSeen(before, x, child, removed, stored[[child]],
                     quiet = child %in% named)
  }
  x
}

# x with subset child, made directly from subset removed, made from
# removed's parent instead: its indices composed through removed's, and
# its parentAssay naming its primary assay one level up. A child made
# with createSubset(altExp =) from removed's view of an altExp keeps its
# rows; one below a subset made with createSubset(altExp =) that is
# removed becomes one.
.reRoot <- function(before, x, child, removed) {
  subset <- .subsets(x)[[child]]
  parent <- .subsets(x)[[removed]]
  up <- .parentSubset(before, removed)
  cols <- .colIndices(parent)[.colIndices(subset)]
  rows <- .rowIndices(parent)[.rowIndices(subset)]
  altExp <- .rootAltExp(subset)
  if (!is.null(altExp)) {
    # its rows are positions in that altExp's features
    rows <- .rowIndices(subset)
  } else {
    altExp <- .rootAltExp(parent)
  }
  primary <- .primaryAssayName(before, child)
  parentAssay <- if (is.null(up)) primary else paste0(up, "/", primary)
  # made from what removed was made from, linked: made from that too
  if (is.null(.rootAltExp(subset))
      && .madeFromLinked(before, removed, primary))
    parentAssay <- .parentAssay(parent)
  .subsets(x)[[child]] <- .copySubset(subset, rowIndices = rows,
                                      colIndices = cols,
                                      parentAssay = parentAssay,
                                      altExpName = altExp)
  x
}

# Stops unless subset child of x, re-rooted (.reRoot()), is made from
# subset up, or from the main object if that is NULL. It isn't when it
# can't hold what its new parent names, as that data was gone already or is
# still in an altExp, and a subset has that name (#150, ADR 0009); or when
# a main assay is called "up/assay", like its new parent.
.checkReRooted <- function(x, child, up) {
  container <- .containerOf(x, child)
  if (identical(container, up))
    return(invisible(NULL))
  if (is.null(container))
    stop("Subset '", child, "' can't be kept: it would be made from '",
         .parentAssay(.subsets(x)[[child]]), "', which is a main assay. ",
         "Rename that assay first, or use dependents = \"remove\".")
  stop("Subset '", child, "' can't be kept: it would be made from '",
       container, "', which is a subset. Remove subset '", container,
       "' first, or use dependents = \"remove\".")
}

# TRUE if primary is the primary assay of subset removed, which it sees
# linked rather than stores itself, or no longer sees at all, as it was
# made from an assay that was gone already: once that is back, it sees it
# linked again
.madeFromLinked <- function(x, removed, primary) {
  if (is.null(.parentAssay(.subsets(x)[[removed]]))
      || !identical(.primaryAssayName(x, removed), primary))
    return(FALSE)
  owners <- .assayOwners(x, removed)
  if (!primary %in% names(owners))
    return(TRUE)
  owner <- owners[[primary]]
  if (owner == "")
    owner <- .rootAssayHolders(x, .rowRoot(x, removed))[[primary]]
  owner != removed
}

# TRUE if subset child, made directly from subset removed of x, must own
# its rows once removed is gone: they are positions in removed's view of an
# altExp, which removed's parent doesn't see, or sees with other rows or
# another class; or in rows that removed owns
.mustTakeRows <- function(x, child, removed) {
  subset <- .subsets(x)[[child]]
  altExp <- .rootAltExp(subset)
  if (is.null(altExp))
    return(.ownsRows(.subsets(x)[[removed]]))
  if (.ownsRows(subset))
    return(FALSE)
  new <- .rootShape(x, .parentSubset(x, removed), altExp)
  is.null(new) || !.sameAltExpShape(.rootShape(x, removed, altExp), new)
}

# x with subset child, re-rooted from subset removed (.reRoot()), storing
# as its own the assays it saw in before from removed's own storage: a
# list of that x and assays, their names. If its primary assay was
# removed's, or it stored its own copy of one that it would otherwise see
# from removed, it now holds its own parent data, unless its new parent
# has that assay (ADR 0008).
.keepSeenAssays <- function(before, x, child, removed) {
  stored <- character(0)
  owners <- .assayOwners(before, child)
  root <- .rowRoot(before, child)
  rootHolders <- .rootAssayHolders(before, root)
  for (name in names(owners)) {
    owner <- owners[[name]]
    from <- if (owner == "") rootHolders[[name]] else owner
    if (from != removed)
      next
    x <- .storeOwnAssay(x, child, name,
                        .subsetAssayView(before, child, name,
                                         withDimnames = FALSE))
    stored <- c(stored, name)
  }
  if (.keepsParentFrom(before, child, removed, owners, stored, root))
    x <- .recordOwnsParent(x, child, .primaryAssayName(before, child),
                           .parentSubset(before, removed))
  list(x = x, assays = stored)
}

# x with subset child, which now stores the assays and rowData columns
# named in stored (.keepSeenAssays(), .takeRows()), also storing as its own
# the altExps, rowData and colData columns, spatial coordinates and trees
# it saw in before from subset removed, with a message for all of them
# unless quiet
.keepSeen <- function(before, x, child, removed, stored, quiet = FALSE) {
  say <- if (quiet) function(...) invisible(NULL) else message
  sayStored <- if (quiet) say else .sayStored
  altExps <- .keepSeenAltExps(before, x, child, removed)
  x <- altExps$x
  sayStored(child, "assay", c(stored$assays, altExps$stored))
  for (altExp in names(altExps$unnamed)) {
    n <- altExps$unnamed[[altExp]]
    say("Subset '", child, "' now stores its own ",
        if (n == 1) "unnamed assay" else paste(n, "unnamed assays"),
        " of altExp '", altExp, "'.")
  }
  for (what in c("rowData", "colData")) {
    columns <- .keepSeenColumns(before, x, child, removed, what)
    x <- columns$x
    sayStored(child, paste(what, "column"),
              c(if (what == "rowData") stored$columns, columns$stored))
  }
  if (identical(.spatialCoordsOwner(before, child), removed)) {
    coords <- .subsetSpatialCoords(before, child)
    rownames(coords) <- NULL
    .subsetSpatialCoords(x, child) <- coords
    say("Subset '", child, "' now stores its own spatialCoords.")
  }
  for (dim in c("row", "col")) {
    if (dim == "row" && !is.null(.rowRoot(before, child)))
      next
    if (identical(.treeOwner(before, child, dim), removed)) {
      .subsetTree(x, child, dim) <- .subsetTree(before, child, dim)
      say("Subset '", child, "' now stores its own ", .treeDim(dim)$name,
          ".")
    }
  }
  x
}

# x with subset child storing as its own the rowData or colData (what)
# columns it saw in before from subset removed, except those it still sees
# with the same values: a list of that x and stored, their names
.keepSeenColumns <- function(before, x, child, removed, what) {
  owners <- .columnOwners(before, child, what)
  seen <- unique(names(owners)[owners == removed])
  if (length(seen) == 0)
    return(list(x = x, stored = character(0)))
  old <- .subsetData(before, child, what)
  now <- .subsetData(x, child, what)
  same <- vapply(seen, function(name) {
    .sameFrame(old[, colnames(old) == name, drop = FALSE],
               now[, colnames(now) == name, drop = FALSE])
  }, logical(1))
  stored <- seen[!same]
  if (length(stored) > 0) {
    own <- .columnKind(what)$get(.internalAssay(.subsets(x)[[child]]))
    kept <- old[, colnames(old) %in% stored, drop = FALSE]
    x <- .storeColumns(x, child, what, cbind(kept, own))
  }
  list(x = x, stored = stored)
}

# TRUE if subset child, made from subset removed, may hold its own parent
# data once removed is gone (ADR 0008), a candidate for
# .recordOwnsParent(): its primary assay is among stored, the assays
# .keepSeenAssays() made it store, or it stored its own copy of one it
# would otherwise see from removed. owners and root are
# .assayOwners(before, child) and .rowRoot(before, child).
.keepsParentFrom <- function(before, child, removed, owners, stored, root) {
  primary <- .primaryAssayName(before, child)
  if (primary %in% stored)
    return(TRUE)
  primary %in% names(owners) && owners[[primary]] == child &&
    identical(.linkedHolder(before, child, primary, root = root)$holder,
              removed)
}

# x with subset child storing what it saw in before of the altExps that
# removed stored, so it sees them as before: a list of that x, stored,
# the names of the altExp assays it now stores, as "altExp/assay", and
# unnamed, the number of assays without names it now stores, by altExp
.keepSeenAltExps <- function(before, x, child, removed) {
  unchanged <- list(x = x, stored = character(0), unnamed = integer(0))
  if (!.holdsSce(before, child))
    return(unchanged)
  visible <- .altExpHolders(before, child)
  seen <- vapply(visible$holders, function(holders) removed %in% holders,
                 logical(1))
  if (!any(seen))
    return(unchanged)
  ownBefore <- .ownAltExpAssays(x, child)
  views <- SingleCellExperiment::altExps(.withSubsetAltExps(before, child),
                                         withDimnames = FALSE)
  # stored without carrying anything along: the child sees what it saw,
  # and so do the subsets below it, while x, without the removed subset,
  # doesn't yet show them that
  x <- .applyAltExps(x, child, .planAltExps(x, child, views, kept = TRUE))
  ownAfter <- .ownAltExpAssays(x, child)
  unnamedBefore <- ownBefore$unnamed[names(ownAfter$unnamed)]
  unnamedBefore[is.na(unnamedBefore)] <- 0L
  unnamed <- ownAfter$unnamed - unnamedBefore
  list(x = x, stored = setdiff(ownAfter$named, ownBefore$named),
       unnamed = unnamed[unnamed > 0])
}

# The assays of the altExps that subset name stores itself: named, those
# with a name, as "altExp/assay", and unnamed, the number of those
# without one, by altExp
.ownAltExpAssays <- function(x, name) {
  internal <- .internalAssay(.subsets(x)[[name]])
  named <- character(0)
  unnamed <- integer(0)
  for (altExp in .storedAltExpNames(internal)) {
    stored <- .storedAltExp(internal, altExp)
    without <- .unnamedAt(stored)
    own <- assayNames(stored)[!without]
    if (length(own) > 0)
      named <- c(named, paste0(altExp, "/", own))
    unnamed[altExp] <- sum(without)
  }
  list(named = named, unnamed = unnamed)
}

# The value of expr, with the messages and warnings it signals held back
# until it returns and then signalled again, in order, so that nothing is
# said about a change that then stops
.deferConditions <- function(expr) {
  held <- new.env()
  held$conditions <- list()
  hold <- function(condition, restart) {
    held$conditions <- c(held$conditions, list(condition))
    invokeRestart(restart)
  }
  value <- withCallingHandlers(
    expr,
    message = function(m) hold(m, "muffleMessage"),
    warning = function(w) hold(w, "muffleWarning")
  )
  for (condition in held$conditions) {
    if (inherits(condition, "warning"))
      warning(conditionMessage(condition), call. = FALSE)
    else
      message(conditionMessage(condition), appendLF = FALSE)
  }
  value
}
