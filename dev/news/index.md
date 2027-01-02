# Changelog

## ExperimentSubset 1.25.11 (2027-01-01)

- `altExp(x) <- value` without the name of the altExp, which sets the
  first one, no longer gives wrong values in subsets made from it with
  `createSubset(altExp =)` when `value` has other rows, such as fewer,
  new or reordered ones. Before, the rows of these subsets were matched
  to the new ones twice, with no error or warning: after
  `altExp(x) <- altExp(x)[4:1, ]`, `assay(x, "s")` showed the values of
  the fourth feature under the name of the first, and with fewer rows it
  could lose features that remained. **Results change** for such
  subsets, which now keep their features and values, as they did with
  the name given, as in `altExp(x, "ADT") <- value`. This affected the
  devel versions 1.23.55 to 1.25.10, but not the release 1.24.0, which
  has no `createSubset(altExp =)`. Subsets in an object changed this way
  with one of them stay wrong: create them again
  ([\#166](https://github.com/campbio/ExperimentSubset/issues/166))
- `altExp(x, dependents = "keep") <- NULL` and
  `altExp(x, dependents = "remove") <- NULL` without the name of the
  altExp now work, and so does a new value without an assay that subsets
  were made from. Before, `dependents` was ignored, and they stopped
  with an error that asked for it, such as “altExp ‘ADT’ is the parent
  of subset ‘s’. Use dependents =”keep” to keep it, …“. These were
  errors before, so no results change
  ([\#162](https://github.com/campbio/ExperimentSubset/issues/162))

## ExperimentSubset 1.25.10 (2027-01-01)

- `dependents = "keep"` now works when an altExp that subsets were made
  from is removed, as in
  `altExp(x, "ADT", dependents = "keep") <- NULL`. Before, it stopped
  with “dependents =”keep” isn’t supported yet when an altExp is
  removed”. Each subset made from that altExp with
  `createSubset(altExp =)` stores its own copy of the assays, rowData
  and row ranges it saw, with a message such as “Subset ‘antibodies’ now
  stores its own assays ‘counts’ and ‘clr’.”, and subsets made from it
  read them there. All of them see what they saw before, and their
  colData stays linked. An altExp of the same name added later isn’t
  linked to them. The default error now offers `"keep"` too
  ([\#127](https://github.com/campbio/ExperimentSubset/issues/127), ADR
  0011)

- `removeSubset(dependents = "keep")` no longer stops with “Subset
  ‘antibodies’ can’t be kept: altExp ‘ADT’ of subset ‘clean’ has other
  rows than that of its parent.” Such a subset now stores its own copy
  of what it saw of that altExp, also when the parent has no such
  altExp, or one of another class
  ([\#127](https://github.com/campbio/ExperimentSubset/issues/127))

  Both were errors before, so no results change. Objects saved before
  this work as they are, and
  [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
  adds the slot that records it

## ExperimentSubset 1.25.9 (2026-12-31)

- The colData and rowData of a subset are now linked to its parents, as
  its assays are
  ([\#50](https://github.com/campbio/ExperimentSubset/issues/50), ADR
  0010). A subset sees the main object’s columns, then those of each
  subset it was made from, then its own, without storing them again: a
  column added to subset `clean` is seen in a subset `tcells` made from
  it, and a change to it too. A column hides those of the same name from
  further up. The rowData of a subset made with `createSubset(altExp =)`
  links to the altExp’s. This changes behavior in four ways:
  - **`colData(x, subsetName = "s")`,
    [`subsetColData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColData.md),
    `rowData(x, subsetName = "s")` and
    [`subsetRowData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowData.md)
    return the linked columns by default.** Before, they returned only
    the subset’s own. Code that counts columns, or takes them by
    position, needs `parentColData = FALSE` or `parentRowData = FALSE`,
    which give only the subset’s own. With `TRUE`, now the default, they
    include the columns of every parent rather than only the main
    object’s, and so does
    [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md).
    Any other value of these arguments, and of `parentData`, is an
    error. Before, `NULL` meant `FALSE`
  - **Storing other values under the name of a linked column needs
    `unlink`**, as for a linked assay: “‘cluster’ in subset ‘tcells’ is
    linked to the colData of subset ‘clean’. Set unlink = TRUE or unlink
    =”cluster” to store a separate ‘cluster’ computed on the cells of
    ‘tcells’.” Before, the setters stored it, and
    [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
    or a setter given data read with the main object’s columns, dropped
    the new values. `colData<-` and `rowData<-` with `subsetName`,
    `subsetColData<-` and `subsetRowData<-` have a new `unlink`
    argument, and that of
    [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
    now covers columns as well as assays. So a tool that is run again on
    a subset, such as decontX, needs `unlink` for the columns it
    overwrites, such as `decontX_contamination`. Linked columns that are
    unchanged aren’t stored, and there is no longer a message about
    them, or about columns that hide others when they are read
  - **`removeSubset(dependents = "keep")` stores in each kept subset the
    columns it saw from the removed one**, with a message such as
    “Subset ‘tcells’ now stores its own colData column ‘cluster’.”
  - The `sample_id` of a subset of a `SpatialExperiment` is always the
    main object’s current one, also with `parentColData = FALSE`, which
    gave the subset’s stored copy before. Changing it in a subset is an
    error. Before, it was dropped, or stored only in the subset’s copy

  Objects saved before this work as they are: a column that a subset
  stored, such as a copy of the main object’s, stays the subset’s own
  and hides the linked one. Set it to `NULL` to link it again
- [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  no longer drops changes to assays, or altExp assays, that are a
  `DelayedMatrix` (such as an `HDF5Matrix`) or a `SparseArray` matrix.
  The check for changes to a linked assay took any two such matrices as
  equal, so the subset silently kept its old values. They now need
  `unlink`, as changes to other assays do. Objects with ordinary or
  `dgCMatrix` assays weren’t affected
  ([\#50](https://github.com/campbio/ExperimentSubset/issues/50))

## ExperimentSubset 1.25.8 (2026-12-29)

- [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  accepts the names it refused since 1.25.5, such as `"counts"` after
  `assay(x, "counts", dependents = "keep") <- NULL`, or `"scaled"` while
  a subset `t` is made from `"s/scaled"`. A subset that holds its own
  copy of what it was made from now always reads that copy, even when
  another subset has the same name (ADR 0009).
  [`cbind()`](https://rdrr.io/r/base/cbind.html),
  [`rbind()`](https://rdrr.io/r/base/cbind.html),
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  accept such objects too, and `removeSubset(dependents = "keep")` no
  longer stops with “Subset ‘t’ can’t be kept: it would be made from
  ‘scaled’, which is a subset.” An object in which a subset had already
  taken such a parent’s place reads the right values again, if it was
  made with 1.25.4 or later. No change in the values of other subsets
  ([\#153](https://github.com/campbio/ExperimentSubset/issues/153),
  [\#148](https://github.com/campbio/ExperimentSubset/issues/148))
- Main assays with a `/` in their name, such as `"raw/v2"`, now work
  with subsets:
  - a subset made from one can be read after it is removed with
    `dependents = "keep"`. Before, `assay(x, "t")` stopped with “‘v2’ is
    not an assay of subset ‘t’.”
  - a subset made from `"s/counts"` can be read after `counts` is
    renamed to such a name. Before, it stopped the same way.
  - `"s/raw/v2"` names that assay as seen in subset `s`, in
    [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
    and as `parentAssay`, and `subsetAssayName = "raw/v2"` works.
    Before, these were errors.
  - a subset can be made from an altExp’s assay with such a name and
    read. Before, reading it was an error. When a subset is called like
    the part before the `/`, such as `raw`, `createSubset(altExp =)` now
    stops: “‘raw/v2’ of altExp ‘ADT’ can’t be ‘parentAssay’: it would be
    read as assay ‘v2’ of subset ‘raw’.” Before, the new subset silently
    read `raw`’s `v2`, or couldn’t be read or removed.

  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  still refuses a new name with a `/`, but can replace such an assay
  that a subset kept
  ([\#153](https://github.com/campbio/ExperimentSubset/issues/153))
- [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  now refuses the name of a parent whose data is gone and that its
  subset has no copy of, as versions before 1.23.59 could leave it:
  “‘subsetName’ must differ from ‘counts’: subset ‘s’ was made from
  ‘counts’, which ‘x’ no longer has, and would be read as made from the
  new subset.” Before, the new subset was created, and `assay(x, "s")`
  silently returned its values.
  [`cbind()`](https://rdrr.io/r/base/cbind.html),
  [`rbind()`](https://rdrr.io/r/base/cbind.html),
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  stop in the same case. The name is free once that subset is removed,
  and the subset can be read again once a main assay of that name is
  added back
  ([\#153](https://github.com/campbio/ExperimentSubset/issues/153))
- `removeSubset(dependents = "keep")` now stops when a main assay has
  the name that a kept subset’s parent would get, such as `"q/scaled"`
  for a subset of `"s/scaled"` when `s` was made from `q`: “Subset ‘t’
  can’t be kept: it would be made from ‘q/scaled’, which is a main
  assay.” Before, `t` silently read that main assay instead
  ([\#153](https://github.com/campbio/ExperimentSubset/issues/153))
- A subset made with a `parentAssay` that has a name of its own, such as
  `c(from = "s")`, can be read after `removeSubset(dependents = "keep")`
  ([\#153](https://github.com/campbio/ExperimentSubset/issues/153))

## ExperimentSubset 1.25.7 (2026-12-29)

- [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  now refuses the name of the assay in a qualified parent, such as
  `"scaled"` for a subset `t` made from `"s/scaled"`: “‘subsetName’ must
  differ from ‘scaled’, which subset ‘t’ was made from as ‘s/scaled’.”
  Before, a subset named `"scaled"` was allowed, and after
  `removeSubset(x, "s", dependents = "keep")`, which makes `t`’s parent
  a bare `"scaled"` once nothing is left above it, `t` was read as made
  from that subset, so `assay(x, "t")` silently returned its values
  instead of `t`’s own copy. This covers a subset that stores its own
  copy of a qualified parent too, such as one made from `"s/counts"`
  when the main `"counts"` is renamed (1.25.6), which 1.25.5 left out as
  it only refused bare parents. The name is free again once no such
  subset is left. Subsets made with `createSubset(altExp =)`, and those
  made from them, don’t reserve names, as their parents stay qualified
  by the altExp. [`cbind()`](https://rdrr.io/r/base/cbind.html),
  [`rbind()`](https://rdrr.io/r/base/cbind.html),
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  stop as well: “‘scaled’ is a subset in one object, and in another the
  assay that subset ‘t’ was made from as ‘s/scaled’. Create the subset
  under a different name before combining.” For objects that already
  have such a subset, or where it was created before `t` was made from
  `"s/scaled"`, `removeSubset(dependents = "keep")` now stops, with
  nothing changed: “Subset ‘t’ can’t be kept: it would be made from
  ‘scaled’, which is a subset. Remove subset ‘scaled’ first, or use
  dependents =”remove”.” No other change in results
  ([\#150](https://github.com/campbio/ExperimentSubset/issues/150))

## ExperimentSubset 1.25.6 (2026-12-27)

- Renaming a main assay, with `assayNames<-` or an `assays<-` that only
  renames it, no longer changes what a subset made from another subset’s
  name, such as `parentAssay = "s"`, reads when it stores its own copy
  of its primary assay. Before, it silently switched to the renamed main
  assay: after `setSubsetAssay(x, "u", value, "counts", unlink = TRUE)`
  and renaming `"counts"` to `"raw"`, `assay(x, "u")` returned the main
  `"raw"` at its positions instead of its own copy, and so did subsets
  made from it. It now keeps its own copy, as subsets made from
  `"counts"` or `"s/counts"` do (1.23.59), and records `"s/counts"` as
  its parent, where it found that assay before the rename;
  [`subsetSummary()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSummary.md)
  shows `s/counts (own copy)`. A subset made from `"s"` without its own
  copy is unchanged: it follows the rename through `s`. No other change
  in results
  ([\#145](https://github.com/campbio/ExperimentSubset/issues/145))

## ExperimentSubset 1.25.5 (2026-12-13)

- [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  now refuses to name a new subset after the parent of a subset that
  stores its own copy of it, once no assay or subset has that name, as
  after `assay(x, "counts", dependents = "keep") <- NULL`,
  `removeSubset(dependents = "keep")`, or renaming the main `"counts"`
  while a subset stores its own: “‘subsetName’ must differ from
  ‘counts’, which subset ‘s’ was made from and now stores its own copy
  of.” Before, the new subset took that parent’s place, so `s` was read
  as made from it: `assay(x, "s")` silently returned the new subset’s
  values at its positions, padded with `NA`, instead of its own copy,
  and
  [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md)
  listed the new subset. [`cbind()`](https://rdrr.io/r/base/cbind.html),
  [`rbind()`](https://rdrr.io/r/base/cbind.html),
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  likewise stop when one object has a subset with that name: “‘counts’
  is a subset in one object, and in another the parent that subset ‘s’
  was made from and now stores its own copy of. Create the subset under
  a different name before combining.” The name is free again once no
  such subset is left. No other change in results
  ([\#144](https://github.com/campbio/ExperimentSubset/issues/144))

## ExperimentSubset 1.25.4 (2026-12-12)

- A subset that holds its own copy of the data it was made from now
  records that in a new slot of the internal `AssaySubset` class (ADR
  0008). That covers subsets kept with `dependents = "keep"`, and those
  that already stored their own copy, with `unlink`, when the assay they
  were made from was removed or renamed. Before, nothing recorded it:
  functions that follow parents worked it out from assay names, by
  treating a subset that stores an assay named like its parent as its
  own parent. They now read the slot. Two changes in behavior:
  - [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
    now stops, with nothing changed, when its `value` lacks the assay
    such a subset holds its own copy of: “Subset ‘s’ was made from
    ‘counts’, which only it stores now. Keep ‘counts’ in ‘value’, or
    remove the subset with removeSubset().” Before, the copy was
    removed. The subset then lost its primary assay, so `assay(x, "s")`
    stopped with “‘counts’ is not an assay of subset ‘s’.”, or, when
    exactly one other subset stored an assay of that name, silently read
    that subset’s copy at its own positions.
  - [`subsetSummary()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSummary.md)
    marks such a subset’s parent `(own copy)`, as in `counts (own copy)`
    or `s/scaled (own copy) -> s -> counts`.

  No other change in results. Objects saved before this work as they
  are, with the same results, and
  [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
  adds the slot
  ([\#128](https://github.com/campbio/ExperimentSubset/issues/128))

## ExperimentSubset 1.25.3 (2026-12-06)

- [`subsetSpatialData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialData.md)
  and `spatialData(x, subsetName = )`, deprecated since 1.23.24, are now
  defunct, as
  [`spatialData()`](https://rdrr.io/pkg/SpatialExperiment/man/SpatialExperiment-methods.html)
  is deprecated in SpatialExperiment, which keeps these columns in
  colData. They fail with an error saying to use
  `subsetColData(x, subsetName)` instead, which returns all of the
  subset’s colData columns, with `parentColData = TRUE` to include the
  main object’s. As for `subsetSpatialData<-`, the error comes before
  any check of `subsetName`, so a subset that doesn’t exist, or a
  `subsetName` such as `NULL` or `NA`, gives this error too, instead of
  “does not exist” or “‘subsetName’ must be one subset name”.
  `spatialData(x)` on the main object is unchanged. These functions will
  be removed in the next release. No other change in results
  ([\#71](https://github.com/campbio/ExperimentSubset/issues/71))

## ExperimentSubset 1.25.2 (2026-12-05)

- Reading the altExps of a subset in an object saved before 1.24.0, such
  as with 1.22.0, no longer fails with “’’ not in names(assays())” when
  the subset stores an altExp under the name of one of the main
  object’s, with the same class and features, and one of its assays has
  no name. This failed from 1.24.0 on, in
  [`altExp()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html),
  [`altExps()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)
  and
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  with `subsetName`, and when storing any altExp in that subset. Since
  an assay without a name can’t be matched by name, the subset now sees
  that altExp whole, as in 1.22.0, rather than adding its assays to the
  main altExp’s, and keeps it whole when its altExps are stored again;
  so do the subsets made from it, including those made from that altExp
  with `createSubset(altExp =)`. Results change in two cases that didn’t
  fail before: when the stored altExp has no assay names at all, these
  subsets now see its assays, as in 1.22.0, instead of the main
  altExp’s; and giving the main altExp other rows, or removing it, no
  longer drops such an altExp with the warning “Dropped what subset ‘s’
  stored in altExp ‘ADT’”. No other change in results
  ([\#140](https://github.com/campbio/ExperimentSubset/issues/140))

## ExperimentSubset 1.25.1 (2026-12-04)

- Development version for Bioconductor 3.25. The 1.24.0 release
  (Bioconductor 3.24) was made from 1.23.50, so the changes listed under
  1.23.51 to 1.23.62 below aren’t in it. No change in results

## ExperimentSubset 1.23.62 (2026-11-27)

- `removeSubset(dependents = "keep")` now works when the subset made
  from the removed one sees an altExp with an assay without a name, as
  in objects saved before 1.23.60. Before, it stopped with “altExp ‘ADT’
  has assays without names, so changes to its assays can’t be stored.
  Name them with assayNames\<- first.” when the removed subset stored
  assays of that altExp. The kept subset now stores what it saw of the
  removed subset’s part, such as its own `"clr"`, and keeps seeing the
  altExp’s other assays linked, as when every assay has a name; if the
  assays without names differ from those it sees linked, it stores the
  whole altExp. `altExp<-` on a subset still stops on changes to such an
  altExp’s assays
  ([\#121](https://github.com/campbio/ExperimentSubset/issues/121)). No
  change in results where it worked before
  ([\#135](https://github.com/campbio/ExperimentSubset/issues/135))
- `removeSubset(dependents = "keep")` now says “Subset ‘t’ now stores
  its own unnamed assay of altExp ‘HTO’.” for the assays without names
  of an altExp the kept subset now stores, instead of naming them
  `'HTO/'` or `'HTO/NA'`. No change in results
  ([\#136](https://github.com/campbio/ExperimentSubset/issues/136))
- Naming a main assay without a name, with `assayNames<-`, now renames
  the parent of the subsets made from it, as for any other rename
  (1.23.59), so they read it again; as there, a subset that stores its
  own assay of the new name stops it with “Subset ‘s’ already stores an
  assay called ‘counts’. Rename it first.” Before, it failed with
  “subscript out of bounds”. Such a subset, in an object saved by a
  version that recorded the first assay’s empty name as the default
  parent, can’t read its parent until then:
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  and
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  now stop with “Subset ‘s’ was made from a main assay without a name.
  Name it with assayNames\<- first.” instead of “’’ is not an assay of
  subset ‘s’.”, and
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  leaves the assay out, as for a subset whose parent is gone. No change
  in results
  ([\#137](https://github.com/campbio/ExperimentSubset/issues/137))
- `altExp<-` and `altExps<-` with `subsetName`, and
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
  replacing an altExp with one of other rows, no longer fail with
  “missing value where TRUE/FALSE needed” when the altExp they replace
  has an assay without a name, as in objects saved before 1.23.60. As
  subsets find assays by name, `unlink` covers only the assays with
  names. No change in results where it worked before
  ([\#135](https://github.com/campbio/ExperimentSubset/issues/135))

## ExperimentSubset 1.23.61 (2026-11-27)

- Subsets of an object saved before 1.23.60 whose main assays, or the
  assays of an altExp that a subset was made from, include one without a
  name no longer see that assay, as subsets find assays by name. Before,
  `subsetAssayNames(x, subsetName)` listed it as `""` or `NA`, and
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md),
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  and `removeSubset(dependents = "keep")`, when the removed subset had a
  subset made from it, stopped with “subscript out of bounds”. The
  unnamed assay stays in the main object or altExp, unchanged. No change
  in results for objects whose assays all have names
  ([\#134](https://github.com/campbio/ExperimentSubset/issues/134))

## ExperimentSubset 1.23.60 (2026-11-25)

- Every assay now needs a name, on every path that adds one, not only in
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md).
  This is a change in behavior: code that worked before now stops.
  `assays<-` and `assay(x, i) <-` with a position, such as
  `assays(x) <- list(counts = m, m)` or `assay(x, 2) <- m`, stop with
  “Assays without names are not supported. Name every assay, with
  assayNames\<- or assay(x,”name”) \<- value.”
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  also checks the assays of the input’s altExps, and `altExp<-` and
  `altExps<-`, with or without `subsetName`, and
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  check those of a new altExp: “altExp ‘HTO’ has assays without names.
  Name them with assayNames\<- first.” Replacing an altExp that the
  object or subset already has, with assays without names, stops with
  the message from 1.23.56, “altExp ‘HTO’ has assays without names, so
  changes to its assays can’t be stored. Name them with assayNames\<-
  first.” Before, all of these were accepted, leaving assays that can’t
  be found by name. An `NA` name now counts as no name, here and in
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md),
  which accepted it before.
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  check the altExps of inputs that aren’t ExperimentSubset objects.
  Objects saved with assays without names keep working until their
  assays change: storing them unchanged, for example an altExp with new
  `colData` or under a new name, and combining them, still works, while
  renaming a main assay, which is a change, stops until every assay has
  a name.
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  with a `value` that has assays without names now stops with “Assays
  without names are not supported. Name every assay of ‘value’ with
  assayNames\<- first.” Before, with no assay names at all, it removed
  the subset’s own assays and stored nothing, with no error, and with
  some names missing it failed with “‘subsetAssayName’ must be a single,
  non-empty character string.”
  ([\#132](https://github.com/campbio/ExperimentSubset/issues/132)).
  Also, `assays(x) <- list(m)` no longer fails with “attempt to set an
  attribute on NULL”; it stops with the new message. No change in
  results, except that
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  no longer drops a subset’s own assays as described
  ([\#124](https://github.com/campbio/ExperimentSubset/issues/124),
  [\#132](https://github.com/campbio/ExperimentSubset/issues/132))

## ExperimentSubset 1.23.59 (2026-11-25)

- Renaming main assays, with `assayNames<-` or an `assays<-` that only
  renames them, now renames the parent recorded by the subsets made from
  them. Before, those subsets kept the old name: a subset made from
  `"counts"`, renamed `"raw"`, read the cells at its positions in
  another subset’s own `"counts"` when exactly one subset stored one,
  with no error; swapping two names made it read the other assay; and a
  subset made from `"s/counts"` gave “‘counts’ is not an assay of
  subset”. A subset that stores its own copy of the assay it was made
  from, such as one kept with `dependents = "keep"`, keeps reading that
  copy and its recorded parent, whether `"counts"` or `"s/counts"`;
  `"s/counts"` also stays when `s` stores its own `"counts"`. Subsets
  made from an altExp don’t change. Three changes now stop, with nothing
  changed: giving a main assay a subset’s name, through a rename or by
  adding one with `assays<-` (“Assay names must differ from subset
  names; ‘s’ is a subset.”), which was allowed before and made parents
  naming that subset mean the assay; a rename to a name that is empty,
  `NA` or used twice, while subsets exist (“Main assays that subsets
  were made from need names that are unique, not empty and not NA.”);
  and a rename that would make a subset see an assay it, or a subset it
  was made from, stores itself in place of the main assay it saw linked
  (“Subset ‘s’ already stores an assay called ‘raw’. Rename it first.”).
  Subsets in objects saved before 1.23.15 that record a bare
  stored-assay parent are switched to the qualified name first, so a
  main assay renamed to that name doesn’t take their place. Results
  change only for subsets made from a renamed main assay
  ([\#126](https://github.com/campbio/ExperimentSubset/issues/126))

## ExperimentSubset 1.23.58 (2026-11-23)

- `removeSubset(dependents = "keep")` on a subset made from an assay
  that was gone already, such as one renamed with `assayNames<-`
  ([\#126](https://github.com/campbio/ExperimentSubset/issues/126)), now
  records its parent, such as `"s"`, as the parent of the subsets made
  directly from it, as it does when nothing is missing. Before, it
  recorded `"s/counts"`, which reads the same data. Also removes
  internal code that no change could reach, and adds tests. The data
  every subset sees is unchanged
  ([\#122](https://github.com/campbio/ExperimentSubset/issues/122))

## ExperimentSubset 1.23.57 (2026-11-23)

- New `removeSubset(x, subsetName, dependents = "error")` removes one or
  more subsets. Before, there was no way to remove a subset. A new
  `dependents` argument says what happens to the subsets made from what
  goes away, on every path that can remove it: a main assay
  (`assay(x, i) <- NULL` and `assays(x) <- value`, through a new
  `assays<-` method), a subset’s own assay
  ([`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)),
  an assay of an altExp (`altExp<-`, `altExps<-` and
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
  with or without `subsetName`), an altExp that subsets were made from
  with `createSubset(altExp =)`, and a subset
  ([`removeSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/removeSubset.md)).
  `"error"`, the default, stops and changes nothing, with a message such
  as “Assay ‘counts’ is the parent assay of subset ‘s’. Use dependents
  =”keep” to keep it, with its own copy of that data, or dependents =
  “remove” to remove it and the subsets made from it.” `"keep"` keeps
  them intact: each subset made directly from what goes stores its own
  copy of what it saw of it, with the message “Subset ‘s’ now stores its
  own assay ‘counts’.”, and the subsets made from it see the same data
  as before. That copy isn’t linked, so an assay of the same name added
  to the main object later doesn’t replace it. For
  [`removeSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/removeSubset.md),
  the subsets made from a removed subset are made from its parent
  instead, and store their own copy of the assays, altExps, spatial
  coordinates and trees they saw from it. `"remove"` removes them and
  every subset made from them, with a warning such as “Removed subsets
  ‘s’, ‘t’ and ‘u’: the assay ‘counts’ they were made from was removed.”
  A subset that only saw a removed assay as an extra linked assay, while
  made from another one, isn’t affected. When a whole altExp is removed,
  `"keep"` isn’t supported yet and stops
  ([\#127](https://github.com/campbio/ExperimentSubset/issues/127)).
  Renaming a main assay still leaves the subsets made from it pointing
  at the old name
  ([\#126](https://github.com/campbio/ExperimentSubset/issues/126)).
  This is a change in behavior
  ([\#122](https://github.com/campbio/ExperimentSubset/issues/122)):
  - Removing a main assay that subsets were made from now stops by
    default. Before, it worked and left those subsets broken:
    `assay(x, "s")` gave “‘counts’ is not an assay of subset ‘s’.”. Use
    `dependents = "keep"` or `"remove"`.
  - Removing an altExp that subsets were made from with
    `createSubset(altExp =)` now stops by default. Before, it removed
    them with a warning; `dependents = "remove"` does that, and the
    warning now begins “Removed subsets” instead of “Dropped subsets”.
    [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html),
    which can return a class without altExps, still removes them, with
    the new wording. SingleCellExperiment’s
    [`removeAltExps()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)
    also stops then; use `altExps(x, dependents = "remove") <- NULL`
    instead.
  - Giving the main altExp other rows, when that drops what a subset
    stored in it that other subsets were made from, now stops by
    default. Before, it left those subsets without their parent assay.
    The warning “Dropped what subset ‘clean’ stored in altExp ‘ADT’” now
    comes only if the change goes ahead.
  - [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
    `altExp<-` and `altExps<-` with `subsetName`, when they remove an
    assay other subsets were made from, now stop with the new message
    instead of “‘value’ has no assay ‘scaled’, which subsets ‘t’ were
    made from. Keep it in ‘value’.”, and also take `dependents`. A
    subset that removes its own copy of the assay it was made from,
    stored with `unlink`, goes back to the linked one, as before.

## ExperimentSubset 1.23.56 (2026-11-22)

- Storing an altExp in a subset, with `altExp(x, e, subsetName =) <-`,
  `altExps(x, subsetName =) <-` or
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
  no longer fails with “cannot subset by character when names are NULL”
  when another altExp the subset sees has an assay without a name. Since
  assays are matched by name, changing, adding or removing assays of an
  altExp that has assays without names now stops with “altExp ‘HTO’ has
  assays without names, so changes to its assays can’t be stored. Name
  them with assayNames\<- first.” Before, these failed with errors such
  as “subscript contains invalid names”. Storing such an altExp with its
  assays unchanged, for example with new colData, works. No other change
  in results
  ([\#121](https://github.com/campbio/ExperimentSubset/issues/121))

## ExperimentSubset 1.23.55 (2026-11-21)

- New `altExp` argument of
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md):
  a subset can now be made from an alternative experiment (altExp) of
  the main object, with its own features and cells, such as the ADT
  proteins without the isotype controls. With `altExp = "ADT"`, `rows`
  pick ADT’s features and `parentAssay` names one of ADT’s assays:
  `"counts"` (or `NULL`, its first assay) for the main object’s ADT,
  with `cols` picking the main object’s cells, or `"clean/clr"` (or
  `"clean"`) for ADT as subset `clean` sees it, with the assays `clean`
  stores in it, and `cols` picking `clean`’s cells. The subset sees
  every assay of that ADT, linked and cut to its rows and cells, and
  stores its own with
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  and the usual `unlink` rules, with messages such as “unlinked from
  altExp ‘ADT’ of subset ‘clean’”. It has ADT’s class, so a subset of a
  SingleCellExperiment altExp can hold reducedDims;
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  returns an object of that class, and `rowData(parentRowData = TRUE)`
  gives ADT’s rowData. Subsets made from it, without `altExp`, pick its
  rows and cells.
  [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md)
  writes where it was made from as `"ADT/counts"` or `"clean/ADT/clr"`.
  Changes to ADT carry along: renaming it updates the subset; giving it
  other rows, such as dropping the isotype controls, keeps the subset’s
  features whose names remain, or is an error if the rows have no names
  to match; giving it another class converts the subset; removing it, or
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html),
  which returns a class without altExps, drops the subset and those made
  from it with the warning “Dropped subsets ‘a’ and ‘b’: the altExp
  ‘ADT’ they were made from was removed.” If the assay it was made from
  goes, it behaves as for a main assay: storing `clean`’s ADT without
  `clr` is an error, “‘value’ has no assay ‘ADT/clr’, which subsets
  ‘clean.antibodies’ were made from. Keep it in ‘value’.”, while giving
  the main ADT other rows, which drops what `clean` stored in it, leaves
  the subset without its parent assay. `x[i, ]` leaves its rows alone,
  and
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  matches ADT’s rows by name. For a TreeSummarizedExperiment, its row
  tree is an error, since its rows aren’t the main object’s; column
  trees and spatial coordinates are read at its cells, and stored only
  if its class can hold them. An altExp stored only in a subset can’t be
  used. A rename of the main object’s altExps no longer renames altExps
  of the same name that these subsets store themselves, which don’t see
  the main object’s. Subsets now record this in a new slot of the
  internal `AssaySubset` class (ADR 0007). Objects saved before it work
  as they are, and the new
  [`updateObject()`](https://rdrr.io/pkg/BiocGenerics/man/updateObject.html)
  methods add the slot. Other subsets don’t change
  ([\#92](https://github.com/campbio/ExperimentSubset/issues/92))

## ExperimentSubset 1.23.54 (2026-11-20)

- [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  no longer builds the parent assay to check `rows` and `cols`: it reads
  the parent’s size and row or column names from the main object, or
  from the subset it is made from. Before, it built the whole parent
  assay twice. It still builds it to match names in `rows` or `cols`
  when the subset has no names of its own, which happens only after the
  object’s names were removed with `rownames(x) <- NULL` or
  `colnames(x) <- NULL`, as the stored assays keep theirs. Without
  `parentAssay`, on an object whose first assay has no name, or that has
  no assays, it now stops with “‘parentAssay’ is needed: ‘x’ has no
  named first assay to make the subset from.” instead of an error from
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html).
  The internal walks up the chain of parent subsets now share one
  function, with one cycle guard. No change in results
  ([\#36](https://github.com/campbio/ExperimentSubset/issues/36))

## ExperimentSubset 1.23.53 (2026-11-19)

- The methods the `Subset*` classes share are now each defined once, in
  a loop over the classes in the new `R/SubsetMethods.R`, rather than
  copied into one file per class, so a fix to a method reaches every
  class. `SubsetSummarizedExperiment.R`,
  `SubsetRangedSummarizedExperiment.R` and
  `SubsetSingleCellExperiment.R` are gone; `SubsetSpatialExperiment.R`
  and `SubsetTreeSummarizedExperiment.R` keep only the methods of their
  own class. The help pages keep the same aliases, and the
  `subsetColData<-` and `subsetRowData<-` pages now also show the usage
  line for `SubsetTreeSummarizedExperiment`, as they do for the other
  classes. No change in behavior
  ([\#36](https://github.com/campbio/ExperimentSubset/issues/36))

## ExperimentSubset 1.23.52 (2026-11-19)

- `codecov.yml` sets devel as the default branch on Codecov, so its repo
  page shows the coverage of devel instead of an old report for master.
  No change to the package

## ExperimentSubset 1.23.51 (2026-11-18)

- A new GitHub Actions workflow, `test-coverage.yaml`, runs the tests
  under covr on every push and pull request to devel and uploads the
  coverage to Codecov with the `CODECOV_TOKEN` secret. Before, no
  workflow uploaded coverage: `codecov.yml` still held the Travis CI
  settings that ran
  [`covr::codecov()`](https://covr.r-lib.org/reference/codecov.html),
  and those settings are now gone, as is `.travis.yml` from
  `.Rbuildignore`. The README shows a Codecov badge for devel. No change
  to the package

## ExperimentSubset 1.23.50 (2026-11-10)

- The README and the vignette now install the development version with
  `BiocManager::install("campbio/ExperimentSubset@devel")`. Before,
  `BiocManager::install("campbio/ExperimentSubset")` installed the
  default branch, which holds the release version. The README also links
  to the website and the workflow article, and shows Bioconductor build,
  years, downloads and pkgdown badges next to R-CMD-check. No change to
  the package

## ExperimentSubset 1.23.49 (2026-11-09)

- The workflow article on the website now uses the 10x 5k PBMC CITE-seq
  data set (RNA and 32 antibodies) instead of PBMC 4k, and keeps Cell
  Ranger’s raw matrix whole: all 6,794,880 barcodes, with the antibodies
  in `altExp("ADT")`. Next to the RNA workflow, the same object now
  holds an antibody workflow: decontPro and CLR on the high-quality
  cells, stored in the subset’s `ADT` while its `counts` stay linked to
  the main object; the RNA cell-type labels checked against CD3, CD4 and
  CD8a protein; and decontPro and CLR again on the T cells alone, stored
  with `unlink = c("ADT/decontPro", "ADT/clr")`. RNA decontamination now
  uses the decontX package rather than celda, and the article keeps
  cells with up to 15% mitochondrial counts rather than 10%, since this
  data set has more. No change to the package
  ([\#93](https://github.com/campbio/ExperimentSubset/issues/93))

## ExperimentSubset 1.23.48 (2026-11-08)

- The package code, tests and vignette now pass `make lint` with no
  findings: spacing, braces, quotes, assignment, indentation and line
  length follow the package’s lint settings, which now also accept the
  names of the exported constructors, the class generators and the
  `use.names` and `deparse.level` arguments that methods take from their
  generics.
  [`subsetSummary()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSummary.md)
  loops with [`seq_along()`](https://rdrr.io/r/base/seq.html) and
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  drops an internal variable that always equalled `parentAssay`. No
  change in behavior
  ([\#37](https://github.com/campbio/ExperimentSubset/issues/37))

## ExperimentSubset 1.23.47 (2026-11-08)

- New `subsetRowTree(x, subsetName)` and `subsetColTree(x, subsetName)`
  return the row or column tree of a TreeSummarizedExperiment subset:
  its own, if it stores one; otherwise that of the nearest subset it was
  made from that stores one; otherwise the main object’s. `whichTree`
  picks one of several trees, as in
  [`rowTree()`](https://rdrr.io/pkg/TreeSummarizedExperiment/man/TreeSummarizedExperiment-accessor.html).
  New `subsetRowTree(x, subsetName) <- value` and `subsetColTree<-`
  store a `phylo` tree as the subset’s own, linking each row or column
  to the node labelled with its name in the subset, without changing the
  main object or other subsets; `NULL` removes it. Every row or column
  name of the subset must be a node label of the tree, or it’s an error
  such as “Every rowname of subset ‘s1’ must be a node label of ‘value’.
  Not found: t3.”; TreeSummarizedExperiment’s `rowTree<-` would instead
  drop those rows. Subsets made from a subset with its own tree use that
  tree, cut to their rows or columns, and
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  returns it with its links.
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  now stores a row or column tree that a tool changed in the object from
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  as the subset’s own, with the message “Subset ‘s1’ now stores its own
  rowTree.”; before, a changed tree was dropped without a message.
  Unchanged trees aren’t stored, so the subset still follows the main
  object’s. A subset can store only one tree per dimension, with a node
  label for each row or column, so an object with two row trees, or with
  a label on more than one node of those its rows use, is an error; a
  removed tree isn’t stored, with the message “Subset ‘s1’ keeps its
  rowTree; a subset always uses its own tree, a parent’s or the main
  object’s.” [`rbind()`](https://rdrr.io/r/base/cbind.html) and
  [`cbind()`](https://rdrr.io/r/base/cbind.html) keep subsets’ own
  trees. Rows and columns are linked by node label, so each must label
  only one node of the tree, or it’s an error. This is a change:
  [`subsetRowLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowLinks.md)
  and
  [`subsetColLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColLinks.md)
  now default to `parentRowLinkData = TRUE` and
  `parentColLinkData = TRUE`, and return the links to the tree that
  [`subsetRowTree()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowTree.md)
  or
  [`subsetColTree()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColTree.md)
  returns. Before, they defaulted to `FALSE` and returned `NULL`,
  because subsets never had trees of their own; code that relied on
  `NULL` needs `parentRowLinkData = FALSE`, which now returns only links
  to a tree stored by the subset or one it was made from. Both arguments
  must now be `TRUE` or `FALSE`; before, `NULL`, `NA` or another value
  meant `FALSE`.
  ([\#35](https://github.com/campbio/ExperimentSubset/issues/35))

## ExperimentSubset 1.23.46 (2026-11-08)

- New `subsetImgData(x, subsetName)` returns the images of a
  SpatialExperiment subset: the rows of the main object’s
  [`imgData()`](https://rdrr.io/pkg/SpatialExperiment/man/SpatialExperiment-methods.html)
  for the samples of the subset’s spots, looked up on each read. Before,
  a subset’s images had to be filtered from the main object’s by
  `sample_id` by hand. New `subsetSpatialCoords(x, subsetName) <- value`
  stores a subset’s own spatial coordinates, such as after a
  transformation, without changing the main object’s; `value` is a
  numeric matrix with one row per spot and one or more columns, and
  `NULL` removes them. A subset with its own coordinates returns them
  from
  [`subsetSpatialCoords()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialCoords.md),
  `spatialCoords(x, subsetName =)` and
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md),
  and subsets made from it see them, cut to their spots.
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  now stores coordinates that a tool changed in the object from
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  as the subset’s own, with the message “Subset ‘s1’ now stores its own
  spatialCoords.”; unchanged coordinates aren’t stored, so the subset
  still follows the main object’s. Subsets without their own coordinates
  are unchanged
  ([\#72](https://github.com/campbio/ExperimentSubset/issues/72))

## ExperimentSubset 1.23.45 (2026-11-08)

- `assay(x, "s1", subsetAssayName = "x") <- value` now prints “Storing
  assay inside subset ‘s1’.” only after the assay is stored. Before, it
  printed the message first, so when `value` was rejected, for example
  because its column names were in another order or because
  `subsetAssayName` named an assay linked from the parent and `unlink`
  wasn’t set, the message announced a store that didn’t happen, followed
  by the error. Successful calls print the same message as before, now
  after any message about unlinking
  ([\#107](https://github.com/campbio/ExperimentSubset/issues/107))
- [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  with a `subsetName` that isn’t a subset now gives the error “nope
  subset does not exist. ‘subsetName’ must be the name of a subset.”,
  the one most other functions already give, instead of “nope does not
  exist in the subsets slot of the object. You need to create a new
  subset with createSubset() function.”
  [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md)
  with a `subsetName` that is neither a subset nor a “subset/assay” now
  gives “nope subset does not exist. ‘subsetName’ must be the name of a
  subset or a”subset/assay”.”, instead of “nope does not exist in the
  subsets slot of the object.”
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md),
  and
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  with `subset =`, with a `parentAssay` that doesn’t exist now give
  “‘parentAssay’ must be NULL or name an assay, a subset or
  a”subset/assay”; ‘typo’ is none of these.”, instead of “Input
  parentAssay does not exist.” Code that matched the old text needs the
  new one
  ([\#107](https://github.com/campbio/ExperimentSubset/issues/107))

## ExperimentSubset 1.23.44 (2026-11-08)

- The tests use testthat edition 3, so `testthat (>= 3.0.0)` is now in
  Suggests. Five tests that unlink an assay, whose message edition 3 no
  longer hides, now check it, such as “Subset ‘s1’ now stores its own
  ‘counts’, unlinked from the main assay ‘counts’.” No change in
  behavior
  ([\#96](https://github.com/campbio/ExperimentSubset/issues/96))

## ExperimentSubset 1.23.43 (2026-11-07)

- Errors from
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md),
  and from
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  with `subset =`, are now one line, without the line breaks and runs of
  spaces they had before, and name the argument and the problem: a
  `subsetName` that is already a subset now gives “‘subsetName’ must
  differ from the names of existing subsets; ‘s1’ is already a subset
  name.” instead of “A subset with the specified ‘subsetName’ parameter
  already exists in the object. Subset names must be unique.”; a `rows`
  or `cols` that isn’t `NULL`, numeric or character gives “‘rows’ must
  be NULL, to include all rows, or a numeric or character vector of the
  rows to include.” or “‘cols’ must be NULL, to include all columns, or
  a numeric or character vector of the columns to include.” (before, the
  `cols` message said “all rows”); and a `parentAssay` that isn’t `NULL`
  or one character string gives “‘parentAssay’ must be NULL, to use the
  default assay, or a single character string naming the assay or subset
  to make the subset from.”
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  with a `subsetName` that isn’t a subset keeps its message, now on one
  line without trailing spaces
  ([\#96](https://github.com/campbio/ExperimentSubset/issues/96))

## ExperimentSubset 1.23.42 (2026-11-07)

- `altExpNames<-` with a `value` that isn’t a character vector, such as
  a factor, `NULL` or a number, now gives the error “‘value’ must be a
  character vector of altExp names.”, with `subsetName =` and on the
  main object. Before, both failed with “unable to find an inherited
  method for function ‘altExpNames\<-’”. Character values are unchanged
  ([\#105](https://github.com/campbio/ExperimentSubset/issues/105))

## ExperimentSubset 1.23.41 (2026-11-07)

- `colData(x, subsetName =) <-` with a `value` that isn’t a `DataFrame`,
  a `data.frame` or `NULL`, such as a vector, now gives the error
  “‘value’ must be a DataFrame, a data.frame or NULL.”, as
  `subsetColData<-` and `rowData<-` with `subsetName =` already did.
  `colData(x) <-` on the main object with such a `value` now gives
  “‘value’ must be a DataFrame or NULL.”, as it already did for a
  `data.frame`. Before, both failed with “unable to find an inherited
  method for function ‘colData\<-’”. Values that worked before are
  unchanged
  ([\#99](https://github.com/campbio/ExperimentSubset/issues/99))

## ExperimentSubset 1.23.40 (2026-11-06)

- `subsetRowData<-` and `rowData(x, subsetName =) <-` now stop when the
  rownames of `value` are not `NULL` and not the subset’s row names, in
  the same order, with the error “The rownames of ‘value’ must be NULL
  or the row names of subset ‘s1’, in the same order.”, as
  `subsetColData<-` and `colData<-` already did for column names.
  Before, those rownames were dropped without a message and the values
  were stored against the subset’s rows by position, so values meant for
  other rows, or for the same rows in another order, went to the wrong
  rows. This is a change: a table with other rownames, such as gene IDs
  for a subset whose rows are named by symbol, is now an error; put its
  rows in the subset’s order and set `rownames(value) <- NULL` first. A
  `value` with the wrong number of rows now gets the size error from
  `rowData<-` or `colData<-` even when it has rownames; before,
  `subsetColData<-` and `colData<-` with `subsetName =` said its
  rownames were wrong instead. The main object’s `rowData<-` is
  unchanged
  ([\#100](https://github.com/campbio/ExperimentSubset/issues/100))

## ExperimentSubset 1.23.39 (2026-11-06)

- A `subsetName` that isn’t a character string, such as `NULL`, `NA` or
  a number, now gives the error “‘subsetName’ must be one subset name, a
  single character string.” in
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md),
  [`getSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetAssay.md),
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md),
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
  [`subsetDim()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetDim.md),
  [`subsetColData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColData.md),
  [`subsetRowData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowData.md),
  [`subsetColnames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColnames.md),
  [`subsetRownames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRownames.md)
  and their setters,
  [`subsetColLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColLinks.md),
  [`subsetRowLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowLinks.md),
  [`subsetSpatialCoords()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialCoords.md)
  and
  [`subsetSpatialData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialData.md).
  A `subsetAssayName` in
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  that isn’t a character string, such as `NULL`, now gives
  “‘subsetAssayName’ must be a single, non-empty character string.”
  Before, these failed with “unable to find an inherited method”,
  because the methods were chosen by the class of `subsetName` and
  `subsetAssayName`; now they are chosen by the class of `x` only.
  `subsetColData<-` and `subsetRowData<-` now take a `data.frame`,
  converted to a `DataFrame`, and `NULL`, which removes the subset’s own
  columns, as `colData<-` and `rowData<-` with `subsetName =` already
  did; before, these failed with the same error. Any other `value` in
  these and in `rowData<-` with `subsetName =` gives “‘value’ must be a
  DataFrame, a data.frame or NULL.” This is a change for
  `rowData(x, subsetName =) <-` with a vector, such as `1:10`, which
  before stored it as a column named `value`; wrap it in a `DataFrame`
  or `data.frame` with a column name instead
  ([\#97](https://github.com/campbio/ExperimentSubset/issues/97))

## ExperimentSubset 1.23.38 (2026-11-05)

- The older tests now check results instead of only running code: subset
  assay values for `SummarizedExperiment` and
  `RangedSummarizedExperiment` objects, what
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  stores, the full
  [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md)
  list, the output of `show()` and
  [`subsetSummary()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSummary.md),
  and the reducedDims and altExps read back with `subsetName =`. They no
  longer read slots with `@`, and the commented-out tests run again or
  are removed. New tests check
  [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md)
  with an unknown subset name and
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  on a named list of assays. No change in behavior
  ([\#31](https://github.com/campbio/ExperimentSubset/issues/31))

## ExperimentSubset 1.23.37 (2026-11-05)

- A subset now sees the main object’s alternative experiments (altExps),
  and those stored on the subsets it was made from, cut to its cells:
  [`altExp()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html),
  [`altExps()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)
  and
  [`altExpNames()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)
  with `subsetName =`,
  [`subsetSummary()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSummary.md)
  and
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  include them. Before, a subset saw only the altExps stored on it, so,
  for example, the ADT counts of its cells weren’t available. An altExp
  keeps all of its features: a subset’s `rows` pick features of the main
  object only. These altExps are linked, as assays are: the subset sees
  their current values, and `altExp<-`, `altExps<-` and
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  store only what differs from them. A new assay, such as `decontPro`
  added to ADT, is stored as the subset’s own while ADT’s `counts` stays
  linked; an assay with other values than the linked one needs `unlink`,
  which names it as `"altExpName/assayName"`, such as
  `unlink = "ADT/counts"`, with a message for each assay unlinked.
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  checks assays and altExp assays together, with one error naming every
  one `unlink` doesn’t allow. A changed linked assay that the subset
  already stores, after an unlink, needs no `unlink` again. A subset
  can’t remove or rename a linked altExp:
  `altExpNames(x, subsetName =) <-` takes a different name for each
  altExp the subset sees and renames only its own, and an altExp missing
  from `altExps(x, subsetName =) <-` stays visible. Changes to a linked
  altExp carry along to the subsets below it: renaming it, with
  `altExpNames<-` on the main object or on the subset that stores it,
  renames what they store of it, and removing it, or storing it with
  other rows or another class, drops what they added to it, with a
  warning naming them; an altExp a subset stores whole is kept, and
  keeps replacing the linked one even if that later has the same rows.
  An `unlink` other than `FALSE` in `altExp<-` or `altExps<-` without
  `subsetName` is an error. A subset that stored an altExp under the
  name of one of the main object’s, with the same class and features,
  now also sees the main altExp’s assays that it doesn’t store
  ([\#58](https://github.com/campbio/ExperimentSubset/issues/58))

## ExperimentSubset 1.23.36 (2026-11-04)

- `unlink` in
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  and `assay<-` can now name the assays to unlink, as well as being
  `TRUE` or `FALSE`. With `unlink = "decontXcounts"`,
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  stores a changed `decontXcounts` as the subset’s own, but stops with
  an error, storing nothing, if another linked assay such as `counts`
  was changed too. Before, the only choice was `unlink = TRUE`, which
  also unlinked an assay changed by mistake, without a message. Names of
  assays that are not linked, or not changed, are ignored. Each assay
  that is unlinked now gives a message such as “Subset ‘s1’ now stores
  its own ‘counts’, unlinked from the main assay ‘counts’.”, whether
  `unlink` is `TRUE` or a name. An `unlink` that is not `TRUE`, `FALSE`
  or a character vector of assay names, such as `NA`, now gives the
  error “‘unlink’ must be TRUE, FALSE or a character vector of assay
  names.”; before, it was taken as `FALSE`
  ([\#59](https://github.com/campbio/ExperimentSubset/issues/59))

## ExperimentSubset 1.23.35 (2026-11-04)

- [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  on an object that is already an `ExperimentSubset` now returns it as
  is, and `subset =` still creates a subset on it. Before, it failed
  with “no method or default for coercing ‘SubsetSingleCellExperiment’
  to ‘SubsetSubsetSingleCellExperiment’”, so code that wraps an object
  without knowing whether it is already wrapped had to check first.
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  on an object of a subclass of a supported class, such as a class that
  contains `SingleCellExperiment`, now converts it as the class it
  extends, with a warning that the slots and methods the subclass adds
  are not kept; before, it failed with the same kind of error. Any other
  `x` that isn’t a list, such as a matrix, now gives the error “‘x’ must
  be a SummarizedExperiment, RangedSummarizedExperiment,
  SingleCellExperiment, TreeSummarizedExperiment or SpatialExperiment
  object, or a named list of assays”, instead of “unable to find an
  inherited method for function ‘assayNames’”. For an object of a
  subclass of a `Subset*` class,
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md),
  [`cbind()`](https://rdrr.io/r/base/cbind.html),
  [`rbind()`](https://rdrr.io/r/base/cbind.html),
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  now store each subset’s data as the class the object extends, such as
  `SingleCellExperiment`; before, they stored it as the subclass itself
  ([\#89](https://github.com/campbio/ExperimentSubset/issues/89))

## ExperimentSubset 1.23.34 (2026-11-04)

- New exported virtual class `ExperimentSubset`, which all five
  `Subset*` classes extend, so `is(x, "ExperimentSubset")` tests whether
  `x` is an `ExperimentSubset` object, whichever class it extends.
  Before, this took a list of the five classes or a check for the
  `subsets` slot: a `SubsetSpatialExperiment`, for example, is not a
  `SubsetSingleCellExperiment`, though both extend
  `SingleCellExperiment`. See
  [`?"ExperimentSubset-class"`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-class.md)
  ([\#5](https://github.com/campbio/ExperimentSubset/issues/5))

## ExperimentSubset 1.23.33 (2026-11-03)

- [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  and `assay<-` with an `i` that isn’t one name, such as several names
  or `NA_character_`, now give the error “‘i’ must be one name of an
  assay, a subset or a”subset/assay”, a single character string.”
  Before, they failed with base R errors that didn’t name the argument,
  such as “the condition has length \> 1” or “‘length = 2’ in coercion
  to ‘logical(1)’”, or said that ‘NA’ is not the name of an assay.
  [`getSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetAssay.md)
  without `subsetAssayName` now gives the same `subsetName` error as
  with it, instead of
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)‘s
  errors. `assay(x, "subset", subsetAssayName = NA)` now says that
  `subsetAssayName` must be a single character string, as `assay<-`
  already did, instead of that ’subset/NA’ is not the name of an assay.
  A numeric `i` is unchanged
  ([\#85](https://github.com/campbio/ExperimentSubset/issues/85))

## ExperimentSubset 1.23.32 (2026-11-03)

- A `subsetName` that isn’t one subset name, such as `NULL`, `NA` or
  several names, now gives the error “‘subsetName’ must be one subset
  name, a single character string.” in the methods that get or set a
  subset’s data with `subsetName =`: `metadata()`,
  [`altExp()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html),
  [`altExps()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html),
  [`altExpNames()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html),
  [`reducedDim()`](https://rdrr.io/pkg/SingleCellExperiment/man/reducedDims.html),
  [`reducedDims()`](https://rdrr.io/pkg/SingleCellExperiment/man/reducedDims.html),
  [`reducedDimNames()`](https://campbio.github.io/ExperimentSubset/dev/reference/reducedDimNames.md),
  [`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  and
  [`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  their setters,
  [`spatialCoords()`](https://rdrr.io/pkg/SpatialExperiment/man/SpatialExperiment-methods.html),
  [`spatialData()`](https://rdrr.io/pkg/SpatialExperiment/man/SpatialExperiment-methods.html)
  and
  [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md).
  Several names or `NA_character_` give the same error in
  [`subsetAssayNames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetAssayNames.md),
  [`subsetDim()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetDim.md),
  [`subsetColnames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColnames.md),
  [`subsetRownames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRownames.md)
  and their setters,
  [`subsetColData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColData.md),
  [`subsetRowData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowData.md),
  [`subsetSpatialCoords()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialCoords.md),
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md),
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md),
  and
  [`getSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetAssay.md)
  with `subsetAssayName =`. Before, these failed with base R errors that
  didn’t name the argument, such as “argument is of length zero” or “the
  condition has length \> 1”, or with “NA subset does not exist” or “NA
  does not exist in the subsets slot”.
  `subsetAssayNames(x, subsetName = NULL)`, the default, still lists
  every subset, and
  [`reducedDimNames()`](https://campbio.github.io/ExperimentSubset/dev/reference/reducedDimNames.md)
  on an object without subsets, such as a plain `SingleCellExperiment`,
  still says first that it has no subsets
  ([\#83](https://github.com/campbio/ExperimentSubset/issues/83))

## ExperimentSubset 1.23.31 (2026-11-03)

- [`reducedDimNames()`](https://campbio.github.io/ExperimentSubset/dev/reference/reducedDimNames.md)
  now takes only `subsetName =`, by name, besides `x`. Before, any other
  argument was dropped without a message, so
  `reducedDimNames(x, "subset")`, with the subset name by position,
  returned the main object’s names instead of the subset’s. That call
  now stops with an error saying to use `subsetName =`, and any other
  argument, or `subsetName` given twice, is an error too. Calls with
  `subsetName =`, or with no other arguments, are unchanged.
  `reducedDimNames<-` still takes the subset name by position.
  [`reducedDimNames()`](https://campbio.github.io/ExperimentSubset/dev/reference/reducedDimNames.md)
  and `reducedDimNames<-` with `subsetName =` on an object that isn’t an
  `ExperimentSubset`, such as a plain `SingleCellExperiment`, now say
  that it has no subsets and to convert it with
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md).
  Before, they failed with “unable to find an inherited method for
  function ‘subsetNames’”
  ([\#82](https://github.com/campbio/ExperimentSubset/issues/82))

## ExperimentSubset 1.23.30 (2026-11-02)

- `reducedDims<-` no longer masks SingleCellExperiment’s while
  ExperimentSubset is attached, so `withDimnames =` and the method’s
  other arguments work again, for plain `SingleCellExperiment` objects
  as well as `ExperimentSubset` ones, with or without `subsetName =`.
  Before, `reducedDims(x, withDimnames = FALSE) <- value` failed with
  “unused argument”. `subsetName =` on an object that isn’t an
  `ExperimentSubset` is now ignored, as for `altExps<-`, instead of
  giving an error. Give the subset by name:
  `reducedDims(x, "subset") <- value`, which the old generic allowed,
  now stops with an error saying to use `subsetName =`, since the second
  argument is `withDimnames`. `reducedDimNames<-` with a `subsetName`
  that isn’t a subset now gives the same error as the other methods
  ([\#26](https://github.com/campbio/ExperimentSubset/issues/26))

## ExperimentSubset 1.23.29 (2026-11-01)

- [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  and
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  now keep the subsets of every object, with their own assays, rowData,
  colData, reducedDims and altExps. Before, they returned a plain object
  and dropped every subset without a message. Each subset’s rows (for
  [`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html))
  or columns (for
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html))
  are matched by name to the result’s, or by position with
  `use.names = FALSE`; subset names repeated across the objects, or used
  as an assay name in another object, are an error. Where the method of
  the class the objects extend returns another class
  ([`combineCols()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  of a TreeSummarizedExperiment or SpatialExperiment gives a
  SingleCellExperiment;
  [`combineRows()`](https://rdrr.io/pkg/S4Vectors/man/RectangularData-class.html)
  of a SingleCellExperiment, TreeSummarizedExperiment or
  SpatialExperiment gives a RangedSummarizedExperiment), the result is
  the matching `ExperimentSubset` class, and each subset is converted to
  that class too. A plain first object still gives a plain result:
  convert it with
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  first ([\#73](https://github.com/campbio/ExperimentSubset/issues/73))

## ExperimentSubset 1.23.28 (2026-11-01)

- New tests check that `reducedDim(x)` and `reducedDim(x) <- value`
  without a `type` act on the first reducedDim of the main object, as
  [`?"ExperimentSubset-reducedDim"`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-reducedDim.md)
  says, for each class with reducedDims. No change in behavior
  ([\#77](https://github.com/campbio/ExperimentSubset/issues/77))

## ExperimentSubset 1.23.27 (2026-11-01)

- `assay(x, i, subsetAssayName = )` with an `i` that isn’t a subset name
  now gives the same reason as `assay<-`: that `i` already names an
  assay as `"subset/assay"`, that `i` has a `/` but isn’t
  `"subset/assay"` for an existing subset, or that `i` is not a subset.
  Before, it said that `i` was a subset that does not exist, and
  referred to a `subsetName` argument that
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  doesn’t have
  ([\#76](https://github.com/campbio/ExperimentSubset/issues/76))

## ExperimentSubset 1.23.26 (2026-11-01)

- New help pages for the methods of Bioconductor generics that take
  `subsetName =`:
  [`?"ExperimentSubset-assay"`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-assay.md)
  ([`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  `assay<-`, which name the subset with `i`),
  [`?"ExperimentSubset-rowData-colData"`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-rowData-colData.md),
  [`?"ExperimentSubset-reducedDim"`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-reducedDim.md),
  [`?"ExperimentSubset-altExp"`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-altExp.md)
  and
  [`?"ExperimentSubset-metadata"`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset-metadata.md).
  `spatialCoords(x, subsetName = )` and `spatialData(x, subsetName = )`
  are now on the `subsetSpatialCoords` and `subsetSpatialData` pages,
  and each `show()` method on its class’s page. Before, these methods
  had no help page
  ([\#15](https://github.com/campbio/ExperimentSubset/issues/15))
- The package now requires R 4.6.0 or later, the R version of
  Bioconductor 3.24
  ([\#52](https://github.com/campbio/ExperimentSubset/issues/52))
- The package is now listed under the `SingleCell` biocView
  ([\#52](https://github.com/campbio/ExperimentSubset/issues/52))

## ExperimentSubset 1.23.25 (2026-11-01)

- [`cbind()`](https://rdrr.io/r/base/cbind.html) and
  [`rbind()`](https://rdrr.io/r/base/cbind.html) now keep the subsets of
  every object, with their own assays, rowData, colData, reducedDims and
  altExps. Before, only the first object’s subsets were kept and the
  others were dropped without a message. Subsets of later objects move
  to where that object’s columns or rows are in the result. Subset names
  repeated across the objects are an error, as is
  [`cbind()`](https://rdrr.io/r/base/cbind.html) of an object with
  subsets whose rows aren’t the first object’s, in the same order. For
  SpatialExperiment objects, each subset’s `sample_id` follows the main
  object’s when [`cbind()`](https://rdrr.io/r/base/cbind.html) renames
  repeated sample IDs. Convert a plain object with
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  before combining it with `ExperimentSubset` objects
  ([\#67](https://github.com/campbio/ExperimentSubset/issues/67))

## ExperimentSubset 1.23.24 (2026-10-31)

- [`subsetSpatialData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialData.md)
  and `spatialData(x, subsetName = )` are deprecated, as
  [`spatialData()`](https://rdrr.io/pkg/SpatialExperiment/man/SpatialExperiment-methods.html)
  is in SpatialExperiment, which keeps these columns in colData. They
  warn and still work; use `subsetColData(x, subsetName)` instead, which
  returns all of the subset’s colData columns, with
  `parentColData = TRUE` to include the main object’s. They will be
  defunct in the next release. `spatialData(x)` on the main object is
  unchanged
  ([\#34](https://github.com/campbio/ExperimentSubset/issues/34))
- `subsetSpatialData<-` is defunct and fails with an error saying to add
  each column with `colData(x, subsetName = "name")$column <- values`.
  It skips the usual deprecation release because it already failed for
  every value: SpatialExperiment’s `spatialData<-` takes no
  `data.frame`, and the method took no `DataFrame`
  ([\#34](https://github.com/campbio/ExperimentSubset/issues/34))

## ExperimentSubset 1.23.23 (2026-10-31)

- [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  from a parent with no rows or no columns, such as a subset none of
  whose rows remain after `x[i, j]`, now says that the parent is empty
  (“Parent ‘s1’ has no rows, so a subset can’t be made from it.”).
  Before, the error blamed the `rows` or `cols` argument, even when it
  was left at its default
  ([\#68](https://github.com/campbio/ExperimentSubset/issues/68))

## ExperimentSubset 1.23.22 (2026-10-31)

- `x[i, j]` now updates the subsets of `x`: each keeps the rows and
  columns of the main object that remain, in its own order, with its own
  assays, rowData, colData, reducedDims and altExps, and subsets of
  subsets follow what remains of their parent. A subset none of whose
  rows or columns remain is kept with no rows or no columns. Before,
  subsets kept their old row and column positions, so reading one failed
  with “subscript out of bounds” or, when the positions were still in
  range, silently returned the wrong rows or columns under the subset’s
  names ([\#4](https://github.com/campbio/ExperimentSubset/issues/4))

## ExperimentSubset 1.23.21 (2026-10-31)

- `rowData(x, subsetName = , parentRowData = TRUE)`,
  `colData(x, subsetName = , parentColData = TRUE)`,
  [`subsetRowData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowData.md),
  [`subsetColData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColData.md)
  and `getSubsetExperiment(parentData = TRUE)` no longer return two
  columns with the same name when a subset has its own column with the
  name of a main-object column, of which `$` and `[[` returned the main
  object’s. The subset’s column now hides the main object’s, and comes
  after the main object’s columns, with a message if their values
  differ. A SpatialExperiment subset has one `sample_id` column, the
  main object’s current one
  ([\#57](https://github.com/campbio/ExperimentSubset/issues/57))

## ExperimentSubset 1.23.20 (2026-10-31)

- `stats` is no longer listed in Suggests: it is a base package that R
  attaches by default, including in `R CMD check`

## ExperimentSubset 1.23.19 (2026-10-31)

- Joshua D. Campbell is now the maintainer, taking over from Irzam
  Sarfraz, who remains an author

## ExperimentSubset 1.23.18 (2026-10-25)

- New article on the website: an end-to-end single-cell workflow on
  4,000 PBMCs that keeps empty droplets, cells, quality-controlled
  cells, variable genes and a T-cell re-analysis as subsets of one
  object, using both
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)/[`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  and direct storage. The vignette links to the website and the article,
  shows
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)/[`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md),
  and sets subset colData columns directly with
  `colData(x, subsetName = )$column <-`

## ExperimentSubset 1.23.17 (2026-10-25)

- The package has a pkgdown website at
  <https://campbio.github.io/ExperimentSubset/>, with the release
  version at the root and the devel version under `/dev/`

## ExperimentSubset 1.23.16 (2026-10-25)

- New
  [`getSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetExperiment.md)
  returns a subset as a standalone object of the main object’s class
  (for example a `SingleCellExperiment`), with every assay the subset
  sees, its rowData and colData (after the main object’s columns, with
  `parentData = TRUE`), reducedDims, altExps and metadata, so tools
  written for that class can run on the subset.
  [`setSubsetExperiment()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetExperiment.md)
  stores the result back: its assays, rowData, colData, reducedDims,
  altExps and metadata replace the subset’s own, so an own assay or
  column missing from it is removed, while unchanged linked assays and
  the main object’s columns are not stored. A linked assay the tool
  changed needs `unlink = TRUE`, and removing an assay another subset
  was made from is an error

## ExperimentSubset 1.23.15 (2026-10-25)

- A subset now sees all of its parent’s assays as linked assays: the
  parent’s values sliced to the subset’s rows and columns, under the
  same names, computed when asked for rather than copied. For example a
  `logcounts` computed on the main object is available in every subset.
  Read an assay as a subset sees it with
  `assay(x, "subset", subsetAssayName = "a")`,
  `getSubsetAssay(x, "subset", subsetAssayName = "a")` or the name
  `"subset/a"`; `subsetAssayNames(x, subsetName = "subset")` lists them
  ([\#2](https://github.com/campbio/ExperimentSubset/issues/2))
- Each subset has its own assay names: two subsets made from the same
  parent can both store, say, `decontXcounts`. Storing an assay under a
  name the subset already sees through its parent now needs
  `unlink = TRUE` in
  [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  or `assay<-`; the subset and subsets made from it then use their own
  version (including `assay(x, "subset")` when the name is the one its
  `parentAssay` refers to), and the parent’s is unchanged
- A bare name in
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  [`getSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/getSubsetAssay.md),
  `createSubset(parentAssay = )`,
  [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md),
  [`subsetRownames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRownames.md)
  and
  [`subsetColnames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColnames.md)
  now means a main assay or a subset. An assay stored in a subset is
  named `"subset/assay"`; a bare stored-assay name is an error that
  shows the qualified form. Subsets made from such an assay record the
  qualified name, and subsets in objects saved by earlier versions that
  recorded a bare name are switched to the qualified name the next time
  a subset is created or an assay stored.
  `assay(x, "subset/assay") <- value` stores into that subset
- [`subsetAssayNames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetAssayNames.md)
  lists the assays stored in subsets as `"subset/assay"`, so each listed
  name can be passed back to
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html).
  Subset names and stored assay names can’t contain `/`

## ExperimentSubset 1.23.14 (2026-10-22)

- `withDimnames` (for
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  `assay<-`, `reducedDim<-`, `altExp<-` and `altExps<-`), `withColData`
  (for `altExp<-` and `altExps<-`) and `use.names` (for
  [`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html))
  now take effect, on the main object and with `subsetName` (where the
  [`reducedDim()`](https://rdrr.io/pkg/SingleCellExperiment/man/reducedDims.html),
  [`reducedDims()`](https://rdrr.io/pkg/SingleCellExperiment/man/reducedDims.html),
  [`altExp()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)
  and
  [`altExps()`](https://rdrr.io/pkg/SingleCellExperiment/man/altExps.html)
  getters also pass them on); they were silently dropped.
  `reducedDims<-` is unchanged
  ([\#26](https://github.com/campbio/ExperimentSubset/issues/26))
- `rowData(x, subsetName = ) <-` and `colData(x, subsetName = ) <-` with
  `NULL` or a `data.frame` now change the subset; before, they changed
  the main object’s rowData or colData
- `reducedDim(x, subsetName = )` without a type now returns, or with
  `<-` replaces, the subset’s first reducedDim instead of failing
- Writing back rowData or colData read with `parentRowData = TRUE` or
  `parentColData = TRUE` no longer stores copies of the main object’s
  columns in the subset: those columns are left out, with a message
  naming them. The getters mark them in the column metadata (`mcols()`)
  of the result
- [`subsetRowLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowLinks.md),
  [`subsetColLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColLinks.md)
  and
  [`subsetSpatialData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialData.md)
  return the subset’s row or column names instead of `"1".."n"`, and
  asking for the parent’s links no longer fails when the main object has
  no tree for that dimension
- [`subsetParent()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetParent.md)
  resolves stored assay names the same way as
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  and stops with an error if the chain of parents has a cycle
- Loading the package no longer warns about the `listData` and
  `elementType` slots in the class prototypes

## ExperimentSubset 1.23.13 (2026-10-22)

- Documentation fixes: the vignette lists all five supported classes,
  names the
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  arguments `rows` and `cols`, seeds its random data, drops the pin to
  Bioconductor 3.11 and installs from GitHub with BiocManager; help
  pages say which input
  [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  and
  [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  accept, fix the
  [`subsetRownames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRownames.md)
  page, and add examples for
  [`subsetRowLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowLinks.md),
  [`subsetColLinks()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColLinks.md)
  and
  [`subsetSpatialCoords()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetSpatialCoords.md);
  examples no longer need scater
- DESCRIPTION gains URL and BugReports fields and drops the stale Date
  and the unused LazyData; the citation uses
  [`bibentry()`](https://rdrr.io/r/utils/bibentry.html)

## ExperimentSubset 1.23.12 (2026-10-22)

- [`rowData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  [`colData()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  [`subsetRowData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRowData.md)
  and
  [`subsetColData()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColData.md)
  for a subset now return the subset’s row or column names as rownames
  (or `NULL` if it has none), instead of `"1".."n"`, so writing the
  result back no longer renames the subset’s cells
- Setting a subset’s colData no longer changes its column names: a value
  without rownames takes the subset’s names, and a value whose rownames
  differ from them is an error. Rename a subset’s columns with
  `subsetColnames<-`. Subsets whose cells were already renamed to
  `"1".."n"` this way keep those names; set them back with
  `subsetColnames<-` or re-create the subset

## ExperimentSubset 1.23.11 (2026-10-22)

- The tests no longer download PBMC data from ExperimentHub: a small
  simulated data set replaces it, the tests skip, rather than fail, when
  a Suggests package they need is missing, and new tests cover the
  TreeSummarizedExperiment and SpatialExperiment methods (except
  `spatialData`, deprecated upstream)

## ExperimentSubset 1.23.10 (2026-10-21)

- [`createSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/createSubset.md)
  checks its input more strictly: `rows` and `cols` must select at least
  one row or column and be positive whole numbers or names, without
  duplicates (duplicates were accepted in some cases before); names
  given for an assay without row or column names give a clear error;
  `subsetName` must be a single non-empty string that is not already the
  name of an assay or of an assay stored in a subset; `parentAssay` must
  be a single string
- [`ExperimentSubset()`](https://campbio.github.io/ExperimentSubset/dev/reference/ExperimentSubset.md)
  now stops when `subset` contains NA instead of silently skipping the
  subset, and rejects a list of assays without names
- Unknown subset names now give a clear error in
  [`subsetDim()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetDim.md),
  [`subsetColnames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColnames.md),
  [`subsetRownames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetRownames.md)
  and their setters, and `reducedDims<-`; `assay(x, i)` and
  `getSubsetAssay(x, i)` with an unknown name are an error instead of
  returning `NULL`
- `assay(x, i) <- value` stores the assay inside the subset whenever `i`
  is a subset name, and then needs `subsetAssayName` (giving
  `subsetAssayName` with a name that is not a subset is an error);
  before, the choice depended on the dimensions of `value`, so a subset
  with the same dimensions as the main object got a new main assay named
  after it

## ExperimentSubset 1.23.9 (2026-10-21)

- A subset with a single row or column now returns a one-row or
  one-column matrix from
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html),
  not a vector, so subsets can be made from it
- [`setSubsetAssay()`](https://campbio.github.io/ExperimentSubset/dev/reference/setSubsetAssay.md)
  (and `assay(x, i) <- value` for a subset) no longer replaces the
  subset’s row and column names with the input matrix’s. A matrix
  without names is stored under the subset’s names; a matrix whose names
  differ from the subset’s, or are in another order, is now an error
  instead of silently relabelling the subset; a matrix of the wrong size
  gets an error that says so. `assay(x, subsetName)` now returns the
  subset’s own row and column names, including any set with
  `subsetRownames<-` or `subsetColnames<-`, so
  `setSubsetAssay(x, s, assay(x, s), ...)` always works
- A `subsetName` with spaces is now stored under the name with spaces
  removed, which the warning already announced; before, the subset was
  stored under the original name and lookups of its stored assays
  failed. Refer to such a subset by the name without spaces

## ExperimentSubset 1.23.8 (2026-10-21)

- Subsets created from another subset (`parentAssay` set to a subset, or
  to an assay stored in one) now take their row and column names,
  `sample_id`, and the parent rowData, colData, rowLinks, colLinks,
  spatialCoords and spatialData from the right rows and columns of the
  main object. Before, the indices relative to the parent subset were
  applied to the main object, so these came from the wrong features and
  cells while
  [`assay()`](https://rdrr.io/pkg/SummarizedExperiment/man/SummarizedExperiment-class.html)
  returned the right values. The parent metadata is looked up on access,
  so it is now right for existing objects too; the subset’s row and
  column names (and `sample_id`) are stored when the subset is created,
  so objects saved with an earlier version keep the wrong names for such
  subsets. Repair them with
  `subsetRownames(x, "s2") <- rownames(assay(x, "s2"))` and the same for
  [`subsetColnames()`](https://campbio.github.io/ExperimentSubset/dev/reference/subsetColnames.md);
  a wrong SpatialExperiment `sample_id` needs the subset re-created

## ExperimentSubset 1.23.7 (2026-10-21)

- Accessors and replacement methods called on the main object without
  `subsetName` now pass on arguments that travel in the base generic’s
  `...`; for example `reducedDim(x, "PCA", withDimnames = FALSE)`,
  `reducedDims(x, withDimnames = FALSE)` and
  `altExps(x, withDimnames = FALSE)` failed with “argument x is
  missing”. Arguments that are named formals of the base generic, such
  as `withDimnames` in `assay<-` or `use.names` in `rowData`, are still
  dropped
  ([\#29](https://github.com/campbio/ExperimentSubset/issues/29))

## ExperimentSubset 1.23.6 (2026-10-21)

- `altExp(x, e, subsetName = )` now returns the altExp named or numbered
  by `e`; it always returned the first one before
- `altExp(x, <number>) <- value` now replaces the altExp at that
  position; with `subsetName` it replaced the first altExp, and without
  it the call failed

## ExperimentSubset 1.23.5 (2026-10-21)

- The vignette’s PBMC workflow now uses `scrapper` for QC,
  normalization, highly variable genes and PCA, replacing `scran` and
  `scater` functions that are deprecated
- `scrapper` replaces `scran` in Suggests; the tests also use `scrapper`
  in place of the deprecated functions

## ExperimentSubset 1.23.1 (2026-10-20)

- Fixed a vignette example that filled a 2 x 4 matrix with 100 values,
  which fails `R CMD check --as-cran`

## ExperimentSubset 1.1.0 (2021-05-09)

- Added support for TreeSummarizedExperiment and SpatialExperiment
  classes

## ExperimentSubset 0.99.0 (2020-10-02)

PRE-RELEASE \* Pre-release version of the `ExperimentSubset` package to
be submitted to Bioconductor
