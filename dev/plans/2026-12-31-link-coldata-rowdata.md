# Link colData and rowData to parents

- **Status:** Approved by the maintainer on 2026-12-31. Implementation hasn't
  started: it waits until the maintainer has considered other specs; see
  `dev/ROADMAP.md`.
- **Date:** 2026-12-31
- **Issue:** #50. Builds on #46 and #57.
- **ADR:** needed before implementation, as it changes how subset data
  behaves and a released default.

## Intent

The maintainer wants a subset's colData and rowData to link to its parents,
as assays do, so that nothing is stored twice.

Today a subset sees the main object's columns only on request, and never
those of the subset it was made from:

    es$sizeFactor <- 1
    es <- createSubset(es, "clean", cols = 1:8, parentAssay = "counts")
    colData(es, subsetName = "clean")$cluster <- clusters
    es <- createSubset(es, "tcells", cols = 1:4, parentAssay = "clean")

    # "cluster" is missing, so it has to be copied into tcells
    colnames(colData(es, subsetName = "tcells", parentColData = TRUE))
    #> "sizeFactor"

    # new values for a linked column are lost, with no message
    tcells <- getSubsetExperiment(es, "tcells")
    tcells$sizeFactor <- c(5, 6, 7, 8)
    es <- setSubsetExperiment(es, "tcells", tcells)

**Success:** `tcells` sees both columns without storing either, and a tool's
new values are stored or refused, never lost.

**Scope:** rowData and colData only. reducedDims and metadata belong to one
set of cells. An altExp that a subset sees has its own colData and rowData,
which keep their present rules.

## Decisions

Confirmed by the maintainer:

- Link columns the way assays are linked (#50).
- Linked columns are shown by default (2026-12-31).
- `parentColData = TRUE` means every ancestor, not only the main object.
- One `unlink` argument covers assays and columns, with plain names only for
  now.
- Copies in objects saved earlier stay as the subset's own columns.

## Behavior

### Reading

A subset sees the main object's columns, then those of each subset up the
chain, then its own. They are looked up at each read, so a change above is
seen below. A nearer column hides every column of the same name from further
up.

| Function | Default now | New default |
|---|---|---|
| `colData(x, subsetName =)`, `subsetColData()` | own columns | own and linked |
| `rowData(x, subsetName =)`, `subsetRowData()` | own columns | own and linked |
| `getSubsetExperiment()` | own and the main object's | own and linked |

- `parentColData = FALSE`, `parentRowData = FALSE` and `parentData = FALSE`
  give only the subset's own columns. Any value but `TRUE` or `FALSE` is an
  error.
- **altExp subsets** (`createSubset(altExp =)`): rowData comes from the
  altExp, as the subset they were made from sees it, and from the subsets
  below it, as their rows are its features. colData comes from the whole
  chain, as their cells are the main object's.
- Reading gives no message. Today it says when a subset's column hides a
  different one of the main object's; by default that would now appear at
  every read. The message moves to the setter.

### Storing

| Column in the new value | What happens |
|---|---|
| New name, or already the subset's own | Stored |
| Linked and unchanged | Not stored; no message |
| Linked and changed | Error, unless `unlink` allows it |
| Linked and missing from the value | Stays linked; no message |

    # stops, as clean has this column
    colData(es, subsetName = "tcells")$cluster <- newClusters
    #> 'cluster' in subset 'tcells' is linked to the colData of subset
    #> 'clean'. Set unlink = TRUE or unlink = "cluster" to store a separate
    #> 'cluster' computed on the cells of 'tcells'.

    # stored in tcells; clean keeps its own
    colData(es, subsetName = "tcells", unlink = TRUE)$cluster <- newClusters
    #> Subset 'tcells' now stores its own 'cluster', unlinked from the
    #> colData of subset 'clean'.

    # removes it from tcells, which sees clean's again
    colData(es, subsetName = "tcells")$cluster <- NULL

- **`unlink`** is `TRUE`, `FALSE` or names, as for assays. The setters
  `colData<-` and `rowData<-` take it with `subsetName`, and so do
  `subsetColData<-` and `subsetRowData<-`. Without `subsetName` it is an
  error, as for `altExp<-`.
- `subsetColData(x, "s", unlink = TRUE)$col <- value` doesn't work, as R
  also passes `unlink` to the getter, which has no such argument. The help
  page points to `colData()`.
- **`setSubsetExperiment()`** passes its `unlink` on. One error names every
  changed assay and column, and nothing is stored. A name in `unlink`
  applies to an assay, a rowData column and a colData column of that name.
- **An unchanged linked column isn't stored even with `unlink = TRUE`**, as
  in `setSubsetExperiment()` and `altExp<-`. `setSubsetAssay()` does store
  it. The difference is needed because `colData(...)$new <- value` hands the
  setter every column, not only the new one.
- **"Unchanged" means the same values**, whatever their names (also the row
  names of a matrix or nested DataFrame column), and whether integer or
  double, or an `Rle` or a plain vector. A factor and a character vector
  differ, so making a linked column a factor needs `unlink`. Otherwise the
  conversion would be dropped with no message.
- **Column metadata** (`mcols()`) of a linked column belongs to its owner. A
  change to it in a subset isn't stored, as the dimnames of a linked assay
  aren't.
- **Repeated names:** when columns above share a name, they are compared as
  a group, and an own column of that name hides all of them (#57).
- **A linked column can't be removed or renamed in a subset.** Setting it to
  `NULL` does nothing. Renaming it stores a copy under the new name, and the
  linked one is still there. The setter can't tell either from a value that
  was read without linked columns. The help page says so.
- **Values read before a change above** and stored after it are compared with
  the current ones, as assays are: they need `unlink`, or are stored as new
  if the column above is gone.

### sample_id

A SpatialExperiment must have `sample_id`, so its subsets go on storing a
copy. Every read gives the main object's current one, now also with
`parentColData = FALSE`: the stored copy can be out of date, and writing it
back would then look like a change. Changing it in a subset is an error even
with `unlink`, because the stored copy can't be told from a new value; today
the new value is dropped. A subset made from an altExp has the altExp's, as
now.

### Removing and combining

- **`removeSubset(dependents = "keep")`:** each subset kept stores the
  columns it saw from the removed one, with a message, as it does for
  assays. That includes rowData the removed subset stored for an altExp.
  Columns it would still see with the same values stay linked. Subsets below
  it see all of them through it.
- **Removing a column** from the main object or a subset removes it from the
  subsets that saw it, as for an assay they weren't made from.
- **Adding or renaming a column** above to a name a subset stores is allowed,
  and the subset's own hides it. Renaming a main assay that way is an error.
  Columns don't need that, as no subset is made from one.
- **`cbind()`, `rbind()`, `combineCols()`, `combineRows()` and `es[i, j]`**
  need no change. Subset names must already be unique across objects, so no
  two subsets' columns are merged.
- Keeping subsets when their altExp is removed isn't supported yet (#127),
  and must cover linked rowData when it is.

### Saved objects

No class or slot changes, so no `updateObject()`. A copy stored by an
earlier version is the subset's own column and hides the linked one, with
the same values as before. Setting it to `NULL` links it again. Copies that
match aren't dropped automatically: an unlinked assay that happens to equal
its parent's isn't either.

## What users will notice

- **More columns** from `colData(x, subsetName =)`. Code that counts
  columns, or takes them by position, needs `parentColData = FALSE`.
- **An error** where a subset's setter is given a name the main object has.
  It was stored before; now it needs `unlink = TRUE`.
- **Tools rerun on a subset** need `unlink` for columns they overwrite. For
  example, decontX needs it for `decontX_contamination` as it does for
  `decontXcounts`.
- **Tools use linked columns.** One that reads `sizeFactor` from a
  SingleCellExperiment now finds the parent subset's.

These can't go through `.Deprecated()`, as no function goes away. They go in
NEWS as changes in behavior, in a devel version, well before a release. No
Bioconductor package depends on ExperimentSubset.

## Implementation

In `R/ExperimentSubset.R` unless named otherwise:

- **`.linkedData(x, subsetName, what)`** (new) returns the columns a subset
  sees from above and the owner of each. It walks `.subsetChain()`, cut by
  `.rootChain()` for rowData, and finds positions with
  `.indicesIn(container =)`. Column metadata is kept.
- **`.columnOwners(x, subsetName, what)`** (new) names the owner of every
  column a subset sees, its own included, as `.assayOwners()` does for
  assays. For rowData of an altExp, the owner is whichever stores it, from
  `.altExpHolders()`: the main object or a subset. `.keepSeen()`, error
  messages and #152 need that.
- **One getter and one setter** for both kinds of data, in place of today's
  two pairs. The setter first works out what to store and what is linked,
  so `setSubsetExperiment()` can check everything before storing.
- **`.checkUnlinked()` and `.unlinkMessage()`** are reused. An assay, a
  rowData column and a colData column can share a name, such as `detected`,
  so `.checkUnlinked()` and the messages must take sources by position, not
  by name as now, and suggest each name once.
- **`.sameColumn()`** follows the rule for "unchanged" above.
- **Removed:** `.hideParentColumns()`, `.tagParentColumns()` and the four
  helpers that read or remove the `fromParentData` mark. Comparing values
  replaces the mark.
- **`.keepSeen()`** in `R/dependents.R` stores the columns seen from a
  removed subset.
- **The generics** `subsetColData()` and `subsetRowData()` get a default of
  `TRUE`, and their setters get `unlink = FALSE` before `value`.
- **`.unlinkArg()`** checks `unlink` in `colData<-` and `rowData<-`, as in
  `altExp<-`.
- **The message of `subsetSpatialData()`**, which is defunct, calls
  `parentColData = TRUE` an option; it is now the default.

**Alternatives not chosen:**

- *Copy columns into each subset:* copies go stale and take space.
- *Store changed columns with only a message:* differs from assays, and a
  column is unlinked by accident.
- *Default of own columns only:*
  `colData(es, subsetName = "tcells")$cluster` would be `NULL` although
  `tcells` sees it, which invites copying.
- *Separate `unlink` arguments for assays and columns:* two arguments to
  remember, and names already select single items.
- *Names such as `"colData/detected"` in `unlink`:* they would tell a colData
  column from a rowData column or assay of the same name in one
  `setSubsetExperiment()` call. Left out until someone needs it: a message
  names each item stored, and the setter of one kind of data does the same.

## Evidence

From throwaway prototypes on 1.25.8, not kept:

- 57 checks pass. They cover the rules above, chains of three subsets,
  every way of combining, subsets with their own cell names, objects with no
  names, and objects saved and read back.
- Not in the prototype: `unlink` for `subsetColData<-` and
  `subsetRowData<-`, and the two new errors (`unlink` without `subsetName`,
  and `parentColData = NA`).
- Antigravity's review found four faults, each reproduced and then fixed in
  the prototype: an out-of-date `sample_id` read with
  `parentColData = FALSE`, rowData of an altExp lost when its subset was
  removed, an error naming one source twice for `detected` in both rowData
  and colData, and unnamed matrix columns taken as changed.
- An earlier prototype lost `cluster` from a subset kept after
  `removeSubset("clean", dependents = "keep")`, which is why kept subsets
  store it.
- For 80,000 cells, two subsets deep, with 20 linked numeric columns:
  reading takes 16 ms and adding a column 30 ms. Writing them back unchanged
  stores nothing, where a copy takes 13 MB.
- Of the 245 tests, 7 fail, each because it checks behavior this spec
  changes.

## Tests

New tests, each failing first:

- Every row of the storing table, for colData and rowData, through
  `colData<-`, `subsetColData<-` and `setSubsetExperiment()`.
- Chains of three subsets, with reordered rows and columns at each level.
- altExp subsets, made from the main object and from a subset.
- SpatialExperiment `sample_id`: read, written back and changed, with and
  without linked columns, after the main object's changed, and with the
  colData set to `NULL`.
- `removeSubset(dependents = "keep")` with one and with several removed, and
  with rowData the removed subset stored for an altExp.
- One error for assays and columns together, with nothing stored, also when
  they share a name.
- Matrix, list, `Rle` and nested DataFrame columns, with and without names.
- `unlink` without `subsetName`, and `parentColData = NA`, are errors.
- `cbind()`, `rbind()`, `combineCols()`, `combineRows()` and `es[i, j]` keep
  linked columns on the right cells.
- An object with stored copies, as an earlier version saved it.

**Existing tests to change.** The standards don't allow weakening a test, so
this list was approved with the spec; any other test needs asking first:

| Test | Change |
|---|---|
| ExperimentSubset() wraps a SummarizedExperiment | Count own columns with `parentRowData = FALSE` |
| Subset data setters take NULL or a data.frame | The same; no `fromParentData` mark to check |
| setSubsetExperiment stores what a tool added | Own columns with `FALSE` |
| rowData, colData and getSubsetExperiment() of an altExp subset | Own columns with `FALSE` |
| Writing back parent rowData or colData stores no copies | No message when unchanged; `batch` needs `unlink` |
| A subset's own column hides the main object's (#57) | `unlink` to store; the message is the setter's; integer and double are the same |
| A main object's repeated column name is checked (#57) | The same |

The snapshot of method usage also changes, for the new defaults and
`unlink`.

## Docs

- Help pages of the functions above, `removeSubset()` and the `unlink`
  argument.
- The vignette section on `subsetColData()`, which states the old default.
- The PBMC article: check its printed columns and text.
- NEWS, version bump, and the ADR.

## Effect on other specs

- **Provenance records (#152):** a column's owner can now be a subset up the
  chain, from `.columnOwners()`.
- **MultiAssayExperimentSubset:** none. Each modality is an ExperimentSubset
  object with these rules.
