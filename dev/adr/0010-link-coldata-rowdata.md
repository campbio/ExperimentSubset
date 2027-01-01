# 0010. A subset's colData and rowData link to its parents

- **Status:** Accepted
- **Date:** 2026-12-31
- **Deciders:** Joshua D. Campbell

## Context

A subset sees its parents' assays as linked views: nothing is copied, a
change above is seen below, and storing other values under a linked name
needs `unlink`. Its colData and rowData don't work that way (#50).

- `colData(x, subsetName =)` gives only the subset's own columns. The main
  object's come on request, and those of the subsets in between never do, so
  users copy columns from subset to subset, and the copies go stale.
- A linked column is recognized by a mark in the column metadata
  (`fromParentData`), not by its values. When a tool changes such a column,
  `setSubsetExperiment()` drops the new values with no message.

Forces:

- The getters' default has been released, and scripts may count columns or
  take them by position.
- `AssaySubset` is stored in users' saved objects, and earlier versions
  stored copies of columns in them.
- `colData(x, subsetName = "s")$new <- value` hands the setter every column
  that the getter returned, not only the new one.
- A SpatialExperiment can't be without `sample_id`, so its subsets must
  store it.

## Decision

We will link colData and rowData columns to every ancestor, as assays are.

- A subset sees the main object's columns, then those of each subset up its
  chain, then its own, looked up at each read. A nearer column hides those
  of the same name from further up. This is the default of every getter;
  `parentColData = FALSE`, `parentRowData = FALSE` and `parentData = FALSE`
  give the subset's own columns.
- The rows of a subset made from an altExp are that altExp's features
  (ADR 0007), so its rowData links to the altExp's and stops there. Its
  colData links to the main object's.
- The setters compare values with the linked ones. An unchanged linked
  column isn't stored; a changed one is an error unless `unlink` allows it,
  and then the subset stores its own, with a message. A linked column
  missing from the value stays linked.
- One `unlink` argument covers assays and columns.
- `sample_id` of a SpatialExperiment is the exception: always the main
  object's current one, and never unlinked.
- `removeSubset(dependents = "keep")` stores in each kept subset the columns
  it saw from the removed one.

No class or slot changes. What a subset stores is its own; what is linked is
worked out from the chain at each read.

## Consequences

- Nothing is stored twice, and a tool's new values are stored or refused,
  never dropped with no message.
- `colData(x, subsetName =)` returns more columns than before. Code that
  counts them needs `parentColData = FALSE`.
- Storing a column under a name the main object has used to work, and now
  needs `unlink`. So does rerunning a tool that overwrites its columns.
- No function goes away, so `.Deprecated()` can't announce this. It goes in
  NEWS, in a devel version, well before a release.
- Copies stored by earlier versions stay the subset's own columns and hide
  the linked ones. Setting one to `NULL` links it again.
- A linked column can't be removed or renamed in a subset, as the setter
  can't tell that from a value read without linked columns.
- Code that needs to know who stores a column reads it with
  `.columnOwners()`, never from the column's metadata.
- Reading costs a walk up the chain for each call.

## Alternatives considered

- **Copy columns into each subset.** Copies go stale and take space.
- **Store changed columns with only a message.** It differs from assays,
  and a column is unlinked by accident.
- **Keep own columns as the default.**
  `colData(x, subsetName = "s")$cluster` would be `NULL` although `s` sees
  it, which invites copying.
- **Keep the `fromParentData` mark.** It can't tell a changed column from an
  unchanged one, and tools can drop it.
- **Separate `unlink` arguments for assays and columns.** Two arguments to
  remember, and names already select single items.
