# 0011. Subsets whose rows are their own: an ownsRows slot on AssaySubset

- **Status:** Accepted
- **Date:** 2027-01-01
- **Deciders:** Joshua D. Campbell

## Context

A subset made with `createSubset(altExp =)` stores its rows as positions in
that altExp's features (ADR 0007). Its assays, rowData and row ranges are
read from the altExp through those positions.

When the altExp goes away, the positions index nothing. So
`dependents = "keep"`, which keeps every other subset by storing its slice of
what is lost, stops for these (#127). `removeSubset(dependents = "keep")`
stops for the same reason when the removed subset stored an altExp whose rows
its own parent doesn't have.

Forces:

- `ownsParent` (ADR 0008) doesn't cover this. A subset can hold its own copy
  of the assay it was made from while the altExp still exists and its rows
  still index it.
- An altExp of the same name can be added later, with other features in
  another order. Nothing in the names or dimensions tells it from the old
  one.
- Columns aren't affected: they lead to the main object's cells through the
  subset's parents, which are still there.
- `AssaySubset` is stored in users' saved objects. ADR 0007 set the pattern
  for a new slot: a tolerant accessor, `updateObject()`, and one copy helper.

## Decision

We will add a slot `ownsRows` (`logical`, prototype `FALSE`) to
`AssaySubset`. `TRUE` records that the rows of a subset made from an altExp
are no longer that altExp's: they are the rows of its own stored object, and
its `rowIndices` are `1:n`. `altExpName` and `parentAssay` keep recording
where it was made from.

Such a subset is the root of its own rows. It stores every assay, rowData
column and row range that it saw from the altExp, and the subsets made from
it read them through it. Its columns still lead to its parent's.

One internal helper makes a subset own its rows, and is the only code that
sets the slot. Row lookups learn the state from `.rowRoot()`. It is never set
back to `FALSE`, so an altExp added, renamed or replaced later doesn't affect
the subset.

Where the slot is missing, the value is `FALSE`: no earlier version could
make this state, so there is nothing to derive.

## Consequences

- `dependents = "keep"` works when an altExp is removed, and
  `removeSubset(dependents = "keep")` no longer stops because of an altExp's
  rows.
- A row root isn't always an altExp that exists. Code that looks one up must
  go through `.rowRoot()` and the helpers that take its result, and code that
  carries subsets along with an altExp must skip those that own their rows.
  AGENTS.md says so.
- Each kept subset stores its own copy, so subsets that overlap store the
  shared part more than once.
- A kept subset can't be linked to an altExp again.
- `ownsParent` is `TRUE` on such a subset too, unless it had already lost
  the assay it was made from, as in some old objects. The two slots answer
  different questions, and code reads the one it needs.

## Alternatives considered

- **Inferring the state**: the rows are the subset's own if its altExp isn't
  found. No class change. But adding an altExp of that name would silently
  attach the subset to other features, and reads would return wrong values.
- **Clearing `altExpName`**, so that the subset looks made from the main
  object. Its rows would then be read as the main object's features.
- **Keeping the removed altExp hidden in the object**, for its subsets to go
  on indexing. It stores shared features once. But the altExp the user removed
  would still take space, and every function that lists, renames, combines or
  cuts altExps would have to know about hidden ones.
- **A third value of `ownsParent`.** The two states are set at different
  times and can be true separately, and ADR 0008 chose not to fold this one
  in.
