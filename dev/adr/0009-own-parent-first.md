# 0009. A subset's own parent data is resolved before any name

- **Status:** Proposed
- **Date:** 2026-12-29
- **Deciders:** Joshua D. Campbell

## Context

A subset's `parentAssay` is a name: a main assay (`"counts"`), a subset
(`"s"`) or an assay seen in a subset (`"s/scaled"`). When the data it names
goes away and the subset keeps its own copy, `ownsParent` records that
(ADR 0008), and `removeSubset(dependents = "keep")` can turn `"s/scaled"`
into a bare `"scaled"`.

`ownsParent` is read only after main assays and subsets are searched for
the name. So a subset called `"scaled"` takes the parent's place, and the
kept subset silently reads that subset's values. #144, #145 and #150 closed
this one path at a time, by reserving names in `createSubset()` and the
combine methods and by stopping some removals.

Forces:

- Every new path that makes a parent bare, or creates a subset, must
  remember the guards. They also refuse names that are fine to use.
- `AssaySubset` is stored in users' saved objects.
- Main and altExp assay names may contain `/`; subset names, and the names
  `setSubsetAssay()` takes, may not.
- An object from a version before `dependents` can have a subset whose
  parent data is gone and that has no copy.

## Decision

We will resolve a subset's own parent data before looking its parent up by
name. A subset with `ownsParent` that stores an assay called exactly its
`parentAssay` was made from a main (or altExp) assay that is gone, and its
parent never means a subset. Its slots don't change.

The stored name tells the two forms apart: a subset that holds `"s/scaled"`
stores `"scaled"` and is still inside `s`, while one that holds the main
assay `"raw/v2"` stores `"raw/v2"`.

`"subset/assay"` is split at its first `/`, as subset names can't contain
one.

Names are no longer reserved for subsets that have their data. A new subset
is refused only a name that a parent with no data anywhere would resolve to.

## Consequences

- `createSubset()` and the combine methods accept the names refused since
  1.25.5, and `removeSubset(dependents = "keep")` no longer stops for them.
- A new path that makes a parent bare is safe if it records `ownsParent`,
  which ADR 0008 already requires. It must do so before anything else walks
  parents.
- A subset can have the parent `scaled (own copy)` in an object that also
  has a subset `scaled`. `subsetSummary()` tells them apart.
- Objects where such a subset already took a recorded parent's place read
  the right values again.
- One guard remains, for parents whose data is gone: there is no own copy
  to resolve to, and refusing beats reading another subset's values.

## Alternatives considered

- **Keep the guards.** Each new path has to know them, and they refuse
  valid names.
- **A container slot beside an assay-name slot.** It removes all inference
  from names, but changes every path that reads or writes parents, and
  saved objects. ADR 0008 rejected it for the same reason.
- **A reserved form for a parent that is gone, such as `"/scaled"`.** It
  gives parent names a second syntax, which every reader has to know.
- **Refusing `/` in main assay names.** It would reject objects that other
  tools make, and that work today.
