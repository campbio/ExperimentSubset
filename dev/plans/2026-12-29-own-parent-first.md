# Resolve a subset's own parent data first (#153, #148)

- **Status:** Approved (2026-12-29)
- **Date:** 2026-12-29
- **Branch:** `feature/own-parent-first`, from `devel`
- **Lands:** one PR to `devel` (1.25.8); devel only, as the guards it
  removes were never released.
- **ADR:** 0009, `dev/adr/0009-own-parent-first.md`

## Intent

A subset that holds its own copy of its parent data is never read through a
subset that has its parent's name, without reserving names. The test for a
parent that names nothing is written once (#148). Two bugs found on the way
are fixed too:

- **A. `/` in assay names.** Each of these fails today:
  - a subset of main `"raw/v2"`, after that assay is removed with
    `dependents = "keep"`: "'v2' is not an assay of subset 't'."
  - a subset of `"s/counts"`, after `counts` is renamed `"raw/v2"`
  - `assay(x, "s/raw/v2")`, `parentAssay = "s/raw/v2"`, and
    `assay(x, "s", subsetAssayName = "raw/v2")`
  - a subset made from an altExp's assay `"raw/v2"`
- **B. Parent data that is gone, with no copy**, as versions before
  `dependents` could leave it. `createSubset()` with the parent's name
  succeeds, and the old subset silently reads the new one's values.

## Changes

### 1. Parent resolution (`R/ExperimentSubset.R`)

- `.ownsMainParent(x, name)`: `.ownsParent()`, and the subset stores an
  assay called exactly its `parentAssay`. The parent walk
  (`.parentSubsetName()`, `.containerChain()`, `.liftIndices()` and their
  callers) takes this in place of `.ownsParent()`, and
  `.parentSubsetName()` tests it before any lookup by name.
- `.recordOwnsParent()` takes the subset that the one it records was made
  from. A `parentAssay` that is just that subset's name is recorded as
  `"subset/assay"`, as a rename already does (#145). Otherwise a subset
  made from `s` that stores an unrelated assay called `s` would be taken
  for one made from a main assay `s` (added after code review).
- `.splitQualified()` splits at the first `/`.
- One helper gives a subset's parent as a container and an assay name, read
  from its chain. `.primaryAssayName()` and `.followAssayRenames()` use it
  rather than splitting the name, so `"raw/v2"` with no container stays
  whole.
- `setSubsetAssay()` still refuses a new name with a `/`, but accepts one
  the subset already stores, so a kept `"raw/v2"` can be stored back with
  `setSubsetExperiment()` or replaced (added while building).
- A `parentAssay` with a name of its own, `c(from = "s")`, resolves without
  it (added while building: today it can't be read after a "keep").
- The derived value in `.ownsParent()`, for objects without the slot, also
  covers a stored `"raw/v2"`.

### 2. One helper for a parent that names nothing (#148)

`.missingParent(x, name)` gives the subset name that the parent of `name`
would resolve to if a subset had it, or `NULL` if the parent resolves
already or is the subset's own: `"counts"` for `"counts"`, and `"raw"` for
`"raw/v2"`. `.qualifyParents()`, the derivation in `.ownsParent()` and the
name check use it. The issue suggests `.danglingParent()`; this name also
covers the `/` form.

### 3. Guards

- Removed: `.reservedParentNames()`, `.reservedWhy()`.
- `createSubset()` refuses only the names `.missingParent()` gives (B):

  > 'subsetName' must differ from 'counts': subset 's' was made from
  > 'counts', which 'x' no longer has, and would be read as made from the
  > new subset.

  For an altExp's `"raw/v2"`, which is still there, the message leaves out
  "which 'x' no longer has".
- `cbind()`, `rbind()`, `combineCols()` and `combineRows()` stop in the same
  case, across objects.
- `.checkReRooted()`, after each child is re-rooted and has stored its
  copy, stops if it isn't made from the removed subset's parent. That
  happens only when it can't hold what its new parent names, as the data
  was gone or is still in an altExp, and a subset has that name; or when
  a main assay is called like its new `"up/assay"` parent, which devel
  silently reads (added after the spec review).
- `createSubset(altExp =)` stops when the altExp's `"raw/v2"` would be read
  as an assay of a subset `raw`, an existing one or the new one (added
  after the spec review).

### 4. `removeSubset(dependents = "keep")` (`R/dependents.R`)

Each child stores its assays and is recorded by `.recordOwnsParent()` right
after `.reRoot()`, before the next child. Now, between the two loops, a
child has a bare parent that isn't recorded, which a walk could read as a
subset. altExps, coordinates and trees are still stored once the subset is
gone. Messages don't change.

### 5. Docs

`createSubset()` (`subsetName`) and `removeSubset()` (`dependents`) in
`R/allGenerics.R`, `make docs`, the object model in `AGENTS.md`, the ADR
index, NEWS, version 1.25.8.

## Tests

The tests for #144 and #150 that expect a refusal change on purpose. Each
now checks that the name is accepted and that **every** subset, the kept
one and the new one, reads the values it had. New tests:

1. The gap in #153: `scaled` exists before `t` is made from `"s/scaled"`,
   then `s` is removed with "keep".
2. Two kept siblings, and a subset `scaled` made from one of them.
3. `cbind()`, `rbind()`, `combineCols()`, `combineRows()`, `x[i, j]`,
   `updateObject()`, a main assay rename and a second removal on an object
   where a kept parent and a subset share a name.
4. The 1.25.3 fixture accepts the name, with the same values.
5. A: each case above, also with a subset called `raw`.
6. B: refused by `createSubset()` and when combining; allowed again once
   the old subset is removed; adding the main assay back makes the old
   subset readable.
7. `.missingParent()` for each kind of parent.

Each new test must fail on devel on its assertion.

## Verification

`make test-one FILTER=ExperimentSubset` while developing; then `make test`,
`coverage`, `docs`, `lint`, `check-full`, `bioccheck` and `site-check`. A
fresh subagent checks the diff against this spec, then `/code-review`.

## Results that change

- Names refused in 1.25.5 to 1.25.7 are accepted.
- The cases in A work instead of stopping.
- The names in B are refused instead of giving wrong values.
- An object in which a subset already took a recorded parent's place reads
  the kept copy again.

- The two stops marked as added after the spec review, which replace
  silently wrong values.

Nothing else changes.

## Not covered

A main assay added later under a name that is also a valid
`"subset/assay"`, such as `"s/scaled"` while subset `s` stores `scaled`,
still wins over the subset's assay, as today, except where
`removeSubset(dependents = "keep")` would make a subset's parent that name.

A subset whose parent data is gone and has no copy is still read from
another subset that later stores an assay of that name. The lookup that
does this is what makes objects from before 1.23.15 work.
