# 0008. Subsets that hold their own parent data: an ownsParent slot on AssaySubset

- **Status:** Proposed
- **Date:** 2026-12-12
- **Deciders:** Joshua D. Campbell

## Context

With `dependents = "keep"` (#122), a subset whose parent assay goes away
stores its own copy of its slice under the same name. Its `parentAssay`
stays as it was, such as `"counts"` or `"P/a"`. The object doesn't record
that the subset now holds that data itself.

Code that walks up parents infers it instead. A subset that stores an
assay named like its bare parent is taken to be its own parent, so the
walk stops at the main object rather than searching the subsets for one
storing that name. This "self rule" is needed because a bare parent that
isn't a main assay may also be a stored-assay name, which objects saved
before 1.23.15 record.

Forces:

- The rule is a guess from names. A subset that drops its kept copy no
  longer matches it, and the search can then attach it to a sibling's
  copy, silently (#128).
- A kept subset and one where the user deliberately stored an unlinked
  copy under its parent's name look the same.
- Every parent walk has to know the rule, and assay renames (#126) can
  change the names it depends on.
- `AssaySubset` is stored in users' saved objects. ADR 0007 set the
  pattern for a new slot: a tolerant accessor, `updateObject()`, and one
  copy helper.
- Behavior shouldn't depend on which version saved an object.

## Decision

We will add a slot `ownsParent` (`logical`, prototype `FALSE`) to
`AssaySubset`. `TRUE` records that the subset stores, as its own assay,
the data its `parentAssay` names, because that data is gone from where
`parentAssay` points. `parentAssay` keeps recording where the subset was
made from. `NA` means not recorded.

Every path that makes this state true sets the slot. Those are the keep
paths for a removed assay or subset, and the removals and renames that
leave a subset reading a copy it already stored. The slot is never set
back to `FALSE`.

Parent lookups read the state through one accessor, `.ownsParent(x,
name)`. Where the slot is missing or `NA`, the accessor derives the
state with the self rule. That derivation is the only code left that
infers the state from names. `updateObject()` stores the derived value.

A subset whose `ownsParent` is `TRUE` can't drop that copy through
`setSubsetExperiment()`, since nothing else holds that data.

## Consequences

- The state is explicit. Parent walks pass a flag rather than a subset
  name for the self rule, and the sibling misattachment in #128 can't
  happen.
- `subsetSummary()` can show the state (`counts (own copy)`).
- Objects saved before the slot work as they are, with the same
  results. A fixture saved with 1.25.3 tests this.
- New code that walks parents must read `.ownsParent()`. AGENTS.md says
  so.
- #127 needs a second state, "a subset whose rows are its own". It will
  follow the same pattern with its own slot, and its own ADR or one
  extending this.

## Alternatives considered

- **A reserved `parentAssay` value**, such as naming the subset itself.
  It loses the container: a kept `"P/a"` subset's indices still point
  into `P`. It would also make a parent name mean two things.
- **Splitting `parentAssay` into a container slot and an assay-name
  slot.** It removes every name-based inference, but it changes every
  path that reads or writes parents. That is a larger change than this
  state needs.
- **Setting the flag whenever a subset stores an assay named like its
  primary assay**, deliberate copies included. Not chosen: it records the
  same thing the self rule infers, so it keeps the conflation the issue
  describes. The state that matters is that the parent data is gone from
  where `parentAssay` points.
- **One character slot for both #128 and #127**, such as
  `ownData = c("parent", "rows")`. It would spare #127 a class change,
  but it would design #127's state before that state is understood.
