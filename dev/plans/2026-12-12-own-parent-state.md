# Record that a subset holds its own parent data (#128)

- **Status:** Approved (2026-12-12)
- **Date:** 2026-12-12
- **Branch:** `feature/own-parent-state`, from `devel`
- **Lands:** one PR to `devel` (1.25.4); devel only, no release port
  (#122 isn't released either).
- **ADR:** 0008, `dev/adr/0008-owns-parent-slot.md` (Proposed with this
  spec). #127's state, "a subset whose rows are its own", is left to its
  own change.

## Intent

With #122, `dependents = "keep"` keeps a subset whose parent assay goes
away by storing its slice under the same name. Its `parentAssay` stays
(`"counts"`, or `"P/a"`), and nothing records that the subset now holds
that data itself. The lookups work it out by name: a subset that stores
an assay named like its bare parent is its own parent (the "self rule",
in `.parentSubsetName()`, `.qualifyParents()` and
`.followAssayRenames()`).

That rule is a guess from names, and it can go wrong. On devel (cce3bd5):

```r
es <- ExperimentSubset(list(counts = m, logcounts = log1p(m)))
es <- createSubset(es, "s", rows = 1:4, cols = 1:8, parentAssay = "counts")
es <- createSubset(es, "t", rows = 1:3, cols = 1:5, parentAssay = "s")
es <- createSubset(es, "u", rows = 2:5, cols = 2:9, parentAssay = "counts")
es <- setSubsetAssay(es, "u", m[2:5, 2:9] * 10, "counts", unlink = TRUE)
assay(es, "counts", dependents = "keep") <- NULL   # s keeps its own counts
value <- getSubsetExperiment(es, "s")
assays(value) <- list(other = assay(value, "counts") + 1)
es <- setSubsetExperiment(es, "s", value, dependents = "keep")
subsetParent(es, "s")   # "u/counts" -> "u" -> "counts"
assay(es, "s")          # u's values, read at s's positions in u's copy
```

Once `s` drops its copy, the self rule no longer applies, and the
search for a subset storing `"counts"` finds `u`. No error.

The fix: record the state in `AssaySubset`, have the lookups read it,
and stop the change above.

## Changes

### 1. The slot

- New slot `ownsParent` on `AssaySubset`, class `logical`, prototype
  `FALSE`. `TRUE` means: the subset stores, as its own assay, the data
  its `parentAssay` names, and that data is gone from where
  `parentAssay` points, whether it was removed or renamed. `parentAssay`
  still says where the subset was made from: the container its indices
  point into, and the name of its primary assay.
- `NA` means "not recorded": an object saved before the slot existed, or
  a subset copied from one.
- Two internal accessors in `R/ExperimentSubset.R`:
  - `.ownsParentSlot(subset)` gives the raw value, `NA` if the slot is
    missing. Only `.copySubset()` and `updateObject()` use it.
  - `.ownsParent(x, name)` gives `TRUE` or `FALSE`. It reads the slot,
    and for `NA` derives the value with the self rule, as today: no
    `altExpName`, and a parent that is non-`NULL`, has no `/`, is neither
    a main assay nor a subset name, and names an assay the subset
    stores. This derivation is the only place left that knows the self
    rule.
- `.copySubset()` copies the raw slot, so a rebuild keeps `NA` as `NA`
  (until `.qualifyParents()` records it, section 6).
  `.createSubset()` leaves the prototype `FALSE`.

### 2. Where it is set to TRUE

Each path that can make the state true names candidates, and
`.recordOwnsParent(x, name, primary)` records `TRUE` for a candidate only
if, on the object as the change leaves it, nothing up its chain has its
primary assay where its `parentAssay` points (`.linkedHolder()` is
`NULL`). This is the definition in section 1. It isn't enough that the
subset stores its primary assay: a subset up the chain may keep a copy
in the same change, or a re-rooted parent may still have that assay
(revision after the spec review).

The candidates:

- `.keepLost()`: each subset that stores its own copy of its lost
  primary assay, for main, subset and altExp assays alike.
- `.removeKeeping()` (`removeSubset(dependents = "keep")`): a child that
  `.keepSeen()` makes store its primary assay, or that already stored its
  own copy of one it would otherwise see from the removed subset
  (`.keepsParentFrom()`). A child re-rooted onto the main `counts`,
  still there, isn't marked, though it now stores the removed subset's
  copy.
- `.resolveDependents()`: a subset that already stored its own copy of
  its primary assay (the "deliberate unlinked copy", skipped by
  `.lostParents()` as `owner == name`), whose linked one is gone from
  where it was stored. They're checked after the keep or remove step,
  for every `dependents` value, and also when no other subset lost
  anything.
- `.followAssayRenames()`: a subset that keeps its recorded parent
  because it stores its own copy of the renamed assay (the branch that
  `owners[assayName] %in% name` takes today). They're checked after every
  parent is renamed, so chains read in the result resolve.

It's never set back to `FALSE`: the subset keeps reading its own copy,
as today. This includes when a main assay of that name is added again,
a later rename, a re-root, `cbind`/`rbind` and `x[i, j]`.

### 3. The lookups read it

- `.parentSubsetName(x, parentAssay, altExp, self)` becomes
  `(x, parentAssay, altExp, ownsParent = FALSE)`. A bare name that is
  neither a main assay nor a subset name, with `ownsParent`, is the main
  object (`NULL`). Without it, a bare name is searched among the
  subsets, which is the legacy path for stored-assay parents saved
  before 1.23.15.
- `.containerChain()`, `.subsetChain()`, `.liftIndices()`, `.indicesIn()`
  and the combine path (the `.parentSubsetName()` call in the
  `cbind`/`rbind` code) pass `.ownsParent(x, name)` instead of
  `self = name`.
- `.qualifyParents()` skips a subset when `.ownsParent(x, name)`, in
  place of its `parent %in% assayNames(.internalAssay(subset))` test.
- `.followAssayRenames()` keeps a subset's parent when
  `.ownsParent(before, name)`, or when the subset stores its own copy of
  the renamed assay, and records `TRUE` (section 2).
- Subsets made from an altExp: a bare parent always names the altExp's
  assay, so their lookups don't change. Their flag is still recorded,
  for the summary.

### 4. New check (new behavior)

`setSubsetExperiment()` on a subset with `.ownsParent()` `TRUE` whose
`value` lacks its primary assay stops before changing anything:

> Subset 's' was made from 'counts', which only it stores now. Keep
> 'counts' in 'value', or remove the subset with removeSubset().

Before, this was allowed, and then either the subset read a sibling's
copy (the example above) or its primary assay was gone, so `assay(x, "s")`
stopped with "'counts' is not an assay of subset 's'." No other path
removes a subset's own assay: `setSubsetAssay()` only replaces one.

Chosen over allowing it, which would match the existing "parent gone"
behavior (reads stop with "'counts' is not an assay of subset 's'."),
so the problem is reported at the change rather than at the next read.

### 5. What users see

- `subsetSummary()`: in the Parent column of a subset with `.ownsParent()`
  `TRUE`, its own parent, the first entry, is followed by ` (own copy)`:
  `counts (own copy)`, or `s/scaled (own copy) -> s -> counts`. The
  marker goes there rather than at the end of the line, where it would
  seem to describe the main assay. The subsets made from it aren't
  marked.
- `subsetParent()` and `show()` are unchanged. `show()` lists only subset
  and assay names, so the Parent column is where the state shows. The
  issue says "a show() change"; this is that change.

### 6. Saved objects

- Objects without the slot keep working without `updateObject()`:
  `.ownsParent()` derives the value, exactly as the self rule does today.
  That depends on whether the slot exists, not on which version saved
  the object.
- `.qualifyParents()`, which every change path runs first, also records
  the derived value in subsets where it's `NA`. A change, such as adding
  a main assay of that name back, then can't change what it derives as,
  and an old object behaves as an updated one from its first change on
  (revision after the spec review).
- `updateObject()`:
  - The `Subset*` method derives each subset's value with
    `.ownsParent()` on the object as given, before it updates the
    subsets, and stores it.
  - The `AssaySubset` method alone can't see the object, so it adds the
    slot as `NA`, and `.ownsParent()` derives the value later.
- The updateObject help page gets a sentence about the new slot.

## Docs

- `R/allClasses.R`: the `@slot ownsParent` line (regenerates
  `man/AssaySubset-class.Rd`).
- `R/SubsetMethods.R`: the updateObject help text; the
  `setSubsetExperiment()` docs, which note the new stop.
- `R/allGenerics.R`: the `subsetSummary()` docs, which mention
  `(own copy)`.
- AGENTS.md Object model: the slot, `.ownsParent()` and
  `.ownsParentSlot()`, and that parent walks must read `.ownsParent()`,
  never infer it from assay names.
- ADR 0008.

## Tests

In `tests/testthat/test-ExperimentSubset.R`. Each fails on its assertion
before the change:

1. The example above: `setSubsetExperiment()` dropping the kept copy
   stops with the new message, and `assay(es, "s")` still matches its
   values from before.
2. `subsetSummary()` shows `counts (own copy)` for:
   - a subset kept by removing a main assay;
   - one kept by removing a subset's assay (`"P/a"`);
   - one kept by removing an altExp assay;
   - the child kept by `removeSubset(dependents = "keep")`;
   - a deliberate unlinked copy whose main assay is removed (with
     default `dependents`, no error) and whose main assay is renamed.

   Not shown for:
   - the subsets made from a kept subset;
   - a deliberate copy while its main assay exists;
   - a deliberate copy made from `"s/counts"` when `s` keeps a copy of
     the removed main `counts` in the same change; it can then drop its
     own copy and read `s`'s;
   - a child re-rooted by `removeSubset(dependents = "keep")` onto the
     main `counts`, still there; it can then drop its copy and read the
     main one.
3. The flag survives `cbind`, `x[i, j]` and a main assay of the same name
   being added back (the summary still marks it; values unchanged).
4. Saved objects: a new fixture `es-1.25.3.rds`, made by
   `fixtures/make-es-1.25.3.R` with devel at cce3bd5. It holds `s` kept
   from main `counts`, a sibling `u` storing its own `"counts"`, and `t`
   made from `s`. Read as is and after `updateObject()`:
   - the slot is missing, then present;
   - `validObject()` passes;
   - `assay()` of `s`, `t` and `u` matches values recorded in the test;
   - `subsetParent()` is unchanged;
   - the summary marks `s`;
   - after a main `counts` is added back, both still mark `s` and stop
     `setSubsetExperiment()` from dropping its copy.
5. Existing tests pass unchanged: every lookup gives the same result as
   before.

## Verification

`make test-one FILTER=ExperimentSubset`, `make docs`, `make lint`,
`make check`, `make bioccheck`, `make site-check`.

## NEWS and version

1.25.4. Subsets record when they hold their own copy of the data they
were made from, and parent lookups read that instead of matching assay
names (ADR 0008). Behavior changes:

- `setSubsetExperiment()` stops when it would drop that copy. Before, the
  subset silently read another subset's assay of that name, or lost its
  primary assay.
- `subsetSummary()` marks such subsets `(own copy)`.

No other change in results. Objects saved before work as they are;
`updateObject()` adds the slot (#128).
