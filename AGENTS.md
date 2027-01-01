# ExperimentSubset: notes for coding agents

The shared development standards (r-bioc-dev-standards) load automatically
at session start in Claude Code. This file adds only what is specific to
this package. Other agents (for example through GEMINI.md) don't get them
automatically: read
https://raw.githubusercontent.com/campbio/r-bioc-dev-standards/v1/standards.md
(or the cached copy in `~/.cache/r-bioc-dev-standards/v1/`) before
starting, and follow it; those agents also aren't bound by
`.claude/settings.json`.

In Claude Code, if the standards aren't in your context at session start,
this clone has no `.claude/settings.json`, so neither the standards nor
the permission guardrails are active: stop, and ask the developer to run
`make claude-setup` in a terminal outside Claude Code (not with `!`, which
runs inside it and is refused), then restart `claude`.

## About

ExperimentSubset adds subset support to Bioconductor Experiment objects:
many subsets of the same data (rows, columns, and their own assays,
rowData, colData, reducedDims, and so on) live inside one object instead
of separate copies. Supported classes are SummarizedExperiment,
RangedSummarizedExperiment, SingleCellExperiment, TreeSummarizedExperiment
and SpatialExperiment. Distributed through Bioconductor since 3.12. There
is no Shiny app, so that part of the standards doesn't apply.

The pkgdown site is at https://campbio.github.io/ExperimentSubset/: the
release version at the root, the devel version under `/dev/`. CI builds
and deploys both (`.github/workflows/pkgdown.yaml`, ADR 0002); never build
or deploy the site locally. Add new exports to `_pkgdown.yml` and run
`make site-check`.

## Layout

- `R/allClasses.R`: the S4 classes (see Object model).
- `R/allGenerics.R`: every package generic, with its roxygen docs and
  examples.
- `R/ExperimentSubset.R`: the `ExperimentSubset()` constructor, which
  wraps an input object in the matching `Subset*Experiment` class (a
  plain list of assays becomes a `SubsetSingleCellExperiment`) and can
  create a first subset through `subset =`, plus the shared internal
  implementations (`.createSubset()`, `.setSubsetAssay()`,
  `.subsetParent()`, ...) and the internal slot accessors.
- `R/SubsetMethods.R`: the thin `setMethod()` wrappers that forward to
  the shared internals, each defined once in a loop over `.esClasses`
  (all five classes) or `.esSCEClasses` (the three that extend
  SingleCellExperiment), ADR 0006. A new method for every class goes in
  the first loop; one for the SingleCellExperiment-based classes only
  (like altExp and reducedDim) goes in the second. roxygen can't see
  methods defined in a loop, so a new method there needs its generic
  named in the `@eval .rdMethods(...)` block of its help page; that
  helper writes the methods' aliases and usage, and stops if a named
  generic has no methods. `R/SubsetSpatialExperiment.R` and
  `R/SubsetTreeSummarizedExperiment.R` hold the methods of one class
  only, documented as usual.
- `Collate:` in DESCRIPTION fixes the load order (classes, then
  generics, then the rest). Add new R files there too.
- `vignettes/ExperimentSubset.Rmd`, with the figure `es_structure.png`:
  the short Bioconductor vignette, which is the site's "Get started" page.
- `vignettes/articles/`: longer pkgdown-only articles, not in the
  Bioconductor build (`.Rbuildignore`). Their packages go in
  `Config/Needs/website` in DESCRIPTION, not Suggests. Render one with
  `make article FILTER=<name>`, which needs the package installed.
- Style: the code uses **2-space indentation**, set in `.lintr`
  (`indentation_linter(indent = 2L)`). Converting to 4 spaces would be a
  separate maintainer decision and its own PR.

## Object model

- `AssaySubset` (internal): one subset. Slots `subsetName`, `rowIndices`
  and `colIndices` (indices into the parent), `parentAssay` (the name of
  the assay or subset it was made from, so subsets can chain),
  `internalAssay` (a SummarizedExperiment-like object holding the
  subset's own assays and metadata), `altExpName` (ADR 0007),
  `ownsParent` (ADR 0008) and `ownsRows` (ADR 0011).
- `altExpName` is set only on a subset made with
  `createSubset(altExp =)`: its rows, and those of subsets made from it,
  index that altExp's features, not the main object's, while columns
  always lead to the main object's cells. `.rowRoot()` finds where a
  subset's rows come from and `.rootObject()` the object they index, so
  code that pairs row indices with `rownames(x)`, `rowData(x)` or
  `nrow(x)` must use `.rootObject()` instead. `.rootAltExp()` reads the
  slot, and returns `NULL` for objects saved before it existed. Rebuild
  a subset with `.copySubset()`, which keeps every slot, not
  `AssaySubset()` field by field.
- `ownsParent` is `TRUE` on a subset that stores, as its own assay, the
  data its `parentAssay` names, because that data is gone from where
  `parentAssay` points: kept with `dependents = "keep"`, or holding its
  own copy already when that data was removed or renamed (ADR 0008).
  Every path that can make that true sets it with `.recordOwnsParent()`,
  which checks that data really is gone; never set the slot directly.
  Code that walks parents reads it with `.ownsParent(x, name)`, never by
  matching assay names; only that accessor derives it from names, for
  objects saved before the slot (`NA`, from `.ownsParentSlot()`).
- `ownsRows` is `TRUE` on a subset made with `createSubset(altExp =)`
  whose altExp is gone: its rows are then those of its own stored object,
  which has all it saw of the altExp, and `rowIndices` are `1:n` (ADR
  0011). Only `.takeRows()` sets it, and nothing unsets it. An altExp named
  by `altExpName` may exist again and isn't the subset's, so never look one
  up from that name alone: go through `.rowRoot()`, whose `own` says so, and
  the helpers that take its result (`.rootObject()`, `.rootHolders()`, ...).
  Code that carries subsets along with an altExp skips those that own their
  rows, as `.carryRowRoots()` does.
- A subset's own parent data is resolved before any name (ADR 0009). A
  subset for which `.ownsMainParent()` is `TRUE` was made from a main (or
  altExp) assay that is gone, even if a subset has that name, so names
  aren't reserved. Read a parent through `.containerOf()`,
  `.subsetChain()` and `.primaryAssayName()`, never by looking up or
  splitting `parentAssay`: assay names can contain `/`. A path that makes
  a parent bare must store the copy and call `.recordOwnsParent()` before
  anything else walks parents. `.missingParent()` gives the name of a
  parent that nothing has, which new subsets can't take.
- A subset's colData and rowData link to every ancestor's, as assays do
  (ADR 0010); its internal object stores only its own columns. Read them
  with `.subsetData()`, and find who stores a column with
  `.columnOwners()`; `colData(.internalAssay(...))` alone misses the linked
  ones. Store through `.setSubsetData()`, or `.planColumns()` then
  `.storeColumns()`, which leave out unchanged linked columns and apply
  `unlink`. A SpatialExperiment subset's stored `sample_id` is a copy that
  can be out of date and is never read (`.hasMainSamples()`).
- `SubsetSummarizedExperiment`, `SubsetRangedSummarizedExperiment`,
  `SubsetSingleCellExperiment`, `SubsetTreeSummarizedExperiment` and
  `SubsetSpatialExperiment`: each extends its Bioconductor class with one
  slot, `subsets`, a SimpleList of `AssaySubset`. A new `Subset*` class
  goes into the `ExperimentSubset` union and `.esClasses` (and
  `.esSCEClasses` if it extends SingleCellExperiment), all in
  `R/allClasses.R`.
- `R/allClasses.R` exports each of these classes with
  `@exportClass <Name>`, not `@export`. Since roxygen2 7.2.1, `@export`
  on `.Foo <- setClass("Foo")` also exports the generator, which would
  add dot-prefixed exports to NAMESPACE. Follow the same pattern for any
  new class.
- Never use `@`. Inside the package, use the internal accessors in
  `R/ExperimentSubset.R` (`.subsets()`, `.subsets<-`, `.subsetName()`,
  `.rowIndices()`, `.colIndices()`, `.parentAssay()`, `.internalAssay()`,
  `.internalAssay<-`, `.rootAltExp()`, `.ownsParent()`). Users see the
  exported API (`createSubset()`, `setSubsetAssay()`, `getSubsetAssay()`,
  `subsetNames()`, `subsetRowData()`, `subsetColData()`, ...) and the base
  methods (`assay()`, `reducedDims()`, `metadata()`, `altExps()`) called
  with `subsetName =`.

## Tests

- One file, `tests/testthat/test-ExperimentSubset.R` (testthat edition
  3, set in DESCRIPTION), so `make test-one FILTER=ExperimentSubset`
  runs the whole suite.
- Edition 3 prints messages that a test doesn't catch. Check an expected
  message with `expect_message()`, or wrap setup code in
  `suppressMessages()`, so the run prints nothing but the results.
- It runs offline: a small simulated data set stands in for the PBMC
  data the vignette downloads.
- The whole file skips when scds (for `sce_chcl`) is missing; tests that
  need airway, scrapper or scater skip on their own.

## Extra make targets

None.

## Setup in a new worktree

- Install every package in Suggests (`devtools::install_dev_deps()`);
  checks don't relax missing Suggests.
- DESCRIPTION records the roxygen2 version in
  `Config/roxygen2/version: 8.1.0`. With roxygen2 8.1.0, `make docs`
  changes only the Rd files whose roxygen comments changed. If a newer
  roxygen2 rewrites many files in `man/` and updates that field, keep
  that refresh in its own PR rather than mixing it into a functional
  change.

## Related packages

None. No Bioconductor package depends on, imports or suggests
ExperimentSubset.

## Overrides

None.
