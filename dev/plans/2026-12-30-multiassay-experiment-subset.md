# A MultiAssayExperiment class for several modalities

- **Status:** Draft. Not approved for implementation; see `dev/ROADMAP.md`.
- **Date:** 2026-12-30
- **Waits for:** the provenance spec (#152), which decides whether this
  class gets a second slot.
- **ADR:** needed before implementation, for the class, the new dependency
  and the API.

## Intent

Keep several modalities in one object when they can't be a main object
with altExps, whose columns must be exactly the main object's:

- **Partly overlapping cells:** ADT measured on some of the RNA cells.
- **Different cells, common features:** scRNA-seq and a Xenium panel.

What the maintainer asked for:

- Subsets that belong to one modality, as now.
- Subsets shared by modalities, with no direction: neither is the source.
  A shared name means the same cells, so the same number of cells, in each.
- Shared subsets that stay in step.
- Data types: single-cell RNA-seq, CITE-seq, ATAC-seq, methylation and
  CUT&RUN. Not yet worked through in this draft.
- A base for storing parameters and algorithm information for
  reproducibility, which no Experiment class does now.

## Decision

A class that extends MultiAssayExperiment (MAE), as the `Subset*` classes
extend theirs. Each modality in it is an ordinary ExperimentSubset (ES)
object, so `AssaySubset` and the five classes don't change.

**Why a class, not functions on a plain MAE:** a class can record which
subsets are shared and refuse a change that would break one. It also gives
provenance a validated place. The costs are small:

- MAE adds two packages to install: itself and BiocBaseUtils.
- A test subclass kept its slot through 13 of 15 MAE operations. The
  others were `as(x, "MultiAssayExperiment")`, where that is expected, and
  `c()` of two MAEs, which needs a method.

## Design

### Class

    MultiAssayExperimentSubset
      contains: MultiAssayExperiment
      slot sharedSubsets: which subsets are shared, by "cells" or
        "features", and in which experiments

**Name:** the maintainer's suggestion. It follows the `ExperimentSubset()`
constructor, not the `Subset*Experiment` classes. The class differs from
those: it has no `subsets` slot and holds ES objects. So it is **not** in
the `ExperimentSubset` union, whose members all have subsets of their own,
and a test requires every class called `Subset*` to be in that union.

MAE goes in Imports.

### Constructor

    MultiAssayExperimentSubset(x, colData, sampleMap)

- `x` is an MAE or a named list of experiments. `colData` and `sampleMap`
  are for a list, as in `MultiAssayExperiment()`.
- Experiments of a supported class become ES objects. Others, such as a
  matrix, stay as they are and can't have subsets.
- **Same column names:** without a sampleMap, MAE takes equal column names
  as the same cell, with no message, so unrelated 10x runs that share
  barcodes are linked by mistake. The constructor says how many cells each
  pair of experiments has in common, and that a sampleMap changes this.
- `primary` in the sampleMap stands for a cell. Donor goes in `colData`.

### Subsets of one modality

Work already, with no new code:

    rna <- createSubset(mae[["RNA"]], "tcells", cols = tcellBarcodes)
    mae[["RNA"]] <- rna

### Shared subsets

    createSharedSubset(x, subsetName, experiments = NULL,
                       by = c("cells", "features"), parentAssay = NULL)

    # cells measured in both
    mae <- createSharedSubset(mae, "both", experiments = c("RNA", "ADT"))

    # RNA's T cells that ADT also measured
    mae <- createSharedSubset(mae, "tcellsBoth",
                              parentAssay = c(RNA = "tcells", ADT = "counts"))

Makes a subset called `subsetName` in each experiment, and records it as
shared.

- **`experiments`:** at least two. `NULL` means all; if `parentAssay` names
  only some, it stops and asks for `experiments`.
- **`parentAssay`:** a named character vector, with the meaning it has in
  `createSubset()`. An experiment it leaves out uses its first assay.
- **By cells:** the cells that every parent has, matched through the
  sampleMap, in the first experiment's order. All of each parent's rows.
- **By features:** the row names that every parent has, in the first
  experiment's order. All of each parent's columns.

Parents are read by position (`.indicesIn()`, `.parentExtent()`), not by
the subset's cell names, which `subsetColnames<-` can change.

Other functions:

- `sharedSubsets(x)`: a table of shared subsets and their experiments.
- `removeSubset(x, subsetName)`: removes a shared subset from all its
  experiments, with `dependents` as now.
- `getSubsetExperiment(x, subsetName)`: a plain MAE of the shared subset's
  experiments, for joint analysis in other packages.

### Staying in step

A shared subset has the same cells (or features), in the same order, in
each experiment. This is checked whenever experiments or the sampleMap
change:

| Change | Result |
|---|---|
| `mae[, cells]`, `mae[genes, ]` | Allowed; all are cut together |
| Adding an ordinary subset, or storing results in a shared one | Allowed |
| Cutting one modality so the shared cells differ | Stops |
| Removing the shared subset from one modality | Stops |
| `mae[, list(...)]` cutting them differently | Stops |
| Keeping one modality | Allowed; the subset is no longer shared |

The message names the subset and experiments, and says to remove the
shared subset first. Stopping matches the default of `dependents`.

Nothing is recomputed automatically: a shared subset can hold results,
such as a PCA, that new cells would make wrong.

The check goes in a method for `experiments<-`, which `[[<-`,
`mae[, list()]`, `mae[genes, ]` and `mae[, , k]` all use. MAE sets slots
without running validity, so a validity method alone would miss these.
`sampleMap<-`, `names<-` and `c()` need methods too.

### Errors

Each names the experiment:

- an experiment that isn't an ES object; unknown or repeated `experiments`;
  `parentAssay` without names, or naming others
- a parent's columns and primaries that don't match one to one. MAE allows
  one cell with several columns and one column with several cells. Only the
  parent's columns are checked, so a parent without replicates works
- missing, empty or repeated row names, by features
- no cells or features in common, with how many each parent has
- anything `createSubset()` refuses, such as a name in use

An error leaves the caller's object unchanged.

## Provenance: what this class has to allow for

The records themselves are for #152's spec. This design sets one limit: a
slot on this class alone isn't enough.

- singleCellTK plans to store its data in single-modality ES objects, which
  need records too.
- `mae[["RNA"]]` returns an ES object that knows nothing of the MAE, so
  steps run on it would have nowhere to be recorded.

The suggested split, for #152 to confirm: each ES object keeps the records
of its own steps, this class keeps those of steps across modalities (such
as joint clustering), and one function reads both. Deciding this before
the first release of the class avoids adding a slot to saved objects.

## Not included

- Feature links other than equal row names, such as peak to gene or symbol
  to Ensembl ID. Their subsets wouldn't line up row by row.
- A name under which modalities keep different numbers of cells: ruled out
  by the maintainer.
- Automatic updates of shared subsets.
- Speeding up `mae[, cells]`, which is slow in MAE itself (18 s to keep
  8,000 of 100,000 cells).

## Tests

- Partial overlap in different orders: same cells, same order, right data.
- Three modalities; parents that are nested subsets, made from an altExp,
  or with renamed cells.
- A sampleMap whose primaries differ from the column names, and one where
  equal column names are different cells.
- Features shared by an SCE and a SpatialExperiment.
- Every row of the table under "Staying in step", and every error.
- Every MAE operation that returns an MAE keeps the class and its records,
  `c()` included.
- `saveRDS()` and `updateObject()`.

## Docs

Help pages, NEWS, `_pkgdown.yml`, AGENTS.md (layout and object model), and
an article: safe sampleMaps, subsets of one modality, shared cells, shared
features, and passing a shared subset on to a joint analysis.

## Evidence

Throwaway scripts on 2026-12-30, with small simulated data, ES 1.25.8, MAE
1.38.0 and R 4.6.1:

- ES objects in an MAE keep nested subsets, their own assays and
  reducedDims right through `mae[, cells]`, and their rows right through
  `mae[genes, ]`.
- A prototype of the check gave the results in the table above, apart from
  dropping the shared record when one modality is kept, which it didn't
  cover.
- 35 cells of two runs with shared barcodes became 30 without a sampleMap.

Another coding agent (Antigravity) reviewed an earlier version, with
functions on a plain MAE and no class. Matching by position, the
one-to-one check and leaving out feature link tables come from that
review. It hasn't seen this version.

## Open questions

1. Is a shared subset by features held to the same rule, stopping a change
   that leaves different genes? The spec says yes.
2. Should there be a way to stop sharing a subset but keep it in each
   modality? Without one, it has to be removed and made again.
