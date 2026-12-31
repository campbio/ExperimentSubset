# A MultiAssayExperiment class for several modalities

- **Status:** Draft. Not approved for implementation; see `dev/ROADMAP.md`.
- **Date:** 2026-12-30
- **Provenance:** #152,
  [2026-12-30-provenance-records](2026-12-30-provenance-records.md).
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
  CUT&RUN.
- A base for storing parameters and algorithm information for
  reproducibility, which no Experiment class does now.

## Decision

Confirmed by the maintainer on 2026-12-30: a class that extends
MultiAssayExperiment (MAE), as the `Subset*` classes extend theirs. Each
modality in it is an ordinary ExperimentSubset (ES) object, so `AssaySubset`
and the five classes don't change.

**Why a class, not functions on a plain MAE:** a class can record which
subsets are shared and refuse a change that would break one. The costs are
small:

- MAE adds two packages to install: itself and BiocBaseUtils.
- A test subclass kept its slot through 13 of 15 MAE operations. The
  others were `as(x, "MultiAssayExperiment")`, where that is expected, and
  `c()` of two MAEs, which needs a method.

## Design

### Class

    MultiAssayExperimentSubset
      contains: MultiAssayExperiment
      slot sharedSubsets: a DataFrame with one row per shared subset:
        subsetName, by ("cells" or "features") and experiments (a
        CharacterList)

A shared name is used once in the object, so it always means one set of
experiments. A validity method checks the table and that the subsets match.

**Name:** the maintainer's suggestion. It follows the `ExperimentSubset()`
constructor, not the `Subset*Experiment` classes. The class differs from
those: it has no `subsets` slot and holds ES objects. So it is **not** in
the `ExperimentSubset` union, whose members all have subsets of their own,
and a test requires every class called `Subset*` to be in that union.
`is(x, "ExperimentSubset")` is `FALSE`, and the docs say so.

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

Cells and features are identified by the names in the main object (or
altExp), found by position with `.indicesIn()`. A subset's own names, which
`subsetColnames<-` and `subsetRownames<-` can change, are only labels.

Other functions:

- `sharedSubsets(x)`: a table of shared subsets and their experiments.
- `removeSubset(x, subsetName)`: removes a shared subset from all its
  experiments, with `dependents` as now. If that would also remove another
  shared subset from only some of its experiments, it stops. One removed
  from all of them is dropped from `sharedSubsets` too.
- `unshareSubset(x, subsetName)`: keeps the subsets and their results, but
  no longer holds them to the same cells or features.
- `getSubsetExperiment(x, subsetName)`: a plain MAE of the shared subset's
  experiments, for joint analysis in other packages. Its sampleMap has only
  their cells, under the names the subsets give them.

All are S4 methods for this class. `createSharedSubset()`,
`sharedSubsets()` and `unshareSubset()` are new generics.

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
| Changing the sampleMap so other cells are paired | Stops |
| Dropping one of three modalities | Allowed; still shared by the other two |
| Keeping one modality | Allowed; the subset is no longer shared |

The message names the subset and experiments, and says to use
`unshareSubset()` or `removeSubset()` first. Stopping matches the default
of `dependents`.

Nothing is recomputed automatically: a shared subset can hold results,
such as a PCA, that new cells would make wrong.

The check goes in a method for `experiments<-`, which `[[<-`,
`mae[, list()]`, `mae[genes, ]` and `mae[, , k]` all use. MAE sets slots
without running validity, so a validity method alone would miss these.
Other methods needed:

- `sampleMap<-`: the same check.
- `names<-`: renames the experiments in `sharedSubsets`, and refuses names
  that are missing or repeated.
- `c()`: keeps the class, turns added experiments into ES objects as the
  constructor does, and stops if both objects share a subset name.
- `mergeReplicates()`: stops with a clear message if an experiment has
  subsets. Now it fails with "'nrow' of 'int_colData' not equal to
  'ncol(object)'".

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

## Data types

Each fits an existing class, so no new kind of experiment is needed. Tested
together in one MAE on small data.

| Data | Experiment | Notes |
|---|---|---|
| scRNA-seq | SingleCellExperiment | |
| CITE-seq | RNA and ADT as two experiments | An altExp still works when both have exactly the same cells |
| scATAC-seq | SingleCellExperiment with peaks as `rowRanges` | Subsets keep the ranges |
| Methylation | One experiment with two assays, `methylated` and `coverage` | A subset sees both, whichever it was made from. A methylation level can be a subset's own assay, `NaN` where there is no coverage |
| CUT&RUN | One experiment per mark, such as `H3K27me3` | Marks can be measured in the same or different cells |
| Gene-level matrix of any of the last three | An experiment of its own, such as `ATACgene`, beside the peaks or sites | Counts summed over promoters or whole gene bodies, or gene activity; rows named by gene |

**Linking by features:**

- **By gene, the usual way:** RNA, a Xenium panel and the gene-level
  matrices of ATAC, methylation and CUT&RUN share gene names, so
  `by = "features"` works across all of them. Tested with four modalities,
  in different cells and gene orders.
- The gene-level matrix is a separate experiment because its rows differ
  from the peaks'. The two have the same cells, so they can also share a
  subset by cells.
- All must use the same kind of name (symbols or Ensembl IDs), each once.
- For methylation, sum `methylated` and `coverage` over the region, then
  work out the level. Averaging the levels of sites gives another answer.
- **By region:** peaks or sites themselves can be shared when counted over
  the same regions, such as fixed windows with the same names. Peaks called
  separately have no names in common, even where they overlap. The error
  says so when both have ranges, and suggests gene-level matrices or common
  regions.
- Making gene-level matrices is left to other packages; the article shows
  it. Which peak belongs to which gene is not stored; see Not included.

**Large data:** methylation can have millions of rows. A subset of the
cells of 2 million rows took 0.04 s and added almost nothing to the saved
file. Delayed assays stay delayed. Fragment files aren't stored; their path
can go in `metadata()`.

**`mae[ranges, ]`** with a GRanges keeps the overlapping rows of modalities
that have ranges, but leaves RNA and ADT with none. A subset shared by
cells still has the same cells, so this isn't stopped. That is MAE's own
behavior; the docs warn about it.

## Provenance

Records and descriptions are kept in `metadata()`: each modality's in its ES
object, and those of steps across modalities, such as joint clustering, in
the MAE's. The functions come from rmams
([spec](2026-12-30-rmams-records.md)); the methods for this class are in the
#152 spec. So this class needs no second slot, and is built first.

## Not included

- Feature links other than equal row names, such as overlapping peaks, peak
  to gene, or symbol to Ensembl ID. Their subsets wouldn't line up row by
  row.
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
- The five data types in one object: ranges, paired methylation assays and
  delayed assays kept by subsets.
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

- Of nine other MAE functions tried against that prototype, only
  `sampleMap<-` broke a shared subset: `colData<-`, `colnames<-`,
  `names<-`, `renamePrimary()`, `renameColname()` and repeated cells in
  `mae[, cells]` all kept it matched.

Antigravity reviewed an earlier version without a class, and this one.
From it: matching by position, the one-to-one check, what happens to a
subset shared by three modalities, removing parents of shared subsets, and
`unshareSubset()`.

## Proposed answers to earlier open questions

1. Shared features follow the same rule as shared cells: a change that
   leaves different genes stops.
2. `unshareSubset()` stops sharing without losing results.
