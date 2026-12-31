# Provenance records in ExperimentSubset

- **Status:** Draft. Not approved for implementation; see `dev/ROADMAP.md`.
- **Date:** 2026-12-30
- **Issue:** #152
- **Needs:** rmams in Bioconductor, with the functions in
  [2026-12-30-rmams-records](2026-12-30-rmams-records.md). Read that first:
  it covers `addRecord()`, `records()`, `recordRef()`, `mamsFields()`, what
  a record holds and how MAMS describes it.
- **ADR:** needed before implementation, for the new dependency and where
  records are stored.

## Intent

Make rmams' records work for ExperimentSubset (ES) objects: for each
subset, for the data it stores and the data it sees from its parent, and
right after subsets are changed. rmams knows nothing about subsets.

It covers the five ES classes and the planned `MultiAssayExperimentSubset`
([spec](2026-12-30-multiassay-experiment-subset.md)).

## Design

### Use

ES adds one place, `subsetName`, and one type of data, `subset`:

    es <- addRecord(es, packageName = "scater", functionName = "runPCA",
                    parameters = list(ncomponents = 50, seed = 1),
                    subsetName = "clean",
                    inputs = list(assay = "lognormalized"),
                    outputs = list(reducedDim = "PCA"))

    # an input in another subset
    recordRef("assay", "decontaminated", subsetName = "all")

`addRecord()` and the others are rmams functions. ES imports rmams and
exports them again, so users need only load ES.

### Methods

| rmams generic | What the ES methods do |
|---|---|
| `recordStores()` | The main object and every subset |
| `locateData()` | For an assay in a subset, the main object, altExp or subset up the chain that stores it, from `.assayOwners()`; for an altExp's assay seen in a subset, whichever stores that. A colData or rowData column seen from the main object is the main object's |
| `parentPlace()` | The next subset up the chain, then the main object. For a subset whose features come from an altExp (`createSubset(altExp =)`), the altExp comes next, not the subset it was made from, whose `analyte` may be another |
| `recordStore()` | Nothing new: `metadata(x, subsetName =)` already reads and sets a subset's metadata |

**Why inputs need `locateData()`:** once subset `clean` stores its own
`counts` with `unlink`, the `counts` it sees is no longer the main object's,
which an earlier step used. Tested. The record keeps the place that held it
when the step ran.

### Keeping records right

- **Renamed assays:** records and fields follow, in every subset, where
  subsets' parents already do (`.followAssayRenames()`).
- **Removing a subset** removes its records. With `dependents = "keep"`,
  each subset kept takes the records of the data it now stores, and of the
  steps before those, but no others.
- **Combining:** `cbind()`/`rbind()` keep one entry per object, and
  `combineCols()`/`combineRows()` lose its name (tested). The package's
  combine code merges them with `mergeStores()`.
- **`es[i, j]`** keeps records. They describe the run, not the cells left.
- **`metadata<-`** that drops records gives a warning saying how many.

### Working on a plain object

This is #152's first question. `getSubsetExperiment()` gives a plain object
to run other tools on, and `setSubsetExperiment()` puts it back. The
metadata survives both, but not its meaning (tested):

- The plain object has the main object's `logcounts`, but not the record
  that made it.
- A record made there says its input is in "the main object", meaning the
  plain one. Put back, that names the ES's main object, which may not have
  it.

So:

- **`getSubsetExperiment()`** gives the plain object the records of all the
  data it has, of every type, and of the steps before. They are kept apart
  as carried records, with their original places and a list of which data
  each made. This follows `.tagParentColumns()`, which marks columns that
  come from the main object.
- **`setSubsetExperiment()`** leaves out all carried records and adds the
  others to the subset. An id already used is changed, along with every
  reference to it. Fields that weren't changed are left out too.
- **The place of each input** of an added record depends on what made it.
  An `altExp` in it is always kept:
  - a carried record: that record's original place
  - an added record: the subset
  - no record: looked up from the subset, before the new data is stored. If
    it isn't there, the subset

Tested with a prototype, for steps that:

- overwrite an assay they used;
- use an assay deleted before the object is put back;
- repeat a call already recorded on the main object, which comparing
  records by content would have lost;
- use an assay the subset had replaced without a record, when an earlier
  step made one of the same name;
- use an altExp.

One case can't be caught: an assay replaced on the plain object without a
record is taken for the original.

### Not recorded automatically

#152 suggests that `createSubset()` add a record. Left out, as agreed: a
time stamp would make otherwise equal objects differ, and the parent, rows
and columns are already in the object. What is missing is why the cells were
chosen, which only the user knows:

    es <- addRecord(es, packageName = "scuttle",
                    functionName = "perCellQCFilters",
                    parameters = list(mitoPercent = 15),
                    outputs = list(subset = "clean"))

So the time and package version of a `createSubset()` call stay unknown
unless the user records them.

### Fields that subsets answer

Worked out on export, never stored. These replace the sources in rmams'
table for data in a subset:

| MAMS field | Source |
|---|---|
| `obs_subset`, `feature_subset` | `mamsFields`, else the nearest subset up the chain that cut the columns, or the rows; `full` if none did. For a reducedDim, `feature_subset` is still that of its input |
| `parent_id` of a subset | Its parent |
| `parent_relationship` of a subset | `subset` |

### Several modalities

`MultiAssayExperimentSubset` adds the place `experiment`, which can be
combined with the others. A step across modalities:

    inputs = list(recordRef("reducedDim", "PCA", experiment = "RNA"),
                  recordRef("reducedDim", "PCA", experiment = "ADT",
                            subsetName = "both"))

- Its `recordStore()` keeps each modality's records in that modality, and
  those of steps across modalities in its own `metadata()`.
- Inherited fields go from a modality to the whole object. `modality` is
  the experiment's name if not given.
- `mamsFields(mae, experiment = "ADT")` sees fields set on the whole object,
  such as `dataset_id`. `mamsFields(mae[["ADT"]])` doesn't.
- `mae[["RNA"]]` can't see the other modalities, so two can both have
  `runPCA.1`. References keep where a record is, which tells them apart
  (tested). Export makes the ids unique.
- Renaming an experiment updates the records. Renaming an assay inside
  `mae[["RNA"]]` doesn't update those of joint steps, as that object
  doesn't know it is part of another. They keep the old name.
- The methods are for `MultiAssayExperiment`, so they also work on the plain
  one that `getSubsetExperiment()` returns for joint analysis. It isn't put
  back, so a joint step's record is added to the original object.

## Not included

Everything the rmams spec leaves out, and a slot for records. As callers
only use the functions, a slot could replace `metadata()` later.

## Tests

- Main object, subset, nested subset, a subset made from an altExp, and
  `MultiAssayExperimentSubset`.
- An input that is unlinked later still leads to the data that was used.
- Out through `getSubsetExperiment()` and back: with no steps, the records
  are as they were; with steps, right places and nothing lost or twice, for
  each case under "Working on a plain object".
- A joint step that writes into a modality, then a step that uses it.
- Renamed assays, removed subsets, `dependents = "keep"`.
- The warning when `metadata<-` drops records or fields.
- `cbind()`, `rbind()`, `combineCols()`, `combineRows()` with the same ids
  in both objects; `saveRDS()`.
- `mamsFields` for a subset, and which wins along a chain.
- An example with subsets mapped by hand to every MAMS field.

## Docs

A help page for the ES places, NEWS, `_pkgdown.yml`, AGENTS.md, and a
section in the workflow article.

## Decided by the maintainer (2026-12-30)

- Start with `metadata()`; no slot.
- No duplicate storage: `createSubset()` adds no record.
- Export to MAMS is a future direction, but what it needs must be stored.
- The functions go in rmams, which is made ready for Bioconductor. This
  spec keeps what depends on subsets.

## Review

Antigravity reviewed the split. From it: marking carried records, the three
rules for inputs, the altExp rule in `parentPlace()`, and methods for a
plain MultiAssayExperiment.
