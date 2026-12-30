# Provenance records that follow MAMS

- **Status:** Draft. Not approved for implementation; see `dev/ROADMAP.md`.
- **Date:** 2026-12-30
- **Issue:** #152
- **ADR:** needed before implementation (where records are stored, and the
  new API).

## Intent

Record how each result in an object was made: the package, version,
function and parameters, and what went in and came out. No Experiment
class does this now. It follows the
[MAMS specification](https://github.com/single-cell-mams/mams/blob/main/specification.md)
(Matrix and Analysis Metadata Standards), so records can be exported and
compared with those from Seurat or AnnData.

It must work for:

- the five ExperimentSubset (ES) classes and their subsets;
- a plain SingleCellExperiment, as `getSubsetExperiment()` returns one and
  singleCellTK will keep using them;
- the planned `MultiAssayExperimentSubset`
  ([spec](2026-12-30-multiassay-experiment-subset.md)), for each modality
  and for steps across modalities.

## How MAMS splits provenance

- **REC**, a record: `record_id`, `record_package_name`,
  `record_package_version`, `record_function_name`,
  `record_function_parameters`, `record_workflow_link`,
  `record_runtime_start`, `record_runtime_end`, `record_runtime_duration`.
- **FOM, OBS, FEA, ONG, FNG** (matrices, annotations, graphs): each has a
  `record_id` naming the record that made it. A FOM also has `parent_id`
  and `parent_relationship` for what it was made from, and descriptions
  such as `processing`, `analyte`, `modality` and `obs_subset`.

So a record says how, and the matrix says from what. An ES object already
knows much of the second part: `obs_subset`, `feature_subset`,
`parent_id` of a subset, `data_type`, `representation`. Those are worked
out on export, never stored twice.

The rmams package has classes for these, but can't be a dependency: it
isn't on CRAN or Bioconductor, and imports SeuratObject, anndata and
org.Hs.eg.db. We use the field names and the list layout instead.

## Design

### Functions

    addRecord(x, packageName, functionName, parameters = list(),
              inputs = NULL, outputs = NULL, subsetName = NULL,
              packageVersion = NULL, workflowLink = NULL,
              runtimeStart = NULL, runtimeEnd = NULL, mamsFields = NULL)

    records(x, subsetName = NULL)      # a DataFrame, one row per record

    recordRef(type, name, subsetName = NULL, altExp = NULL,
              experiment = NULL, mamsFields = NULL)

Example:

    es <- addRecord(es, packageName = "scater", functionName = "runPCA",
                    parameters = list(ncomponents = 50, seed = 1),
                    subsetName = "clean",
                    inputs = list(assay = "lognormalized"),
                    outputs = list(reducedDim = "PCA"),
                    mamsFields = list(processing = "reduction",
                                      parent_relationship = "reduction"))

- **One record per run.** `record_id` is made unique, as
  `<function>.<n>`, such as `runPCA.1`.
- **`inputs` and `outputs`** are lists named by type: `assay`,
  `reducedDim`, `altExp`, `colData`, `rowData`, `colPair`, `rowPair` or
  `subset`. Names are looked up where the step ran: `subsetName`, or the
  main object. All must exist when the record is added.
- **`recordRef()`** is for data anywhere else: another subset, an assay of
  an altExp, or another modality. Parts are separate arguments, as assay
  names can contain `/`. A joint step across modalities:

      inputs = list(recordRef("reducedDim", "PCA", experiment = "RNA"),
                    recordRef("reducedDim", "PCA", experiment = "ADT"))

- **`mamsFields`** holds what can't be worked out from the object:
  `processing`, `parent_relationship`, `analyte`, `edge_metric`,
  `metric_type` and so on. Names are checked against MAMS; values are
  free. It applies to every output. When outputs differ, give each its own
  in `recordRef()`.
- **`packageVersion`** defaults to the installed version. For a tool that
  isn't an installed R package, such as Cell Ranger, it must be given.
- **Parameters** are kept as they are when short: atomic, up to 100
  values. Others, such as a reference matrix or a function, are replaced
  by a description ("dgCMatrix, 2000 x 5000").
- **Random seed:** MAMS has no field for it, so it goes in `parameters`.
- **Times** are ISO 8601. The duration is worked out from start and end.

No installed Bioconductor package exports `addRecord` or `records`.

### Inputs are fixed when recorded

A name can later mean other data. Tested: once subset `clean` stores its
own `counts` with `unlink`, the `counts` it sees is no longer the main
object's, which an earlier step used. So `addRecord()` stores, for each
input, which object holds it (main, a subset, an altExp, a modality) and
the `record_id` that made it, if there is one. Users give names only.

### Where records are stored

**In `metadata()`, under the name `mamsRecords`.** A subset's records are
in that subset's metadata, the main object's in its own, and those of
steps across modalities in the MAE's. Records about an altExp are kept
with the object or subset that has it, not in the altExp. `records(x)`
gathers them all.

- One way works for ES objects, plain objects and MAEs.
- Records made on `getSubsetExperiment()`'s result come back with
  `setSubsetExperiment()`. Tested; this is #152's first question.
- Neither the classes nor saved objects change, and the MAE class needs no
  second slot.
- **Weakness:** `metadata(x) <- list(note = "...")`, which our own help
  page shows, deletes them. On ES objects and the MAE class, that gives a
  warning naming how many records are lost. On a plain object it can't.

**Alternative: a slot**, the maintainer's first idea. It can be validated
and isn't deleted by accident. Not proposed, because:

- a plain object has no such slot, so tools that run on one need the
  metadata route anyway, with code to move records between the two;
- `as(x, "SingleCellExperiment")` would drop them;
- it changes five classes, and the MAE class.

As callers only use the functions, a slot could replace this later.

### Keeping records right

- **Status, for each output:** `latest` (no newer record names it),
  `superseded` or `missing`. This is about records, not data: a PCA that
  is replaced without a record still shows `latest`, and the docs say so.
  A check on size and type wouldn't help, as a PCA run again with other
  settings has the same shape.
- **Renamed assays** in an ES object: records follow, where subsets'
  parents already do (`.followAssayRenames()`).
- **Removing a subset** removes its records. With `dependents = "keep"`,
  each subset kept takes the records of the data it now stores, and of the
  steps before those, but no others.
- **Combining:** `cbind()`/`rbind()` keep one entry per object, and
  `combineCols()`/`combineRows()` lose its name (tested). The package's
  combine code merges them. Two objects can both have `runPCA.1`, so
  repeated ids are changed, along with every reference to them.
- **`es[i, j]`** keeps records. They describe the run, not the cells left.

### Not recorded automatically

#152 suggests that `createSubset()` add a record. Left out: a time stamp
would make otherwise equal objects differ, and the parent, rows and
columns are already in the object. What is missing is why the cells were
chosen, which only the user knows:

    es <- addRecord(es, packageName = "scuttle",
                    functionName = "perCellQCFilters",
                    parameters = list(mitoPercent = 15),
                    outputs = list(subset = "clean"))

### Export comes later

A function that writes the full MAMS list (FOM, OID, FID, OBS, FEA, ONG,
FNG, REC) waits until the MAE class is settled. To be sure the stored
records are enough for it, one test maps a small example to MAMS by hand:
a subset, an assay, a reducedDim, colData, a graph and a step across
modalities.

## Several modalities

The planned data types against MAMS's suggested values:

| Data | `analyte` | Fits? |
|---|---|---|
| scRNA-seq | `rna` | Yes |
| CITE-seq | `rna` and `protein` | Yes |
| scATAC-seq | `chromatin` | Yes ("open chromatin regions") |
| Single-cell methylation | `methylation` | Yes, but `processing` has no value for methylated counts, coverage or methylation level |
| Single-cell CUT&RUN | none | No: it measures histone marks or bound proteins, not open chromatin |

MAMS values are suggestions, so other values are allowed. Adding values for
the last two to MAMS itself would be better than inventing them here.

## Not included

- Exporting to MAMS, or reading MAMS files into an object.
- Capturing calls automatically, or running analyses again from records.
- Session information beyond the package version.
- A function that shows the chain of steps behind a result. The stored
  references are enough to add one.
- Ids chosen by the caller, until something imports records.

## Tests

- Every field of a record; short, long and unusual parameters; a tool that
  isn't an R package.
- Main object, subset, altExp, plain SCE and MAE.
- An input that is unlinked later still leads to the data that was used.
- Round trip through `getSubsetExperiment()` and `setSubsetExperiment()`.
- Superseded, renamed and missing results; `dependents = "keep"`.
- The warning when `metadata<-` drops records.
- `cbind()`, `rbind()`, `combineCols()`, `combineRows()` with the same ids
  in both objects; `saveRDS()`.
- The example mapped to MAMS by hand.

## Review

Antigravity reviewed this in two rounds and has no blockers left. From it:
fixing inputs when recorded, `recordRef()`, `mamsFields`, which records
kept subsets take, changing repeated ids, and leaving export for later.
Not taken: a check on the size and type of results.

## Open questions

1. `metadata()`, as proposed, or a slot?
2. Is it right that `createSubset()` adds no record?
3. Can export to MAMS wait for a second version?
4. Should values for methylation and CUT&RUN be proposed to MAMS?
