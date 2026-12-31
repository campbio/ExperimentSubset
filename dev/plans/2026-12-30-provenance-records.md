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

    mamsFields(x, type = NULL, name = NULL, subsetName = NULL,
               altExp = NULL)
    mamsFields(x, ...) <- value        # a named list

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

- **`mamsFields` in `addRecord()`** describes the outputs; see below. It
  applies to every output. When outputs differ, give each its own in
  `recordRef()`.
- **`packageVersion`** defaults to the installed version. For a tool that
  isn't an installed R package, such as Cell Ranger, it must be given.
- **Parameters** are kept as they are when short: atomic, up to 100
  values. Others, such as a reference matrix or a function, are replaced
  by a description ("dgCMatrix, 2000 x 5000").
- **Random seed:** goes in `parameters`, as agreed; MAMS has no field for it.
- **Times** are ISO 8601. The duration is worked out from start and end.

- **Gene-level matrices**, such as ATAC peaks summed over promoters: the
  input is the peak matrix, `parent_relationship` is `aggregation`, and the
  region (promoter or gene body, and its size) goes in `parameters`. When
  they are counted from a fragment file, which isn't in the object, the
  file's path goes in `parameters` too.

No installed Bioconductor package exports `addRecord` or `records`.

### Describing matrices that no step made

Raw counts read into an object have no record, but MAMS needs their
`analyte`, `obs_unit` and `processing`. `mamsFields<-` stores what can't be
worked out, for the whole object or one part of it:

    # the whole object
    mamsFields(es) <- list(dataset_id = "pbmc5k", obs_unit = "cell",
                           analyte = "rna")
    # one matrix
    mamsFields(es, type = "assay", name = "counts") <-
      list(processing = "counts")
    # an altExp
    mamsFields(es, altExp = "ADT") <- list(analyte = "protein")

Values are free, as MAMS only suggests them. Names are checked against
MAMS and the kind of data: `edge_metric` only for a graph, for example.
Fields that are worked out, such as `parent_id` and `data_type`, are
refused.

**Fields that describe the whole data set are inherited:** `dataset_id`,
`obs_unit`, `analyte`, `modality`, `feature_name`, `reference_*`,
`oid_header*` and `fid_header*`. A matrix without its own value takes that
of its subset, then the altExp, the object, and the MAE. So `analyte` is
given once.

**Fields that describe one matrix or subset are not:** `processing`,
`parent_relationship`, `obs_subset`, `feature_subset`, `edge_metric` and
`metric_type`. Otherwise `counts` would spread to the log counts and PCA. A
`*_description` follows the field it describes.

`addRecord()` writes to the same place, so each value is stored once. A
`recordRef()`'s own fields win over `addRecord()`'s. A new record for the
same output replaces the fields that described the old one.

For one modality of an MAE, set them on it:
`mamsFields(mae[["ADT"]]) <- list(analyte = "protein")`. `mae[["ADT"]]`
can't see fields set on the MAE, such as `dataset_id`, so those are only
added on export.

### Where each MAMS field comes from

The maintainer's rule: everything MAMS needs is stored somewhere and can be
extracted, but nothing is stored twice.

| MAMS field | Source |
|---|---|
| `id`, `class` | Made on export, from the kind and name of the data and its subset, altExp and modality |
| `dataset_id`, `obs_unit`, `analyte` | `mamsFields`, usually for the whole object or altExp |
| `modality` | `mamsFields`, else the name of the experiment in the MAE or of the altExp, else `analyte` |
| `data_type`, `representation` | The matrix |
| `processing` | `mamsFields` |
| `obs_subset`, `feature_subset` | `mamsFields`, else the nearest subset up the chain that cut the columns, or the rows; `full` if none did. For a reducedDim, `feature_subset` is that of its input |
| `record_id` of matrices, annotations and graphs | The outputs of the records. colData and rowData list the records of all their columns |
| `parent_id` | A subset's parent; for other data, the inputs of its record |
| `parent_relationship` | `subset` for a subset; else `mamsFields` |
| `*_description` | `mamsFields`, optional |
| `oid_header`, `fid_header` and their delimiters | `mamsFields`, optional |
| `feature_name`, `reference_database`, `reference_database_version`, `reference_organism` | `mamsFields`, optional |
| `edge_metric`, `metric_type` | `mamsFields` of the graph |
| `record_*` | `addRecord()` |
| `filepath`, `accessor`, `oid`, `fid`, `obs`, `fea` (list format only) | Made on export |

**What stays unknown** unless the user records it: the time and package
version of a `createSubset()` call. The subset is fully defined by its
parent, rows and columns, which are stored.

### Inputs are fixed when recorded

A name can later mean other data. Tested: once subset `clean` stores its
own `counts` with `unlink`, the `counts` it sees is no longer the main
object's, which an earlier step used. So `addRecord()` stores, for each
input, which object holds it (main, a subset, an altExp, a modality) and
the `record_id` that made it, if there is one. Users give names only.

### Where records are stored

**In `metadata()`, under the name `mamsMetadata`**, as a list of records
and fields. The maintainer agreed to start this way. A subset's records are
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
- **Renamed assays** in an ES object: records and fields follow, where subsets'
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

#152 suggests that `createSubset()` add a record. Left out, as agreed: a
time stamp would make otherwise equal objects differ, and the parent, rows
and columns are already in the object. What is missing is why the cells were
chosen, which only the user knows:

    es <- addRecord(es, packageName = "scuttle",
                    functionName = "perCellQCFilters",
                    parameters = list(mitoPercent = 15),
                    outputs = list(subset = "clean"))

### Export comes later

A function that writes the full MAMS list (FOM, OID, FID, OBS, FEA, ONG,
FNG, REC) is a future direction. To be sure that what is stored is enough,
one test maps a small example to every field in the table above by hand:
raw counts, a subset, an assay, a reducedDim, colData, a graph and a step
across modalities.

## Several modalities

The planned data types against MAMS's suggested values:

| Data | `analyte` | Fits? |
|---|---|---|
| scRNA-seq | `rna` | Yes |
| CITE-seq | `rna` and `protein` | Yes |
| scATAC-seq | `chromatin` | Yes ("open chromatin regions") |
| Single-cell methylation | `methylation` | Yes, but `processing` has no value for methylated counts, coverage or methylation level |
| Single-cell CUT&RUN | none | No: it measures histone marks or bound proteins, not open chromatin |

The gaps are proposed to MAMS as
[mams#1](https://github.com/single-cell-mams/mams/issues/1) (CUT&RUN) and
[mams#2](https://github.com/single-cell-mams/mams/issues/2) (methylation).
Until they are settled, any value can be stored.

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
- The warning when `metadata<-` drops records or fields.
- `cbind()`, `rbind()`, `combineCols()`, `combineRows()` with the same ids
  in both objects; `saveRDS()`.
- `mamsFields` for an object, altExp, subset and matrix, and which wins.
- The example mapped to MAMS by hand, for every field in the table.

## Review

Antigravity reviewed this in several rounds. From it: which fields are
inherited,
fixing inputs when recorded, `recordRef()`, `mamsFields`, which records
kept subsets take, changing repeated ids, and leaving export for later.
Not taken: a check on the size and type of results.

## Decided by the maintainer (2026-12-30)

- Start with `metadata()`; no slot.
- No duplicate storage: `createSubset()` adds no record.
- Export to MAMS is a future direction, but what it needs must be stored.
