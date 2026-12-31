# Provenance records in rmams

- **Status:** Draft. Not approved for implementation; see `dev/ROADMAP.md`.
- **Date:** 2026-12-30
- **Package:** [rmams](https://github.com/single-cell-mams/rmams). This
  file moves there when that work starts.
- **Issue:** ExperimentSubset #152
- **Used by:**
  [2026-12-30-provenance-records](2026-12-30-provenance-records.md), the
  ExperimentSubset part.

## Intent

Record how each result in an object was made: the package, version,
function and parameters, and what went in and came out. No Experiment
class does this now. It follows the
[MAMS specification](https://github.com/single-cell-mams/mams/blob/main/specification.md)
(Matrix and Analysis Metadata Standards), so records can be exported and
compared with those from Seurat or AnnData.

**Why in rmams:** singleCellTK, celda or decontX can record their steps
without depending on ExperimentSubset (ES), and the MAMS fields are defined
once, for recording and for export.

**Bioconductor, not CRAN,** because the functions work on Bioconductor
classes. ES can import rmams only once Bioconductor has it, as every
dependency must be on CRAN or Bioconductor.

The work has three parts: get rmams ready, add records, and later export
them.

## Part 1: get rmams ready for Bioconductor

Found by reading and running the code at version 1.0.1. `R CMD check` and
BiocCheck weren't run; they will show more. Posted on 2026-12-31 as rmams
issues [30 to 36](https://github.com/single-cell-mams/rmams/issues), which
have the details and further bugs in the converters and the JSON reader.

| Now | Change |
|---|---|
| Six imports the code never uses: rmdformats, anndata, DropletUtils, scater, AnnotationDbi, org.Hs.eg.db | Remove |
| Three vignettes that need Seurat, Python and several undeclared packages. Bioconductor builds every vignette | One BiocStyle vignette with simulated data. The others become website articles |
| SeuratObject is imported, for the Seurat converter and one call in `check_MAMS()` | Suggests, checked when the converter runs. Replace the call in `check_MAMS()` |
| SummarizedExperiment and yaml are used but not declared | Imports |
| About 145 MB of example data; the limit is 5 MB. `data/` holds 10x folders, not R data | Small simulated data |
| No `biocViews`, `VignetteBuilder` or `BugReports`; knitr and testthat aren't declared | Add |
| `create_FOM_object()` and the class `REC` aren't exported | Export |
| `convert_to_MAMS.R` line 386 has `edge_metric ==` for `<-`. The messages of `check_MAMS()` print the fields and leave them out of the warning | Fix, with a test for each |
| The classes lack fields of the specification, such as `feature_name` and `oid_header` | Add |
| 241 lines use `@` | Accessors. Most are in the generics for single fields, below |
| 89 generics, one or two per field, with names such as `id`, `obs`, `modality` and `filepath` | Keep `fom(mams, id, field)`, `obs(...)` and so on, which already read any field. Stop exporting the generics for single fields, which are likely to clash with other packages |
| The one test file needs Seurat | Tests that run without it |
| Version 1.0.1 | 0.99.0, which a new Bioconductor package needs |

- **Dependencies after this:** methods, S4Vectors, SummarizedExperiment,
  SingleCellExperiment, jsonlite and yaml. That is 18 packages in all, of
  which only yaml is new to ES.
- **Open: git history.** The old data stays in the history (about 150 MB)
  after it is deleted, and probably has to go before submission; ask
  Bioconductor. That means rewriting the history, or starting a new
  repository. The rmams authors decide.

## Part 2: records

### How MAMS splits provenance

- **REC**, a record: `record_id`, `record_package_name`,
  `record_package_version`, `record_function_name`,
  `record_function_parameters`, `record_workflow_link`,
  `record_runtime_start`, `record_runtime_end`, `record_runtime_duration`.
- **FOM, OBS, FEA, ONG, FNG** (matrices, annotations, graphs): each has a
  `record_id` naming the record that made it. A FOM also has `parent_id`
  and `parent_relationship` for what it was made from, and descriptions
  such as `processing`, `analyte`, `modality` and `obs_subset`.

So a record says how, and the matrix says from what.

### Functions

    addRecord(x, packageName, functionName, parameters = list(),
              inputs = NULL, outputs = NULL, ...,
              packageVersion = NULL, workflowLink = NULL,
              runtimeStart = NULL, runtimeEnd = NULL, mamsFields = NULL)

    records(x, ...)                    # a DataFrame, one row per record

    recordRef(type, name, ..., mamsFields = NULL)

    mamsFields(x, type = NULL, name = NULL, ...)
    mamsFields(x, ...) <- value        # a named list

`...` says where in `x`, called a **place**: `altExp = "ADT"` in a
SingleCellExperiment. `records(x)` gives those of every place. Other classes
add their own, such as `subsetName` in ES. A place that `x` doesn't have is
an error, so a misspelled argument is too.

Example:

    sce <- addRecord(sce, packageName = "scater", functionName = "runPCA",
                     parameters = list(ncomponents = 50, seed = 1),
                     inputs = list(assay = "logcounts"),
                     outputs = list(reducedDim = "PCA"),
                     mamsFields = list(processing = "reduction",
                                       parent_relationship = "reduction"))

- **One record per run.** `record_id` is `<function>.<n>`, such as
  `runPCA.1`, unique in all of `x` when it is made. Objects joined later,
  such as the modalities of an MAE, can repeat one; references also say
  where the record is, and export makes ids unique.
- **`inputs` and `outputs`** are lists named by type: `assay`,
  `reducedDim`, `altExp`, `colData`, `rowData`, `colPair`, `rowPair`, or a
  type another class adds. Names are looked up in the place given. All must
  exist when the record is added.
- **`recordRef()`** is for data in another place, such as an altExp's
  assay. The place is given as separate arguments, as assay names can
  contain `/`.
- **`mamsFields` in `addRecord()`** describes the outputs. It applies to
  every output. When outputs differ, give each its own in `recordRef()`.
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
    mamsFields(sce) <- list(dataset_id = "pbmc5k", obs_unit = "cell",
                            analyte = "rna")
    # one matrix
    mamsFields(sce, type = "assay", name = "counts") <-
      list(processing = "counts")
    # an altExp
    mamsFields(sce, altExp = "ADT") <- list(analyte = "protein")

Values are free, as MAMS only suggests them. Names are checked against
MAMS and the kind of data: `edge_metric` only for a graph, for example.
Fields that are worked out, such as `parent_id` and `data_type`, are
refused.

**Fields that describe the whole data set are inherited:** `dataset_id`,
`obs_unit`, `analyte`, `modality`, `feature_name`, `reference_*`,
`oid_header*` and `fid_header*`. A matrix without its own value takes that
of its place, then of the place around it, up to the object. So `analyte`
is given once.

**Fields that describe one matrix are not:** `processing`,
`parent_relationship`, `obs_subset`, `feature_subset`, `edge_metric` and
`metric_type`. Otherwise `counts` would spread to the log counts and PCA. A
`*_description` follows the field it describes.

`addRecord()` writes to the same place, so each value is stored once. A
`recordRef()`'s own fields win over `addRecord()`'s. A new record for the
same output replaces the fields that described the old one.

### Inputs and outputs are fixed when recorded

A name can later mean other data. So `addRecord()` stores, for each input,
the place that holds it and the record that made it, if there is one: its
`record_id`, and where that record is kept. For each output it stores the
place too, as a step can write its result elsewhere. The record that made
an input is looked for in all of `x`. Users give names only.

### Where records are stored

**In `metadata()`, under the name `mamsMetadata`**, as a list of records
and fields. Each part of an object with a `metadata()` that can be reached
from `x`, such as a subset, holds its own; this is called a **store**. An
altExp is a place but not a store: `metadata(sce, altExp =)` fails, so its
records and fields are kept with the object that has it. Each record and
field therefore says its own place.

A store can also hold **carried** records, about data copied in from
another object, with a list of which data here each one made. They are kept
apart so that an earlier step, whose result has the name of other data
here, isn't taken for the one that made it.

- No class changes, and other tools keep them.
- **Weakness:** `metadata(x) <- list(note = "...")` deletes them. A plain
  object can't warn about that; ES does.

A slot was considered. A plain object has no such slot, so the metadata
route would be needed anyway.

### Status

`records()` gives, for each output, `latest` (no newer record names it),
`superseded` or `missing`. This is about records, not data: a PCA that is
replaced without a record still shows `latest`, and the docs say so. A
check on size and type wouldn't help, as a PCA run again with other
settings has the same shape.

### How other packages extend it

`addRecord()`, `records()` and `mamsFields()` are ordinary functions. They
reach the object only through these generics, so a package with its own
class writes methods for those, and rmams needs to know nothing about it:

| Generic | Returns |
|---|---|
| `recordStores(x)` | Every store in `x` |
| `locateData(x, type, name, ...)` | The place that really holds the data, or an error |
| `parentPlace(x, place)` | The place around this one, for inherited fields |
| `recordStore(x, place)`, `recordStore<-` | The stored list for a place: that of the store it is in. By default from `metadata(x, ...)` with the place as arguments, without `altExp` |

Helpers for packages that rename, copy or combine data:

- `renameInStore()`: a name or place changed; updates records and fields.
- `mergeStores()`: joins several, changes repeated ids and every reference
  to them.
- `selectRecords()`: the records of given data, and of the steps before
  them.

These are exported for developers and share one help page.

rmams has methods for SummarizedExperiment and SingleCellExperiment.
**MultiAssayExperiment isn't covered:** it would add 21 packages to the 18.
ES will need it anyway, so its methods go there.

**Tested** with a throwaway prototype: with two methods, ES subsets worked
through an `addRecord()` that knew nothing of subsets. Inputs seen in a
subset were traced to the main object and the record that made them.
Inherited fields and the helpers weren't in it.

## Part 3: export, later

A full MAMS description (FOM, OID, FID, OBS, FEA, ONG, FNG, REC) from what
is stored. `convert_SCE_to_MAMS()` is the start of it, but now it labels
everything `rna`, writes no REC and leaves `parent_id` empty.

The maintainer's rule: everything MAMS needs is stored somewhere and can be
extracted, but nothing is stored twice.

| MAMS field | Source |
|---|---|
| `id`, `class` | Made on export, from the kind, name and place of the data |
| `dataset_id`, `obs_unit`, `analyte` | `mamsFields`, usually for the whole object or altExp |
| `modality` | `mamsFields`, else the name of the altExp, else `analyte` |
| `data_type`, `representation` | The matrix |
| `processing` | `mamsFields` |
| `obs_subset`, `feature_subset` | `mamsFields`, else `full`. For a reducedDim, `feature_subset` is that of its input |
| `record_id` of matrices, annotations and graphs | The outputs of the records. colData and rowData list the records of all their columns |
| `parent_id` | The inputs of its record |
| `parent_relationship`, `*_description` | `mamsFields` |
| `oid_header`, `fid_header` and their delimiters | `mamsFields`, optional |
| `feature_name`, `reference_database`, `reference_database_version`, `reference_organism` | `mamsFields`, optional |
| `edge_metric`, `metric_type` | `mamsFields` of the graph |
| `record_*` | `addRecord()` |
| `filepath`, `accessor`, `oid`, `fid`, `obs`, `fea` (list format only) | Made on export |

## The five data types against MAMS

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

- Reading MAMS files into an object.
- Capturing calls automatically, or running analyses again from records.
- Session information beyond the package version.
- A function that shows the chain of steps behind a result. The stored
  references are enough to add one.
- Ids chosen by the caller, until something imports records.

## Tests

- Every field of a record; short, long and unusual parameters; a tool that
  isn't an R package.
- SummarizedExperiment, SingleCellExperiment, and data in an altExp.
- Inputs, outputs or places that don't exist; a misspelled argument.
- Superseded and missing results; the same function run in two places.
- An output written to another place, then used as an input.
- `mamsFields` for an object, altExp and matrix, and which wins.
- The three helpers, with the same ids in both stores.
- A small class made in the tests, with a place of its own, to show that
  the four generics are enough.
- `saveRDS()`.
- One example mapped by hand to every field in the export table.

## Review

Antigravity reviewed the split. From it: ids unique in the whole object,
outputs that keep their place, altExps that aren't stores, and most of what
Part 1 lists beyond dependencies and size.
