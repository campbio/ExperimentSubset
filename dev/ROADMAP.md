# Roadmap

Larger work under consideration, with its design. Nothing here is approved
for implementation until its spec says so. Smaller work is in the
[issues](https://github.com/campbio/ExperimentSubset/issues).

| Order | Topic | Spec | Status | Depends on |
|---|---|---|---|---|
| 1 | Link colData and rowData to parents ([#50](https://github.com/campbio/ExperimentSubset/issues/50)) | [2026-12-31-link-coldata-rowdata](plans/2026-12-31-link-coldata-rowdata.md) | Spec approved 2026-12-31; in progress | None |
| 2 | Several modalities: a class extending MultiAssayExperiment | [2026-12-30-multiassay-experiment-subset](plans/2026-12-30-multiassay-experiment-subset.md) | Draft spec; waits for the maintainer | None |
| 3 | Provenance records in rmams, and rmams in Bioconductor | [2026-12-30-rmams-records](plans/2026-12-30-rmams-records.md) | Draft spec; waits for the maintainer | None; work in another package |
| 4 | Provenance records for subsets ([#152](https://github.com/campbio/ExperimentSubset/issues/152)) | [2026-12-30-provenance-records](plans/2026-12-30-provenance-records.md) | Draft spec; waits for the maintainer | 1, and 3 accepted by Bioconductor |

1 is first because it fixes a loss of data: `setSubsetExperiment()` drops new
values of a linked column with no message. 3 is work in rmams and depends on
neither 1 nor 2, so it can go on at the same time.

**Later:** export everything stored to a full
[MAMS](https://github.com/single-cell-mams/mams) description, in rmams.
