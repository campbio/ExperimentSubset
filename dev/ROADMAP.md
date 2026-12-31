# Roadmap

Larger work under consideration, with its design. Nothing here is approved
for implementation until its spec says so. Smaller work is in the
[issues](https://github.com/campbio/ExperimentSubset/issues).

| Order | Topic | Spec | Status | Depends on |
|---|---|---|---|---|
| 1 | Several modalities: a class extending MultiAssayExperiment | [2026-12-30-multiassay-experiment-subset](plans/2026-12-30-multiassay-experiment-subset.md) | Draft spec; waits for the maintainer | None |
| 2 | Provenance records in rmams, and rmams in Bioconductor | [2026-12-30-rmams-records](plans/2026-12-30-rmams-records.md) | Draft spec; waits for the maintainer | None; work in another package |
| 3 | Provenance records for subsets ([#152](https://github.com/campbio/ExperimentSubset/issues/152)) | [2026-12-30-provenance-records](plans/2026-12-30-provenance-records.md) | Draft spec; waits for the maintainer | 2, accepted by Bioconductor |

1 and 2 don't depend on each other, so rmams can be worked on at the same
time.

**Later:** export everything stored to a full
[MAMS](https://github.com/single-cell-mams/mams) description, in rmams.
