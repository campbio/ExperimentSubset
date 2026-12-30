# Roadmap

Larger work under consideration, with its design. Nothing here is approved
for implementation until its spec says so. Smaller work is in the
[issues](https://github.com/campbio/ExperimentSubset/issues).

| Topic | Spec | Status | Depends on |
|---|---|---|---|
| Several modalities: a class extending MultiAssayExperiment | [2026-12-30-multiassay-experiment-subset](plans/2026-12-30-multiassay-experiment-subset.md) | Draft spec, reviewed; waits for the maintainer | None |
| Provenance: record parameters and algorithms ([#152](https://github.com/campbio/ExperimentSubset/issues/152)) | [2026-12-30-provenance-records](plans/2026-12-30-provenance-records.md) | Draft spec, reviewed; waits for the maintainer | None |

**Order:** either can go first. Records are kept in `metadata()`, so the
MultiAssayExperiment class needs no slot for them.

**Later:** export everything stored to a full
[MAMS](https://github.com/single-cell-mams/mams) description.
