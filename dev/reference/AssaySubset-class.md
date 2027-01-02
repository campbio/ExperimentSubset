# An S4 class to manage subset representation.

Used inside the `Subset*` classes; not for direct use.

## Slots

- `subsetName`:

  `character(1)` Name of the subset.

- `rowIndices`:

  `vector("numeric")` Indices of the rows to include in the subset.

- `colIndices`:

  `vector("numeric")` Indices of the columns to include in the subset.

- `parentAssay`:

  `character(1)` Name of the parent of this subset.

- `internalAssay`:

  `SummarizedExperiment` An internal experiment object to store
  additional subset data.

- `altExpName`:

  `character(1)` or `NULL`. For a subset made with
  `createSubset(altExp =)`, the name of the altExp whose features its
  rows index; `NULL` for other subsets (ADR 0007).

- `ownsParent`:

  `logical(1)`. `TRUE` when the subset stores, as its own assay, the
  data its `parentAssay` names, as that data is gone from where
  `parentAssay` points; `NA` when not recorded (ADR 0008).

- `ownsRows`:

  `logical(1)`. `TRUE` when the rows of a subset made with
  `createSubset(altExp =)` are no longer that altExp's, which is gone,
  but those of `internalAssay`, which stores all that the subset saw of
  it; `rowIndices` are then `1:n` (ADR 0011).
