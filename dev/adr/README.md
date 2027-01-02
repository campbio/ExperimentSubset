# Architecture Decision Records

Decisions about this package that are hard to reverse, or that a future
contributor would otherwise question and reopen, are recorded here as
numbered ADRs.

## When an ADR is required

Write one before implementing any change that:

- alters the object model (S4 class design, slots, accessor conventions);
- adds, removes, or changes a DESCRIPTION dependency;
- splits, merges, or reorganizes source files;
- changes the public API or breaks backward compatibility;
- changes the build, test, release, or deployment machinery.

Routine choices don't need one: a new plotting argument, a bug fix, a
refactor inside one function, or anything a reviewer could evaluate from the
diff alone. The test is whether someone six months from now would ask "why
is it like this?"

## Process

1. Propose the decision in a GitHub issue.
2. Draft the ADR from `template.md` with status **Proposed**.
3. The maintainer approves it; the status becomes **Accepted** and the ADR
   gets the next number.
4. Implement.

ADRs are append-only. An accepted ADR is never edited or deleted. A later
ADR supersedes it, the old one's status changes to **Superseded by NNNN**,
and both stay in place, because the record of what was decided before, and
why, is the point.

## Index

| # | Title | Status | Date |
|---|---|---|---|
| [0001](0001-use-scrapper-in-tests-and-vignette.md) | Use scrapper in place of deprecated scran and scuttle functions | Accepted | 2026-10-21 |
| [0002](0002-pkgdown-site-on-github-pages.md) | Publish a pkgdown site: release at the root, devel under /dev/ | Accepted | 2026-10-25 |
| [0003](0003-drop-stats-from-suggests.md) | Drop stats from Suggests | Accepted | 2026-10-31 |
| [0004](0004-require-r-4-6.md) | Require R 4.6.0 | Accepted | 2026-11-01 |
| [0005](0005-experimentsubset-class-union.md) | Add an ExperimentSubset class union over the Subset* classes | Accepted | 2026-11-04 |
| [0006](0006-define-subset-methods-in-loops.md) | Define the Subset* methods once, in loops over the classes | Accepted | 2026-11-19 |
| [0007](0007-altexp-subsets.md) | Subsets made from an altExp: an altExpName slot on AssaySubset | Accepted | 2026-11-21 |
| [0008](0008-owns-parent-slot.md) | Subsets that hold their own parent data: an ownsParent slot on AssaySubset | Accepted | 2026-12-12 |
| [0009](0009-own-parent-first.md) | A subset's own parent data is resolved before any name | Accepted | 2026-12-29 |
| [0010](0010-link-coldata-rowdata.md) | A subset's colData and rowData link to its parents | Accepted | 2026-12-31 |
| [0011](0011-owns-rows-slot.md) | Subsets whose rows are their own: an ownsRows slot on AssaySubset | Accepted | 2027-01-01 |
