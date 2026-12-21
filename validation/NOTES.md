# Cross-validation notes

## Tolerance rationale

| quantity | tolerance | why |
|---|---|---|
| per-slice PD / PE profiles (`r_phylo` raw slices) | rtol 1e-8 | fully deterministic arithmetic; residual differences come only from floating-point summation order (sparse product vs per-edge sums) and the 12-digit Newick round-trip of the tree |
| CpD / CpE rates | rtol 1e-4 | the *rate* is the solution of a non-linear optimisation: treesliceR fits `stats::nls` (single start r = 0.2, Gauss-Newton) while phyloslicer uses bounded multi-start least squares. Both converge to the same optimum of the same objective, but to optimiser-tolerance accuracy (~1e-5 relative), so 1e-4 is the appropriate equivalence band |
| pDO / pEO, pBO | follows the rate | derived as `-ln(1 - percentile) / rate` |
| per-slice PB profiles (`r_phylo(index = "PB")`) | rtol 1e-8 | the same deterministic arithmetic as PD/PE, driven by the queen adjacency the generator exports as an input rather than rebuilds from the matrix |
| CpB / CpB_RW rates | rtol 1e-4 | the same optimiser difference as CpD/CpE. Where the two implementations normalise the fitted curve differently (see *Beta-diversity divergences* below) the row is scored twice: once on the shipped profile and once on the reference's own curve, and only the second is allowed to close the gap |
| PB / PB_RW whole-tree totals | rtol 1e-8 | the reference reports them next to its own fit, so they are a deterministic quantity, not an optimiser output |

## Degenerate cases

treesliceR returns `c(NA, NA, NA)` for empty assemblages and lets `nls`
errors abort the whole call. phyloslicer returns `converged=False` with an
explicit `reason` and `NaN` values. The comparator treats an NA on both
sides as agreement and reports NA-pattern differences in the `note` column.

## Beta-diversity divergences

treesliceR's `CpB` pairwise branch builds a `k x P` matrix of per-pair relative
values and then feeds `cumsum()` of it into `nls` together with a length-`k`
`age` vector — dimensionally inconsistent. `CpB_RW`'s pairwise branch instead
averages the per-pair ratios within each slice. PhyloSlicer adopts the pairwise
mean for every component/approach combination (single code path, documented in
the docstring of `indices.api._pb_series`).

In the 2026-09-21 run under R 4.5.3 / ape 5.8-1 / treesliceR 1.1.0, the
Sørensen pairwise branch fails inside its own optimiser with
`task 1 failed - "'qr' and 'y' must have the same number of rows"` (the
per-pair vector at `CpB.R:479` recycled against the slice vector at
`CpB.R:525`), and the pairwise `r_phylo(index = "PB")` output for Sørensen and
turnover comes back as a flattened `k x P` block whose elements are 300 / 750 /
1800 long rather than one 50-slice curve per assemblage. `write_beta_rates()` /
`write_beta_profile()` in the generator refuse those shapes instead of forcing
them into a reference, so the three families are *absent* from
`validation/reference/` and `validation/reference/equivalence_report.csv` carries
them as `no reference` rows.

The second divergence is a normalisation convention: the reference fits
`cumsum(profile) / PB_whole_tree`, whereas PhyloSlicer renormalises the profile
to sum to 1 before fitting (a pinned design decision). On turnover and
nestedness, in both approaches, that costs up to a factor of 1.96 in the fitted
rate. The comparator therefore refits each of those rows on the reference's own
curve (`fit_reference_convention`); the refit reproduces the reference rate, and
the whole-tree `PB` / `PB_RW` column of the same reference file agrees with ours
at 7.2e-13. Such a row documents the normalisation choice, not a difference in
the arithmetic.

> **Multisite neighbourhood size.** The multisite beta *index* grows with
> neighbourhood size because the reference convention sums the shared-term
> component over sites while the turnover components are summed over pairs.
> PhyloSlicer follows that convention deliberately; values from neighbourhoods
> of different sizes must not be compared with one another.

## Current status

- **PD/PE per-slice profiles** (`rPD`/`rPE`): **validated.** The
  2026-09-21 run used R 4.5.3 (`aarch64-apple-darwin20.0.0`), ape 5.8-1 and
  treesliceR 1.1.0. The generated profiles are registered in
  `validation/reference/manifest.txt` (`site-by-slice`, 30 rows × 50 slice
  columns, SHA-256 pinned). `compare.py` reports a maximum relative error of
  **3.396e-11 over 18,000 comparisons** against the 1e-8 deterministic
  tolerance, a 100% pass rate, and **157** bit-for-bit identical cells (the
  `identical_cells` column, counted on the same finite cells over which the
  maximum is taken).
- **CpD / CpE rates**: compared against treesliceR, with a maximum relative
  error of approximately 2e-6 (tolerance 1e-4); the PD and PE *totals* in the
  same files agree to approximately 4e-13. These are the two alpha rate
  families; the beta rate families are `CpB` and `CpB_RW`.
- **CpB, CpB_RW and `r_phylo(index = "PB")`**: **cross-validated where the
  reference can produce a counterpart.** Eleven of the fourteen beta families
  have a registered reference and are scored: the 24 per-slice cumulative-beta
  profile rows agree to **1.08e-09 over 36,000 values** (tolerance 1e-8; 10,244
  of those cells are bit-for-bit identical); the 42 whole-tree `PB`/`PB_RW`
  rows agree to **7.2e-13 over the 1,258 finite values of 1,260 nominal cells**
  (`n` in the equivalence report is nominal; `n_finite` counts cells finite on
  both sides — the two exceptions are the `NA` `PB` entries at site 6 of
  `bd20__clustered__CpB__turnover_multisite.csv` and
  `bd20__clustered__CpB__turnover_pairwise.csv`, NA on both sides and therefore
  never scored); and the 18 verified rate rows agree to **2.88e-06 over 540
  assemblage fits** (tolerance 1e-4). Twenty-four further rate rows (turnover
  and nestedness, both approaches) are recorded as `documented divergence` for
  the normalisation reason above, and 18 rows (three families × six scenarios)
  are recorded as `no reference` because treesliceR 1.1.0 returns nothing
  comparable. None of the three is counted as a pass, and `compare.py --strict`
  fails on all of them.
- **`r_phylo` raw PD/PE/PB profiles**: these are the `:PD` / `:PE` rows of the
  equivalence report and are Python-vs-R comparisons (3.396e-11 maximum relative
  error). `r_phylo(index = "PB")` is compared wherever the reference returns one
  curve per assemblage.
- **`criterion="PD"` (equal-PD slicing)**: **not cross-validated.** The
  generator's guarded `criterion = "PD"` block was run on 2026-09-21 under
  R 4.5.3 / ape 5.8-1 / treesliceR 1.1.0 and failed on all six scenarios
  (18 warnings, no `*__PD.csv` written) with `Error: object 'cutted_tree' not
  found`: `phylo_pieces.R:42` and `:152` branch on `criterion == "pd"` in lower
  case while `CpD`/`CpE`/`r_phylo` document and forward `"PD"`, so no slice is
  computed. Whether the undocumented lower-case spelling should be used is a
  separate decision, and the structural divergence described under *Not covered*
  applies to it too. No numeric claim about equal-PD slicing can be made from
  these references.
- **Pruning path** (matrix missing entire clades): not covered by the current
  validation set; the reference generator guarantees every species occurs at
  least once, so `align_tree_matrix` never triggers pruning.
- **Comparison set**: `{PD, PE, CpD, CpE}` plus the beta set (`CpB`, `CpB_RW`,
  `r_phylo(index = "PB")`) for the families treesliceR can produce. Anything
  outside that set, equal-PD slicing included, has no external reference.

## Not covered by this cross-validation

1. **Three beta families have no external reference**: `CpB`
   `sorensen`/`pairwise`, and `r_phylo(index = "PB")` for
   `sorensen`/`pairwise` and `turnover`/`pairwise`. treesliceR 1.1.0 does not
   return a comparable object for them (see *Beta-diversity divergences*), and
   the generator refuses to write a shape it would have to invent. Statements
   about these three families are internal-consistency results only.
2. **Cumulative-beta references** exist for the families the reference produces.
   `generate_reference.R` calls `CpB`, `CpB_RW` and `r_phylo(index = "PB")` for
   every component-by-approach combination and exports the queen adjacency it
   used as an input (`*__adj.csv`, so the Python side is scored on exactly the
   neighbourhood sets the reference consumed). Of the 126 beta rows in the
   equivalence report, 84 are verified; the three families above produce no
   file, and the four rate families of the normalisation convention are scored
   as divergences rather than passes. The `r_phylo` PD/PE outputs back the
   report's `:PD` / `:PE` rows with a genuine Python-vs-R comparison.
3. **`criterion="PD"` (equal-PD slicing) is not compared.** All six archived
   scenarios run `criterion="my"`. The deviation is deliberate and documented:
   PhyloSlicer counts real active branches, so total PD is conserved even on
   multifurcating trees, whereas the reference hard-codes branch counts
   `2, 3, 4, ...` per depth (`squeeze_root.R:98`, `phylo_pieces.R:159`,
   `nBranch = 2:(length(unique(nodes$YearBegin)) + 1)`) and therefore does not
   conserve total PD on such a tree — e.g. on
   `(((A:2,B:2):1,C:3,D:3,E:3):1,(F:4,G:4):0);` (T = 4, total PD = 23) the
   reference cut points accumulate 13 while PhyloSlicer accumulates 23.
   `validation/r/generate_reference.R` attempts `CpD`/`CpE`/`r_phylo` references
   under `criterion = "PD"` (files suffixed `__PD.csv`), but every call failed
   inside treesliceR with `object 'cutted_tree' not found`, so no `*__PD.csv`
   exists in `validation/reference/`. The archived scenario trees are binary, so
   agreement on them would not validate the multifurcating case where the two
   implementations diverge.
4. **Provenance of `*__rPD.csv` and `*__rPE.csv`.** The reference files were
   generated with `Rscript validation/r/generate_reference.R <dir>` on
   2026-09-21 under R 4.5.3 (`aarch64-apple-darwin20.0.0`), ape 5.8-1 and
   treesliceR 1.1.0. The run reproduces the 21 shared time-criterion files
   byte-for-byte (three Newick trees, six presence matrices and twelve
   `*__CpD.csv` / `*__CpE.csv` files). The profile files are written at
   30 rows × 51 columns (`site_id` + `slice_1..slice_50`, site-by-slice) and
   registered in `validation/reference/manifest.txt` with `status = registered`,
   row/column counts and SHA-256 hashes. The hashes detect after-the-fact edits;
   the recorded generator run establishes that the files match the committed
   script, and each profile's `note` records the run environment.
5. **The pruning path is unit-tested but never exercised by the R comparison**,
   because every fixture matrix contains every tree tip.
6. **NA-pattern agreement on degenerate assemblages** is compared element-wise
   by `validation/compare.py` (`na_pattern_report`), but the six reference
   scenarios contain no empty assemblage: every archived `*__CpD.csv` /
   `*__CpE.csv` is fully finite (0 NaN in `CpD`/`PD`/`pDO` and `CpE`/`PE`/`pEO`),
   so this check is not exercised by the archived reference set.
7. **The R and package versions are recorded, but not checked at run time.**
   `validation/reference/manifest.txt` carries `written_in`, `r_available` and
   `generator_sha256`, and each profile's `note` names R 4.5.3 / ape 5.8-1 /
   treesliceR 1.1.0; the vendored reference's `DESCRIPTION` says `Version:
   1.1.0`. Nothing asserts those versions at run time, so "validated against
   treesliceR 1.1.0" is a documented property of the reference set. The SHA-256
   pins catch a different output through `check_registration`.

A 100% pass rate in this directory therefore means that PhyloSlicer reproduces
the values in the archived `criterion = "my"` reference CSVs to the stated
tolerance, across the four alpha families `{PD, PE, CpD, CpE}` and the eleven
beta families treesliceR can produce, including the per-slice PD/PE profiles.
It does not extend to equal-PD slicing, the pruning path, degenerate-assemblage
NA patterns, or the three beta families in item 1, and the four rate families
of the normalisation convention are reported as divergences rather than passes.

## Reproducibility

`validation/reference/equivalence_report.csv` is a byte function of the reference
directory plus the two Newick/matrix inputs per scenario, and nothing else:

- Re-running `Rscript validation/r/generate_reference.R <dir>` (the 2026-09-21
  run under R 4.5.3 / ape 5.8-1 / treesliceR 1.1.0) rewrites all **105** data
  files of `validation/reference/` byte-for-byte: three trees, six matrices, six
  adjacencies, twelve CpD/CpE rates, twelve rPD/rPE profiles and the beta block
  (CpB, CpB_RW, rPB).
- `compare.py` pins its BLAS thread counts (`OMP_NUM_THREADS` and related
  variables, set before numpy loads) because without the pin the report is not
  byte-reproducible: over consecutive runs, 7 of the 162 rows move in their last
  significant digits (for example, a profile error moving 9.161e-14 →
  9.141e-14 and a fitted rate moving 1.47158405e-06 → 1.47158404e-06) because
  multi-threaded reductions sum in a scheduling-dependent order. No status
  changes, but the documentation quotes those digits, so reproducibility is part
  of the check. `tests/test_validation_chain.py::TestReportDeterminism` runs the
  comparator twice in fresh processes and diffs the bytes.
- Byte identity holds within an interpreter, not across them. In the environment
  with numpy 2.4.4 / scipy 1.17.1 / pandas 3.0.3, all 162 statuses are the same
  and 7 rows move in their last digits; the report's `written_in` field names
  the environment in which the archived figures were produced.