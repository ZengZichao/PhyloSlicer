# PhyloSlicer

[English](README.md) | [简体中文](README_CN.md)

[![tests](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/tests.yml/badge.svg)](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/tests.yml)
[![CodeQL](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/codeql.yml/badge.svg)](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/codeql.yml)
[![build](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/build.yml/badge.svg)](https://github.com/ZengZichao/PhyloSlicer/actions/workflows/build.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23451546.svg)](https://doi.org/10.5281/zenodo.23451546)
[![PyPI](https://img.shields.io/pypi/v/phyloslicer.svg)](https://pypi.org/project/phyloslicer/)
[![Python](https://img.shields.io/pypi/pyversions/phyloslicer)](https://pypi.org/project/phyloslicer/)
[![License: BSD-3-Clause](https://img.shields.io/badge/License-BSD--3--Clause-blue.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0000--0001--6553--970X-a6ce39?logo=orcid&logoColor=white)](https://orcid.org/0000-0001-6553-970X)

**Temporal slicing of phylogenies and cumulative-diversity rate analysis for macroecology in Python.**

Version 0.1.1 · BSD-3-Clause · Python ≥ 3.10

Repository: <https://github.com/ZengZichao/PhyloSlicer>

PyPI: <https://pypi.org/project/phyloslicer/>

## Overview

PhyloSlicer is an independent, vectorised Python implementation of the
"slice phylogenies to infer phylogenetic patterns over evolutionary time"
paradigm introduced by **treesliceR** (Araujo et al. 2025, *Ecography* 2025,
e07364, <https://doi.org/10.1111/ecog.07364>), extended with posterior-tree
uncertainty quantification, robust fitting diagnostics, spatial workflow
helpers and a command-line interface.

Slicing is represented as a single `E × k` interval-intersection contribution
matrix rather than `k` complete tree copies. Benchmark protocols, measurement
conditions and the archived tables behind quoted speed-ups are documented in
[`benchmarks/README.md`](benchmarks/README.md).

### Key features

1. **Array-based slicing** — slicing is expressed as an interval-intersection
   contribution matrix (`C[e, j] = max(0, min(d_e, t_j) − max(b_e, t_{j−1}))`),
   so no tree is copied per slice.
2. **Sparse-matrix indices** — per-site, per-slice PD/PE/PB(+RW) via a single
   sparse product `A @ C`.
3. **Robust rate fitting** — bounded multi-start optimisation with `converged`,
   `r_squared`, `residuals` and an explicit `reason` for every failure.
4. **Posterior-tree uncertainty** — `posterior_rate` / `posterior_origin`
   credible intervals and `bootstrap_sites` stability analysis.
5. **Spatial workflow** — rook/queen/knn/radius adjacency builders and rate
   maps that accept GeoDataFrames (geopandas optional).
6. **CLI** — `phyloslicer slice | rates | posterior | validate` with JSON run
   summaries.

## Documentation

- **User guide (English, primary):** [docs/USER_GUIDE.md](docs/USER_GUIDE.md) ·
  Chinese: [docs/USER_GUIDE_CN.md](docs/USER_GUIDE_CN.md)
- **Benchmark guide:** [benchmarks/README.md](benchmarks/README.md) · Chinese:
  [benchmarks/README_CN.md](benchmarks/README_CN.md)
- **Cross-validation notes:** [validation/NOTES.md](validation/NOTES.md) ·
  Chinese: [validation/NOTES_CN.md](validation/NOTES_CN.md)
- **CI workflow reference:** [docs/CI_WORKFLOWS.md](docs/CI_WORKFLOWS.md) ·
  Chinese: [docs/CI_WORKFLOWS_CN.md](docs/CI_WORKFLOWS_CN.md)
- **Changelog:** [CHANGELOG.md](CHANGELOG.md) · Chinese:
  [CHANGELOG_CN.md](CHANGELOG_CN.md)
- **Contributing:** [CONTRIBUTING.md](CONTRIBUTING.md) · Chinese:
  [CONTRIBUTING_CN.md](CONTRIBUTING_CN.md)
- **Release procedure:** [RELEASE.md](RELEASE.md) · Chinese:
  [RELEASE_CN.md](RELEASE_CN.md)
- **Security policy:** [SECURITY.md](SECURITY.md) · Chinese:
  [SECURITY_CN.md](SECURITY_CN.md)
- **Code of conduct:** [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) · Chinese:
  [CODE_OF_CONDUCT_CN.md](CODE_OF_CONDUCT_CN.md)
- **Third-party notice:** [NOTICE.md](NOTICE.md) · Chinese:
  [NOTICE_CN.md](NOTICE_CN.md)

The English document in each pair is the version of record and the Chinese one
is its translation, maintained to the same section list; CI checks that the two
heading structures stay aligned.

## Installation

PhyloSlicer is on PyPI; this is all most readers need:

```bash
pip install phyloslicer             # core (numpy, scipy, pandas, matplotlib)
pip install "phyloslicer[io]"       # + dendropy/biopython adapters
pip install "phyloslicer[spatial]"  # + geopandas
pip install "phyloslicer[accel]"    # + numba batched kernels
```

Working from a source checkout instead:

```bash
pip install -e .            # core (numpy, scipy, pandas, matplotlib)
pip install -e ".[io]"      # + dendropy/biopython adapters
pip install -e ".[spatial]" # + geopandas
pip install -e ".[accel]"   # + numba batched kernels
pip install -e ".[dev]"     # + pytest, ruff, mypy, pre-commit
```

## Quick start

Run the bundled example first — it needs no data, no download and no setup, and
it is the workflow the user guide walks through:

```bash
python examples/quickstart.py
```

The snippet below shows the same workflow on **your own** files (`long_table`,
`x` and `y` are your long-format occurrence table and site coordinates):

```python
import phyloslicer as ps

tree = ps.TreeArray.from_newick("birds.tre")
mat = ps.io.presence_matrix(long_table, site_col="grid", species_col="species")
adj = ps.spatial.adjacency_from_coords(x, y, method="knn", k=8)

rates = ps.cpd_rate(tree, mat, n_slices=100)      # CpD, PD, pDO + diagnostics
post = ps.posterior_rate("posterior_trees/", mat, n_slices=100)
beta = ps.cpb_rate(tree, mat, adj, component="sorensen")
```

Command line:

```bash
phyloslicer rates input.tre sites.csv --rate cpd --n-slices 100 --out rates.csv
phyloslicer slice input.tre --rootward 5.0 --out crown.tre
```

## Testing and validation

```bash
python -m pytest tests/                     # unit + regression tests
python validation/compare.py                # Python vs treesliceR equivalence
```

The comparison set is `{PD, PE, CpD, CpE}` plus the beta families (`CpB`,
`CpB_RW`, `r_phylo(index = "PB")`) — 11 of the 14 beta component-by-approach
families are cross-checked numerically against treesliceR 1.1.0. See
[`validation/NOTES.md`](validation/NOTES.md) for the full coverage notes and
tolerance rationale.

## Benchmarks

`benchmarks/` holds four independent protocols and the archived tables they
produced. Read [`benchmarks/README.md`](benchmarks/README.md) before quoting a
number from them: two column names mean different things in different files, and
only the fixed-k scaling tables are cross-language.
`python benchmarks/recompute_ratios.py` recomputes every documented speed-up
range from the CSVs and is run by CI.

## Citation

If you use PhyloSlicer, please cite both this package and the methodological
source. The package citation is in [`CITATION.cff`](CITATION.cff). The 0.1.1
version DOI is [10.5281/zenodo.23451546](https://doi.org/10.5281/zenodo.23451546);
the version-agnostic Zenodo concept DOI is
[10.5281/zenodo.23057620](https://doi.org/10.5281/zenodo.23057620).

> Araujo, M.L., Ferreira, L.G.S.S., Nakamura, G., Coelho, M.T.P., Rangel, T.F.
> (2025) 'treesliceR': a package for slicing phylogenies and inferring
> phylogenetic patterns over evolutionary time. *Ecography* 2025, e07364.
> https://doi.org/10.1111/ecog.07364

## License

Code: BSD-3-Clause (see [LICENSE](LICENSE)). Documentation: CC-BY 4.0.
Third-party attribution, including the origin of the `treesliceR` reference
values: [NOTICE.md](NOTICE.md) · Chinese: [NOTICE_CN.md](NOTICE_CN.md).

## Author

Zichao Zeng (曾子超) — School of Life Sciences and Biotechnology, Shanghai Jiao
Tong University · <zengzichao@sjtu.edu.cn> ·
ORCID [0000-0001-6553-970X](https://orcid.org/0000-0001-6553-970X)

Yinzhao Wang — School of Life Sciences and Biotechnology, Shanghai Jiao Tong
University · <wyz@sjtu.edu.cn> ·
ORCID [0000-0001-8715-1386](https://orcid.org/0000-0001-8715-1386)