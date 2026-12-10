---
citeproc: true
suppress-bibliography: true
margin:
  x: 0.7in
  y: 0.55in
fontsize: 9pt
---

# Data Availability Statement

**Manuscript:** *TACTICS: An Adaptive Thompson Sampling Approach That Recovers More Top Compounds with Fewer Evaluations in Ligand-Based Screening of Ultralarge Libraries*

**Authors:** Aakankschit Nandkeolyar, Remco L. van den Broek, Donald J. M. van Pinxteren, Gerard J. P. van Westen, Willem Jespers, David L. Mobley

---

## Data availability

The TACTICS Python package is available on PyPI as `chem-tactics` (<https://pypi.org/project/chem-tactics/>) under the MIT License, and its source code is hosted at <https://github.com/aakankschit/TACTICS> (the benchmarks in this study use `chem-tactics==1.1.0`).

All code, scripts, and derived benchmark outputs needed to reproduce the analyses, figures, and tables in this study, together with the Quarto manuscript source, are openly available at <https://github.com/aakankschit/TACTICS-ROCS-manuscript>.

The 20 ROCS combinatorial libraries (reaction SMARTS, reagent sets, and precomputed exhaustive-search ROCS score tables across 109 queries) were originally published and released under the MIT License by Zhao et al. [1] at <https://github.com/PatWalters/TS_2025>, building on the Thompson sampling implementation of Klarich et al. [2] (<https://github.com/PatWalters/TS>).

For reproducible automated retrieval with SHA-256 verification, these unchanged ROCS benchmark inputs and score tables are mirrored with upstream attribution in the public `TACTICS-Benchmark` repository at <https://github.com/aakankschit/TACTICS-Benchmark> (commit `40831e1`).

Because this benchmark reuses those precomputed ground-truth scores, all results reported here can be reproduced with open-source software alone; generating ROCS scores for new libraries or query structures instead requires ROCS and OMEGA, which are commercially licensed from OpenEye, Cadence Molecular Sciences.

Additional supporting analyses and tables are provided in the Electronic Supplementary Information (ESI).

## Summary of Repositories and Licenses

| Resource | Contents | Repository / Location | Version / Commit | License |
|---|---|---|---|---|
| **TACTICS (`chem-tactics`)** | Core adaptive Thompson sampling Python package | <https://github.com/aakankschit/TACTICS> <br> <https://pypi.org/project/chem-tactics/> | `chem-tactics==1.1.0` | MIT License |
| **TACTICS-ROCS-manuscript** | Benchmark runners, analysis/figure scripts, derived outputs, Quarto manuscript source | <https://github.com/aakankschit/TACTICS-ROCS-manuscript> | Current submission | Open source (see repository) |
| **TACTICS-Benchmark** | Mirrored 20 ROCS libraries (SHA-256 verified), recipes, and reference score Parquets | <https://github.com/aakankschit/TACTICS-Benchmark> | `40831e1` (ROCS scores) | MIT (code) / CC BY 4.0 (original data) / Upstream MIT preserved |
| **Zhao et al. (2025) [1]** | Original 20 one-million-compound ROCS libraries and 109-query exhaustive scores | <https://github.com/PatWalters/TS_2025> | Published release | MIT License (Copyright 2025 Patrick Walters & Hongtao Zhao) |
| **Klarich et al. (2024) [2]** | Original Thompson sampling baseline implementation | <https://github.com/PatWalters/TS> | Published release | MIT License (Copyright Patrick Walters) |

## References

1. H. Zhao, E. Nittinger, M. A. Yu, S. Gathiaka, W. P. Walters and C. Tyrchan, *Enhanced Thompson sampling by roulette wheel selection for screening ultralarge combinatorial libraries*, *Journal of Cheminformatics*, 2025, **17**, 154. DOI: <https://doi.org/10.1186/s13321-025-01105-1>.
2. K. Klarich, B. Goldman, T. Kramer, P. Riley and W. P. Walters, *Thompson Sampling—An Efficient Method for Searching Ultralarge Synthesis on Demand Databases*, *Journal of Chemical Information and Modeling*, 2024, **64**(4), 1158–1171. DOI: <https://doi.org/10.1021/acs.jcim.3c01790>.
