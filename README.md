# Affine length bounds the conformal excursion on a null cone: a sharp focusing inequality

Author: Michaël Perreault

Version 1.1.3, 2026-12-02.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24572220.svg)](https://doi.org/10.5281/zenodo.24572220)

On a vacuum null cone, a generator that stays expanding within a given normalised affine length moves its conformal 2-metric, a curve in the hyperbolic plane, by less than an explicit sharp constant. The paper gives the closed form, the extremal profile (approached but not attained), a sharp whole-cut inequality, and consequences (a sharp patch bound, a gap in a one-loop check, higher dimensions, matter). Version 1.1.3 corrects five statements of version 1.1.2; see the Version history.

Source: [paper.md](paper.md). Text: CC BY 4.0 ([LICENSE-paper.md](LICENSE-paper.md)). Code in `code/`: MIT ([LICENSE](LICENSE)).

Archive contents: `paper.md` and the PDF; `code/` (seven Python scripts and logs, `code/REPRODUCE.md`); `lean/` (Lean 4 with Mathlib: `lean/NullCone/Core.lean`, `lean/README.md`). `lean/` verifies only the core inequality of Theorem 1 (`core_lemma`, `core_strong`, `core_strict`); The unfinished subfolder of `lean/` is not built and not part of the verified claim. The `.lake/` build directory is excluded.

## Re-run

Python 3 with mpmath, numpy and scipy; see [code/REPRODUCE.md](code/REPRODUCE.md). Lean: see [lean/README.md](lean/README.md).

## Cite as

Perreault, M. Affine length bounds the conformal excursion on a null cone: a sharp focusing inequality, version 1.1.3. https://doi.org/10.5281/zenodo.24572220 (concept DOI, all versions). The first release, v1.0, is https://doi.org/10.5281/zenodo.24572221. See [CITATION.cff](CITATION.cff).

## Earlier versions

Version 1.1.0 adds Section 6.2 (the large-clock law with explicit bounds, the needle limit). Version 1.1.0 is https://doi.org/10.5281/zenodo.24575809.
