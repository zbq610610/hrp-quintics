# Finite multiplier sets and the height reducing property of expanding quintics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25139842.svg)](https://doi.org/10.5281/zenodo.25139842)

Supplementary material for the paper *Finite multiplier sets, cyclotomic degenerations and the height reducing property of expanding polynomials of degree five* by Youyang Shang (`paper/hrp_v3.pdf`).

## Contents
| folder | content |
|---|---|
| `paper/` | LaTeX source and PDF |
| `lean/` | Lean 4 + Mathlib development (see below) |
| `data/` | multiplier sets `G_d3/G_d4/G_d5f.json`; exhaustive certificates `d4_q3.json`, `d5_q3.json` … `d5_q8.json` (entries `[f, status, g]`, coefficients highest degree first); exceptional cases for `9 ≤ q ≤ 12` (`exc_q*.json`) |
| `code/` | Python scripts (z3, mpmath, sympy) for the exhaustive search, box decomposition, local analyses and interval proofs |

## Lean
Requirements: Lean `v4.33.0` (see `lean/lean-toolchain`), Mathlib `v4.33.0` (pinned in `lake-manifest.json`).
```
cd lean
lake exe cache get     # optional, downloads Mathlib build cache
lake build             # builds everything
lake env lean scripts/Axioms.lean   # axiom audit
```
No `sorry`, no `native_decide`; the axiom audit lists only `propext`, `Classical.choice`, `Quot.sound`.
All certificate blocks are checked with `decide +kernel`, i.e. by the Lean kernel.

Main declarations (namespace `HRP`):
- `checkCert_sound`, `HasHRP.toM` — verified certificate checker; list model ⇒ HRP for `Polynomial ℤ` (`MHasHRP`).
- `d4_q3`, `d5_q3`, …, `d5_q8` — 57,834 polynomials have HRP.
- `coeff_bound_of_expanding_int` — monic, all complex roots of modulus > 1 ⇒ `|coeff f n| ≤ choose (deg f) n * |f(0)|`.
- `reduction_identity`, `reduction_coeff_zero`, `reduction_coeff_bound` — the reduction lemma for `f(1) = O(1)`.
- `phi6_identity`, `K2_identity`, `corner_identity` — algebraic identities of Sections 7–8.

Not formalised: completeness of the enumeration (needs a verified expansiveness test), the Kirat–Lau–Rao connectedness theorem, and the SMT/interval parts.

## Scripts
Python ≥ 3.10 with `z3-solver`, `mpmath`, `sympy`, `numpy`; `cvc5` for the cross-checks.
- `hrp.py`, `hrp3.py`, `hrp4.py`: exhaustive search / certificates for small `q`.
- `smt5.py`, `smt5c.py`, `bnb*.py`, `cellbnb3.py`: box decomposition and SMT covering for `d = 3, 4, 5`.
- `smt_h.py`: reduced problem of the reduction lemma (h-space).
- `hyb.py`, `hyb2.py`, `nonexp2.py`: hybrid interval/Rouché proof of the generic region.
- `a1smt.py`, `a3one.py`, `chain_g.py`, `loc.py`, `hcheck.py`: local analysis at cyclotomic points.
- `tbr*.py`, `k2*.py`, `ivcheck.py`, `ivalt.py`, `bigsearch2.py`: two-large-roots direction, Lemma K₂, interval proofs.
- `dumpz3/`, `cvcbatch.py`, `c2check.py`: dumping z3 UNSAT queries and re-checking them with cvc5.
Scripts were developed interactively; some expect state files produced by earlier runs.
