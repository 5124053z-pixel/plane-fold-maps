# Polynomial maps of the plane whose Jacobian determinant is a coordinate function

Paper and a verification script.

Archived on Zenodo: [doi:10.5281/zenodo.25402961](https://doi.org/10.5281/zenodo.25402961) (all versions); version 2.0.0 is doi:10.5281/zenodo.25407214, version 1.0.0 is doi:10.5281/zenodo.25402962.

A *fold map* is a pair `p, q` of polynomials in `z, y` over a field of characteristic zero whose
Jacobian determinant `p_y q_z − p_z q_y` equals `z`. With `s = zy`, `g = s·h(s)` and `w = y·h(s)`, the pairs

    p = s + c(w),      q = z + ∫₀^w c'(τ)/τ · g'(p − c(τ)) dτ        (c(0) = c'(0) = 0)

are fold maps.

**Prior work (added in version 2).** For constant `h` these maps are the *tangent sweeps* of plane
curves: the map `(w, γ) ↦ (P(w) + γ, Q(w) + γw)` with `Q' = wP'`, whose Jacobian determinant is a
constant multiple of `γ`, is the core of A. Gallagher's counterexamples to the Jacobian conjecture
in dimension three (doi:10.5281/zenodo.21479195, building on L. Alpöge's first counterexample);
the tangent-sweep description is due to D. E. Speyer, and S. Gao (arXiv:2608.00222) developed it
further and extended it to higher dimensions. Version 1 of the paper did not mention this;
version 2 adds the attribution (Introduction, "Relation to the tangent sweep"). The theorems and
proofs are unchanged. For nonconstant `h` the maps are not tangent sweeps; we did not find them,
or the theorem below, in these sources.

**Theorem.** Let `k` be prime and `p = s + Σ_{i=2}^k φ_i(s) y^i` with `φ_k ≠ 0`. A polynomial `q`
with Jacobian determinant `z` exists if and only if `φ_i = c_i h^i` for constants `c_i` and one
polynomial `h`, that is, if and only if `p` is a member of the family above.

**Corollary (k = 2).** For `p = zy + y² φ(zy)` a polynomial `q` exists if and only if `φ` is a
constant times a square.

The paper also records that the plane Jacobian conjecture is the statement about the fold maps that
are even in `z`, and that in the coordinates `t = 1/z`, `η = −z³y` the pairs of the family have
Jacobian determinant 1, with `p` a polynomial and `q` a polynomial plus the single term `1/t`.

For `c = w²` the family is the classical limit of the differential operators with `[P, Q] = 1` of
[doi:10.5281/zenodo.25402612](https://doi.org/10.5281/zenodo.25402612), which give counterexamples
to the Dixmier conjecture for the second Weyl algebra (the first such counterexample is due to
D. Kiselev, doi:10.5281/zenodo.24897505).

## Status

- The proofs are written proofs. Nothing is formalized, and the text has not been refereed by a
  human expert. An independent machine read of the proofs found no error.
- The case of composite `k` is open (Remark 4.1 of the paper).
- `scripts/k3_class_linear.py 9 9` (Python 3 with `sympy`, a few seconds) solves the linear system
  for `q` of bounded degree: it finds a solution for two members of the family and none for six
  polynomials outside it. A bounded search does not prove non-existence.
- We did not find the theorem in the literature we consulted; the search was not exhaustive.
  (Version 1 missed the prior work on tangent sweeps described above.)

The proofs and the computations were developed with the assistance of Claude (Anthropic).

## Contents

| Path | Content |
|---|---|
| `paper/fold.pdf`, `paper/fold.tex` | the paper (6 pages) |
| `scripts/k3_class_linear.py` | the bounded-degree check of Section 6 |

## Licence

The paper (`paper/`) is licensed under CC BY 4.0 (`LICENSE-PAPER`); the script under the MIT
licence (`LICENSE`).
