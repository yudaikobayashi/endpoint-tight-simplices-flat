# Tight simplices at the end of the gap are flat, with explicit simplices in HP² and OP²

Let D = d + m·d(d−1)/2 be the real dimension of the Jordan algebra Herm_d(F), F = R, C, H
(m = 1, 2, 4), or Herm_3(O) (d = 3, m = 8). A tight simplex of N < D points in FP^{d−1} has
N ≤ D − d + 1 (van den Berg, Zenodo doi:10.5281/zenodo.24657236). This repository contains:

- **Theorem B.** A commutator identity for the orthogonal complement of the span of a tight
  simplex, in any simple Euclidean Jordan algebra. It gives a second proof of the gap, and at
  the endpoint N = D − d + 1 it shows that every tight simplex is **flat** with respect to a
  unique Jordan frame (all ⟨p_j, c_k⟩ = 1/d). Conversely, a flat regular simplex has at most
  D − d + 1 points and is tight when it has exactly D − d + 1. In particular every tight
  simplex of 13 points in HP² and of 25 points in OP² is flat.
- **Proposition C.** Closed forms for a tight simplex of 13 points in HP² (an orbit of Z_13,
  exponents (1, 3, 9) from the difference set {0, 1, 3, 9}) and of 25 points in OP² (an orbit
  of Z_5² in a maximal torus of F_4), with exact proofs.
- **Theorem D.** An explicit tight simplex of 27 points in OP² (a tight projective 2-design):
  the orbit of the non-toral Z_3³ of F_4 through a fixed point of an element of order 13 of its
  normaliser. The points correspond to the words of the ternary simplex code [13, 3, 9], the
  fiducial has b³ = (4 + 3ω)/4563, and the symmetry group in F_4 is 3³:13 (order 351).

The bound half of Theorem B(iv) is known over R and C (Fickus–Jasper–Mixon–Peterson,
arXiv:1703.05353, Sec. 5.1, Thm. 5; Sustik–Tropp–Dhillon–Heath 2007). For F = C, parts (i)–(iii)
are Theorem 2 and Theorem A of [maximal-complex-etf-flat](https://github.com/yudaikobayashi/maximal-complex-etf-flat).
The existence of tight simplices of 13 points in HP² and of 25 and 27 points in OP² was proved
by Cohn, Kumar and Minton (arXiv:1308.3188) with computer-assisted arguments; we could not find
explicit constructions, or Theorem B(iii) for H and O, in the literature.

> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction. Not peer reviewed. The results do not decide whether any projective plane of non-prime-power order exists.

## Contents

- `paper/main.tex`, `paper/main.pdf` — the note.
- `code/` — verification scripts (Python 3 with NumPy and SciPy) and their outputs (`*.out`).
- `data/` — coordinates of the simplices (CSV, double precision).

## Verification

| Script | Checks | Arithmetic |
|---|---|---|
| `check-hp2-13-points.py` | Proposition C(1): ±g_k±g_l = Z_13∖0, relation to {0,1,3,9}, all \|⟨x_s,x_t⟩\|² = 5/18 (evaluated in Q(ζ_13)), frame operator | exact, plus numeric |
| `check-op2-25-points.py` | Proposition C(2): the octonion product, the 3 × 16 exponent congruences mod 5 that make g_{s,t} automorphisms, the 12 character classes, p_0 a primitive idempotent, ⟨g p_0, p_0⟩ = 11/36 | exact, plus numeric |
| `check-op2-27-points.py` | Theorem D: the 13-coordinate model (commutativity, F_3³-grading, PG(2,3) lines, linearised Jordan identity on all 27⁴ basis quadruples, associative positive trace form, automorphisms s, ψ, G), S∘S = (1−3ω)S̄, S∘S̄ = 13e, code weights, Gram value 4/13; symmetry group of order 351 | exact in Z[ω, 1/2]; group search numeric |
| `check-theorem-b.py` | Theorem B: the basis identity in Herm_d(R, C, H) and Herm_3(O); identity (i) on least-squares tight simplices; flatness at the endpoint | numeric |
| `check-data.py` | the files in `data/` in an independent octonion model; equivalence of the two 27-point coordinate sets under F_4 | numeric |

Run from `code/`, e.g. `python check-op2-27-points.py`. The scripts write the files in `data/`
(except `op2-27-points.csv`, a numerical solution in the matrix model, which is only checked).

## Data

- `hp2-13-points.csv` — 13 vectors x_t ∈ H³ (12 reals per row); the points are x_t x_t*.
- `op2-25-points.csv`, `op2-27-points.csv` — elements of Herm_3(O): ξ_1, ξ_2, ξ_3, X_12, X_23, X_13
  (8 reals each, Cayley–Dickson coordinates as in `code/check-op2-25-points.py`).
- `op2-27-model-points.csv` — the 27 points of Theorem D in the 13-coordinate model of the paper
  (Section 5): Re z_k, Im z_k for k = 0..12.

## License

Text, paper and data: CC BY 4.0. Code: MIT (`code/LICENSE`). See `LICENSE`.
