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
  fiducial has b³ = (4 + 3ω)/4563, and the symmetry group in F_4 is exactly 3³:13
  (order 351); that this group acts is already in Nasmith.
  **This simplex was published first by B. Nasmith**, *From GF(27) to a tight 2-design in the
  Cayley plane* ([BNasmith/gf27-tight-2-design](https://github.com/BNasmith/gf27-tight-2-design),
  21 December 2026, some hours before this repository), with a proof by hand and a Lean
  formalisation: the same group Z_3³, the same element of order 13, and the same fiducial up to
  complex conjugation, z³ = (1 − 3ω)/4563. We learned of it after publishing. What we add is the
  description by the ternary simplex code, the statement that the element of order 13 has
  exactly three fixed points in OP², and the computation that the symmetry group is not larger
  than 3³:13. Our proof uses an exact computer check, Nasmith's does not.
- **Theorem E.** Tight simplices of N = 2d² − 2d + 1 points in HP^{d−1}, d ≥ 3, with a symmetry
  group that is transitive on the points. For d = 3 the only one, up to congruence, is the
  Z_13-orbit of Proposition C. For 4 ≤ d ≤ 28 there is none (Theorem 15; 14 ≤ d ≤ 28 added on 23 December 2026, by hand, with three independent exhaustive checks), and there is none for any d ≥ 4 such
  that all prime divisors of N are larger than d. The proof does not use a computer.
- **Further results on symmetry** (Sections 6 and 7). In HP^{d−1}, a symmetry of prime order p > d of such a simplex fixes the
  Jordan frame and no point, so p divides N. A tight simplex of 25 points in HP³ has a symmetry
  group of order 2^a 3^b 5^c with c ≤ 1. A tight simplex of 25 points in OP² with a transitive
  symmetry group is an orbit of a Z_5² in a maximal torus of F_4. The argument of Theorem D, with
  symmetries fixing the fiducial point, is possible in rank ≥ 3 only for Herm_3(C), Herm_8(C)
  and Herm_3(O).

The bound half of Theorem B(iv) is known over R and C (Fickus–Jasper–Mixon–Peterson,
arXiv:1703.05353, Sec. 5.1, Thm. 5; Sustik–Tropp–Dhillon–Heath 2007). For F = C, parts (i)–(iii)
are Theorem 2 and Theorem A of [maximal-complex-etf-flat](https://github.com/yudaikobayashi/maximal-complex-etf-flat).
The existence of tight simplices of 13 points in HP² and of 25 and 27 points in OP² was proved
by Cohn, Kumar and Minton (arXiv:1308.3188) with computer-assisted arguments. For 27 points an
explicit construction was given first by Nasmith (see Theorem D above); it was also published in a
[blog post](https://github.com/itstorque/itstorque.github.io/tree/main/_blog_posts/2026_12_22_op2_tight_simplex)
by the GitHub user itstorque on 22 December 2026, who had given an explicit simplex of 15 points in HP² on
18 December. We did not find earlier explicit constructions for 13 points in HP² or 25 points in
OP², or Theorem B(iii) for H and O, in the literature we searched (not MathSciNet, zbMATH or Google Scholar).

Cohn, Kumar and Minton also conjectured, on numerical evidence, that there are no tight simplices of
22–28 points in HP³, 29–45 points in HP⁴ and 36–66 points in HP⁵ (their Tables 4.2–4.4). **For 28
points in HP³ this is false:** an explicit example with integer coordinates was published by
itstorque in December 2026 ([blog post](https://github.com/itstorque/itstorque.github.io/tree/main/_blog_posts/2026_12_21_hp3_tight_simplex));
we checked it in exact arithmetic (`code/check-hp3-28-points.py`), and a short proof without a computer is in
[quaternionic-simplices-fano-planes](https://github.com/yudaikobayashi/quaternionic-simplices-fano-planes). There are none of 26 or 27 points
in HP³ (van den Berg). Theorem E excludes N = 25, 41, 61 only for simplices with a transitive symmetry
group; the general case at these N is not settled here. We did not find Theorem E in the literature we searched. The complex case of the last
statement above (Herm_3(C) and Herm_8(C)) is due to Zhu (arXiv:1412.1099, Theorem 2).

> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction. Not peer reviewed. The results do not decide whether any projective plane of non-prime-power order exists.

## Contents

- `paper/main.tex`, `paper/main.pdf` — the note.
- `code/` — verification scripts (Python 3 with NumPy and SciPy, one C++ program) and their outputs (`*.out`).
- `data/` — coordinates of the simplices (CSV, double precision).

## Verification

| Script | Checks | Arithmetic |
|---|---|---|
| `check-hp2-13-points.py` | Proposition C(1): ±g_k±g_l = Z_13∖0, relation to {0,1,3,9}, all \|⟨x_s,x_t⟩\|² = 5/18 (evaluated in Q(ζ_13)), frame operator | exact, plus numeric |
| `check-op2-25-points.py` | Proposition C(2): the octonion product, the 3 × 16 exponent congruences mod 5 that make g_{s,t} automorphisms, the 12 character classes, p_0 a primitive idempotent, ⟨g p_0, p_0⟩ = 11/36 | exact, plus numeric |
| `check-op2-27-points.py` | Theorem D: the 13-coordinate model (commutativity, F_3³-grading, PG(2,3) lines, linearised Jordan identity on all 27⁴ basis quadruples, associative positive trace form, automorphisms s, ψ, G), S∘S = (1−3ω)S̄, S∘S̄ = 13e, code weights, Gram value 4/13; symmetry group of order 351 | exact in Z[ω, 1/2]; group search numeric |
| `check-theorem-b.py` | Theorem B: the basis identity in Herm_d(R, C, H) and Herm_3(O); identity (i) on least-squares tight simplices; flatness at the endpoint | numeric |
| `check-transitive.py` | Theorem E and Sections 6, 7: factorisations and congruences used in the proof; the covering lemma for (d, p) = (9, 29), (12, 53) by periodic orbits over finite fields; no Z_25 for OP² (all 25⁴ cases); the stabilisers for the Hesse SIC and the Hoggar lines | exact; last item numeric |
| `check-transitive-28.py`, `search-covers-dfs.cpp` | Theorem 15 (4 ≤ d ≤ 28): the table of possible r, the covers by three methods (power sums in F_p, periodic points in F_l, plain depth-first search), the cases (9, 29) and (16, 37) | exact |
| `search-covers.cpp` | the covering lemma for (d, p) = (7, 17), (9, 29), (12, 53), and other small cases, by exhaustive search over all multisets | exact |
| `check-hp3-28-points.py` | not our result: the tight simplex of 28 points in HP³ from the blog post cited above, all 378 squared overlaps = 2/9 | exact in Z[ζ_28] |
| `check-data.py` | the files in `data/` in an independent octonion model; equivalence of the two 27-point coordinate sets under F_4 | numeric |

The proof of Theorem E is by hand; `check-transitive.py` and `search-covers.cpp` are independent confirmations of its
combinatorial lemma. Both methods cover (9, 29) and (12, 53), and all searches are complete.

Run from `code/`, e.g. `python check-op2-27-points.py`; for the C++ program,
`g++ -O2 -o search-covers search-covers.cpp` and `./search-covers 7,17 9,29 12,53`. The scripts write the files in `data/`
(except `op2-27-points.csv`, a numerical solution in the matrix model, which is only checked).

## Data

- `hp2-13-points.csv` — 13 vectors x_t ∈ H³ (12 reals per row); the points are x_t x_t*.
- `op2-25-points.csv`, `op2-27-points.csv` — elements of Herm_3(O): ξ_1, ξ_2, ξ_3, X_12, X_23, X_13
  (8 reals each, Cayley–Dickson coordinates as in `code/check-op2-25-points.py`).
- `op2-27-model-points.csv` — the 27 points of Theorem D in the 13-coordinate model of the paper
  (Section 5): Re z_k, Im z_k for k = 0..12.

## License

Text, paper and data: CC BY 4.0. Code: MIT (`code/LICENSE`). See `LICENSE`.
