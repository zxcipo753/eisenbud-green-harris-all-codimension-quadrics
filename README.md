# The Eisenbud–Green–Harris conjecture for equal degrees in arbitrary characteristic

**Peiwei Wu and Qian Peng** · Preprint · **Version 2.2.0** · December 19, 2026  
Corresponding author: Qian Peng (qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py) · [Lean 4 formalization](EGHAllEqualDegLean_4K.tar.gz)

## Results

**Theorem A.** Let a homogeneous ideal in a polynomial ring over a field
contain a regular sequence of length $n$ whose members all have degree $d$.
For every $n\ge 1$ and $d\ge 2$, the paper proves that a lex-plus-powers ideal
containing $x_1^d,\ldots,x_n^d$ has the same quotient Hilbert function. This
includes characteristic zero, positive characteristics dividing $d$, and any
number of extra variables. The additional generators of the ideal are unrestricted.

**Theorem B.** Cyclic products and a root-of-unity clock give commuting
linear pencils whose powers have jointly algebraically independent coordinates
in a basepoint-free system. Over the algebraic closure an integral calculation
on a product of projective lines forces full generic rank for nonzero
equivariant matrices. This gives a division ring. The short-word independence
in Corollary 5.2 is specific to the constructed pencils and lengths below $d$.
The Hilbert functions come from graded exact sequences and homogeneous bases,
not from ungraded $K$-theory.

**Theorem C.** Removing the entire largest block $d^{[r]}$ ($r\ge 1$) is
**conditional** on a shadow inequality for the ordered residual list
$2\le e_1\le\cdots\le e_m<d$, possibly empty. It suffices to verify the
inequality for every degree and every right subspace of a section constructed
from each full sequence's own degree-$d$ ideal piece. Ordinary EGH for the
residual list does not supply that input.

The section theorem itself allows **any** division ring $D$ with a central
subfield $L$. In $P=D[x_1,\ldots,x_{m+\ell}]$ with central variables, take
homogeneous $g_i\in L[x]_{e_i}$ and pairwise commuting $Y_j\in P_1$ with
$Y_j^{p_j}\in L[x]_{p_j}$ for arbitrary integers $p_j\ge 1$. The $g_i$
and these powers must together be a regular sequence in $L[x]$. Both $m$
and $\ell$ may be zero. The inequality holds for all graded pieces and all
right $D$-subspaces of $P/(\sum_i g_iP+\sum_jY_jP)$, and dually on the
left, when the ordered list is **separated**:

$$
e_j \ge \sum_{i<j}(e_i-1) \quad\text{for every }j.
$$

Consequently any such prefix with $2\le e_i\le d$ may be followed by any
positive number of copies of $d$. For example, $(3,4,5,20,20)$ attains equality
at the third prefix entry. **General mixed degree sequences remain open in
this approach.** The paper does not claim unrestricted EGH or a Betti-number
comparison.

## Relation to earlier work

The September 23, 2026 companion preprints [DC] and [LPP] in Math Release
no. 200 claim characteristic-zero EGH and the graded Betti comparison;
[LPP] uses the construction of [DC]. B. Chi announced arbitrary-characteristic
EGH on December 5 (`10.5281/zenodo.24874825`). Theorem A of Chi's preliminary
note of December 13 (`10.5281/zenodo.25142464`) claims all the scalar
conclusions here and more.

Section 1 explains why **if Chi's Proposition 2.2 holds**, its relative
division condition permits iterating the root construction, and independent
central rescalings turn projective genericity into the affine independence
of Theorem B. Our proof does not invoke those claims. It constructs the
pencils by cyclic products and proves rank divisibility integrally. Neither
the specific construction nor the theorem for arbitrary one-sided sections
is being inferred from a scalar EGH assertion. The scalar append result
(Corollary 10.1) recovers Caviglia–De Stefani's Theorem 3.6 in their arXiv text.

## Reading guide

| Sections | Argument |
| --- | --- |
| 1–2 | Statements, box shadows, lex-plus-powers ideals, and extra variables |
| 3–5 | Incidence spaces, integral lifts, the separate-degree product kernel, and cyclic pencils |
| 6 | Power replacement and the equal-degree proof, independent of Theorem C |
| 7–9 | Largest-block transfer, left/right duality, strict growth, and the equality case |
| 10–11 | Further regular extensions, powers of forms, and the remaining mixed-degree interval |
| 12 | Inputs, scope, and counts of the exact checks |

## Reproduce

Run from the directory containing `main.tex` and `verify.py`:

```sh
tectonic main.tex
python3 verify.py
```

Tectonic produces `main.pdf`; the bibliography is in the source. A first
build may require access to the TeX bundle. The verifier uses Python 3.8 or
later, only the standard library, and no network access. Run with assertions
enabled (no `-O` or `PYTHONOPTIMIZE`). All arithmetic is exact.

The reference run used **CPython 3.8.10** (source revision `3d8993a744`).
The script prints the runtime and seeds. Use that interpreter to reproduce
the sampled spaces exactly. In characteristic $p$ (zero for the rationals),
each scalar system starts a fresh `Random(202612 + p)` stream. In increasing
degree it checks all prefixes in lex and reverse order and in a shuffled
triangular flag. Each mixed pivot receives up to three sampled later basis
vectors without replacement, with coefficients drawn from `(-1, 1, 2)`.
The quaternion check uses one `Random(11235)` stream across degrees, testing
both an initial segment and adjacent differences in a shuffled list. Section
12 gives the sizes and endpoint convention.

| Check | Expected coverage |
| --- | --- |
| Clock and cyclic products | 25 Gaussian rows, 35 pencils, 4 rotation orbits, 3,030 squarefree terms |
| Binary cubic incidence | Coprime unit-leading terms on both obstruction charts |
| Box shadows | 2,416 subsets, all proper segment sizes in 5 borderline examples, and the unsorted $(3,2)$ negative control |
| Quaternion section | 1,152 rational columns, 113 leading layers, 1,244 incoming rational basis rows; 23 critical layers, 22 proper nonzero, 17 sharp |
| Cubic, quartic, and mixed quotients | 70 systems, 56,610 flag prefixes, 69,796 exhaustive binary subspace instances, 3 nonregular controls |
| Further full and partial quotients | 15 full and 10 partial systems, 8,385 flag prefixes, including degree 6 |

The scalar tests use the rationals and the prime fields of orders 2, 3, 5,
and 7. Exhaustive subspace enumeration covers the two ternary cubic systems
over the field of order two, not all systems. A successful run exits with
status 0 and ends with `PASS: finite checks only; no generic division or EGH certification.`
These calculations do not prove the geometric lift, generic division, or the
universal theorems.

## Lean 4 formalization

The archive `EGHAllEqualDegLean_4K.tar.gz` (17 `.lean` files, 50,877 lines,
Lean `4.35.0`, Mathlib `56a005855ea17e0b0958f73ec801ae140b0a1679`) formally
proves Theorems A, B, and C, Theorem `thm:rank`, Theorem `thm:actualpowers`,
Corollary `cor:append`, Corollary `cor:words` (over an algebraically closed
field), the degree-padding bound, the unsorted `(3,2)` counterexample, the
five-variable quadratic-nilpotence obstruction statement (without formally
bundling the regularity proof for the five defining forms), and all supporting
combinatorial, duality, slicing, layer-transfer, and skew-sum lemmas. The
rank-divisibility theorem is proved self-containedly via graded `G_0`
localization on affine/Rees coordinates rather than Quillen–Weibel `G_0` on
general schemes, Fulton's rational Chow groups, or scheme-theoretic smoothness
of `X^∘`. Weaker per-sequence remark variants are represented internally
(`lem_layer`) or omitted as separate specification locks; left-sided cases of
Theorem C(2) and `prop:bases` follow via the formalized opposite-ring
equivalence; expository examples and finite `verify.py` checks are not
formalized. All 77 audited declarations (including 26 `rfl` vocabulary locks,
the unfolded raw-Mathlib statement of equal-degree EGH, and 17 exact headline
type-locks in `SpecGate.lean`) contain zero `sorry`, zero `admit`, zero custom
axioms, and zero `native_decide`, depend solely on
`[propext, Classical.choice, Quot.sound]`, and pass four independent kernels:
`lake --wfail build`, `leanchecker --from-export`,
`leanchecker-paranoid --from-export`, and Rust `nanoda_bin`
(`Checked 50555 declarations with no errors`).

## Citation

Peiwei Wu and Qian Peng. *The Eisenbud–Green–Harris conjecture for equal
degrees in arbitrary characteristic*. Preprint, version 2.2.0, December 19, 2026.
See `CITATION.cff` for the preferred citation and `.zenodo.json` for the
deposit metadata.

- Concept DOI (all versions): `10.5281/zenodo.25393457`.
- Previous version (2.1.0) only: `10.5281/zenodo.25395912`.

Neither DOI is specific to version 2.2.0. No new version DOI is assigned here.
