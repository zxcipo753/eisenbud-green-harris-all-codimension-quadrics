# The Eisenbud–Green–Harris conjecture for quadrics and for prime powers in matching characteristic

**Peiwei Wu and Qian Peng** · December 19, 2026 · `v1.0.0`  
Correspondence: Qian Peng, `qianpeng@student.unimelb.edu.au`

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Exact finite checks](verify.py)

## Scope

Let a homogeneous ideal in a polynomial ring in `n` variables contain a regular
sequence of length `r`, with `1 ≤ r ≤ n`. Theorem 1.1 gives a lex-plus-powers
ideal with the same quotient Hilbert function in two cases:

- All `r` forms are quadrics over any field, including characteristic two.
- All `r` forms have the same degree `q = p^e`, where `e ≥ 1` and the field has characteristic `p > 0`.

Sections 2–3 give the shadow comparison and the division-ring argument. Section 4
proves the full quadratic case independently of Sections 5–6. Lemma 5.1 treats
the passage from individual hypersurfaces to the simultaneous quotient. Section 7
passes from full to partial sequences.

Section 8 also treats one smaller first degree, specified powers of an underlying
equal-degree sequence, and successive regular extensions of sufficiently large
degree. The powers result requires the forms themselves to be powers. The paper
does **not** claim EGH for unrestricted degree sequences.

## Reproduce

Run from the directory containing the source and script:

```sh
tectonic main.tex
python3 verify.py
```

The bibliography is embedded in `main.tex`. Tectonic may fetch TeX resources on
the first build. The Python checks use only the standard library (Python 3.8 or
newer), exact field arithmetic and fixed random seeds. They need no data files
or network access. A failed check raises an exception. The final success line is:

```text
PASS: finite local checks only
```

## Reading the checks

- For cyclic quadratic systems in three through seven variables the script
  checks quotient dimensions, pairings, Clifford identities, and the positive
  strands through `n + 1` of the right resolution over three fields. The
  singular triple is an intentional negative control.
- The ordinary shadow checks include 9,409 binary subspace visits in layers of
  dimension at most six, plus 2,076 sampled flag steps. Only the three- and
  four-variable binary systems are exhaustive in every layer.
- The three-column fiber is a specialization test. A separate family uses the
  characteristic-two relation `vu − uv = 1` and right elimination, with 744
  flag steps. The ordered words give a polynomial associated graded algebra,
  hence a domain free over the central squares with basis `1, u, v, uv`.
  Localizing at those squares' central polynomial ring gives division.
- For `(p,q) = (3,3)` and `(2,4)` the script checks the restricted-power
  relations, lower word ranks and the periodic differential in 8 and 31 nonzero
  ground-field directions. The respective ranks are 16 of 32 and 512 of 1,024.
- Each binary `(2,3,4)` example has 3,609 subspaces across the graded layers.
  Additional tests cover slicing, multiplier choices, power initials and the
  numerical limitation in Section 9.

These are finite checks, not a proof of generic division, support over an
algebraic closure, or the theorems in arbitrary codimension.

## Citation and deposit

Use the preferred preprint citation in `CITATION.cff`. The deposit metadata is
in `.zenodo.json`. The release consists of these two metadata files, this README,
`main.tex`, `main.pdf` and `verify.py`.
