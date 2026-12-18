# The Eisenbud–Green–Harris conjecture for equal degrees in arbitrary characteristic

**Peiwei Wu and Qian Peng** · Preprint · **Version 2.0.0** · December 19, 2026  
Corresponding author: Qian Peng (qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Exact checks](verify.py)

## Results

**Theorem A.** Let a homogeneous ideal in a polynomial ring over a field
contain a regular sequence of length $n$ whose members all have degree $d$.
For every $n\ge 1$ and $d\ge 2$, the paper proves that a lex-plus-powers ideal
containing $x_1^d,\ldots,x_n^d$ has the same quotient Hilbert function. This
includes characteristic zero, positive characteristics dividing $d$, and any
number of extra variables. The additional generators of the ideal are unrestricted.

**Theorem B.** Cyclic products and a root-of-unity clock give commuting
linear pencils whose powers are independent generic members of a basepoint-free
system. An integral calculation on a product of projective lines forces full
generic rank for nonzero equivariant matrices. This gives a division ring.
The Hilbert functions come from graded exact sequences and homogeneous bases,
not from ungraded $K$-theory.

**Theorem C.** Removing all copies of the largest degree is **conditional**
on a shadow inequality for arbitrary right subspaces of a central-power
section module. Ordinary EGH for the remaining degrees is not this hypothesis.
The paper proves the module inequality for a nondecreasing prefix satisfying

$$
e_j \ge \sum_{i<j}(e_i-1) \quad\text{for every }j.
$$

Consequently any such prefix with $2\le e_i\le d$ may be followed by any
positive number of copies of $d$. For example, $(3,4,5,20,20)$ attains equality
at the third prefix entry. **General mixed degree sequences remain open in
this approach.** The paper does not claim unrestricted EGH or a Betti-number
comparison.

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
enabled (no `-O` or `PYTHONOPTIMIZE`). Fixed seeds select test spaces; all
arithmetic is exact.

| Check | Expected coverage |
| --- | --- |
| Clock and cyclic products | 25 Gaussian rows, 35 pencils, 4 rotation orbits, 3,030 squarefree terms |
| Binary cubic incidence | Coprime unit-leading terms on both obstruction charts |
| Box shadows | 2,416 subsets and all proper segment sizes in 5 borderline examples |
| Quaternion section | 1,152 rational columns, 113 leading layers, 1,244 incoming rational basis rows |
| Cubic, quartic, and mixed quotients | 70 systems, 56,610 flag prefixes, 69,796 exhaustive binary subspace instances, 3 nonregular controls |
| Further full and partial quotients | 15 full and 10 partial systems, 8,385 flag prefixes, including degree 6 |

The scalar tests use the rationals and the prime fields of orders 2, 3, 5,
and 7. Exhaustive subspace enumeration covers the two ternary cubic systems
over the field of order two, not all systems. A successful run exits with
status 0 and ends with `PASS: finite checks only; no generic division or EGH certification.`
These calculations do not prove the geometric lift, generic division, or the
universal theorems.

## Citation

Peiwei Wu and Qian Peng. *The Eisenbud–Green–Harris conjecture for equal
degrees in arbitrary characteristic*. Preprint, version 2.0.0, December 19, 2026.
See `CITATION.cff` for the preferred citation and `.zenodo.json` for the
deposit metadata.

The earlier edition, version 1.0.0 (Zenodo DOI `10.5281/zenodo.25393458`),
treated quadrics and prime powers in matching characteristic. That DOI
identifies the earlier edition only.
