# Scope and source record

Inspected on **29 November 2026**. The table records the statements announced
by the referenced projects. This work did not rebuild or independently audit
their Lean developments, and its partial theorems do not assume their RH results.

| Source | Pinned revision | Relevant stated scope |
|---|---|---|
| [Anthropic readable GRH repository](https://github.com/lsernau/grh-lean/tree/72fead102f663d5c7a407964a13dc0cf9d977207) | `72fead102f663d5c7a407964a13dc0cf9d977207` | RH and Dirichlet GRH. README states machine checks have passed and no mathematician has read the entire development. |
| [Axiom totally real ERH repository](https://github.com/AxiomMath/erh-totally-real/tree/c578e9b1b80b7d649bde82eb8f0ff02d176ae301) | `c578e9b1b80b7d649bde82eb8f0ff02d176ae301` | Totally real zeta functions; uniform-sign finite Hecke characters over totally real fields; CM zeta functions and norm-composed Dirichlet twists; conditional on three stated literature inputs. |
| [Axiom preprint scope section](https://github.com/AxiomMath/erh-preprint/blob/529cccf451fbbf53b29e4b93b6ef904cb2327567/sections/scope.tex) | `529cccf451fbbf53b29e4b93b6ef904cb2327567` | Explicitly stops at totally real/CM fields and uniform signs; identifies both an archimedean size defect and missing forced divisibility in the incompatible non-CM setting. |

## Mathematical primary sources used

- Don Zagier, *Elliptic Modular Forms and Their Applications*, the
  discriminant-$-23$ weight-one example following Proposition 14:
  <https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf>.
- LMFDB field `3.1.23.1` and Artin representation `2.23.3t2.b.a`:
  <https://www.lmfdb.org/NumberField/3.1.23.1> and
  <https://www.lmfdb.org/ArtinRepresentation/2.23.3t2.b.a>.
- J. C. Lagarias, *Li coefficients for automorphic L-functions*,
  Ann. Inst. Fourier 57 (2007), 1689–1740:
  <https://doi.org/10.5802/aif.2311>. Used for the explicit-formula framework;
  the note derives its particular scalar and gamma normalization explicitly.
- NIST DLMF §§5.9 and 5.11, especially the positive-real remainder bound for
  the digamma expansion: <https://dlmf.nist.gov/5.11>.
- David Savitt, *An elementary proof of Newman's eta-quotient theorem*,
  Theorem 1.1 and Remark 1.2:
  <https://math.jhu.edu/~savitt/papers/pdfs/newman.pdf>.
- Andrew R. Booker and Frank Thorne, *Zeros of L-functions outside the
  critical strip*, **corrected** arXiv version `1306.6362v2`, Theorem 1.1:
  <https://arxiv.org/abs/1306.6362v2>. This version includes arbitrary weight
  and level on Γ₁(N), so the weight-one level-95 example is within scope.
- Albert Edrei, *Proof of a conjecture of Schoenberg on the generating
  function of a totally positive sequence*, Canadian J. Math. 5 (1953),
  86–94: <https://doi.org/10.4153/CJM-1953-010-3>.

The present proofs and calculations were developed from the ongoing
completely positive folding and CM theta work. No external source repository
was copied into this repository. Bibliographic references identify the
classical results used, and no claim of priority is made for the reductions.

## ERH mechanism and quasi-RH follow-up

The transfer note reads the actual `overview.tex`, `inputs.tex`,
`reduction.tex`, and `scope.tex` at the Axiom preprint revision pinned above.
The marked period identity, Frobenius exit gains, lower coefficient witness,
and odd Selmer comparison are treated as parts of that source construction;
they are not assumed to extend to our class character.

Additional primary sources inspected on 29 November 2026 (America/New_York):

| Source | Located statement and scope | Status recorded by source |
|---|---|---|
| [Cureton–Thorner, Hexagon 2610.00200v2](https://hexagonmath.org/2610.00200v2) | Theorem 1.1 / Corollary 1.2: every number field and finite-order Hecke character, zero-free for $\Re s>31/32$. | Accompanying [Lean repository](https://github.com/AxiomMath/DedekindZetaZeroFree). |
| [Hu, Hexagon 2610.00216v2](https://hexagonmath.org/2610.00216v2) | Theorem 1.2: every unitary Hecke character over every number field, boundary $7/8$. | Reports comparator-checked formalization; [repository](https://github.com/Rogerhu12/hecke-seven-eighths) reports only the three standard axioms. |
| [Liu, Hexagon 2611.00741v1](https://hexagonmath.org/2611.00741v1), 20 November 2026 | Theorem 7.33: every unitary Hecke character, boundary $\theta_G\approx0.873332637445905$. Section 7.2 gives the reference-length saturation used in our shortcut check. | Preprint; Lean formalization in progress. |

These are reported theorem statements, not fresh proof certifications by this
project. They show that an unspecified quasi-RH claim for the present family
is not a new target. The newest bound is the strongest located in this audit,
not an assertion that no other preprint improves it.

The transfer note also uses W. Duke and Y. Li,
[*Harmonic Maass forms of weight one*](https://www.math.ucla.edu/~wdduke/preprints/weight%20one.pdf),
Section 3, for the Rankin–Selberg normalization and Kronecker limit convention,
and H. Darmon, M. Harris, V. Rotger and A. Venkatesh,
[*The derived Hecke algebra for dihedral weight one forms*](https://web.mat.upc.edu/victor.rotger/docs/DHRV.pdf),
for the existing elliptic-unit/derived-Hecke comparison. These do not provide
the new growing determinant estimate asserted as missing in our note.
