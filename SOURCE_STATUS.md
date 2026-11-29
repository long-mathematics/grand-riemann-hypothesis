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
