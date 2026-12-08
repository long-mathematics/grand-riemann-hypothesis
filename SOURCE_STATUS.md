# Scope and source record

## December 7 statement archive

The December 7, 2026 announcement was checked against `statements_only.tar.gz`
(SHA-256 `8320c39d8c43ba74d4ba5d3b2e3bb87a6340764d1c2e5d923d3f99f848636796`).
Each of its 41 Lean files contains `theorem statement : Statement := sorry`.
In `ExtendedRiemannHypothesis.lean` the quantifier ranges over **every**
number field $F$. The stated entire function agrees with $(s-1)\zeta_F(s)$
to the right of one. Every zero in the open right half-plane is asserted
to have real part $1/2$. This inspection establishes the scope of the
statement. The archive supplies no proof of it.

For the standard factor $A$ of either cubic, let $C$ be the cubic field,
$K$ the quadratic resolvent and $E$ the splitting field. The permutation
representation on three roots and the regular representation of $S_3$ give

$$
\zeta_C(s)=\zeta(s)A(s),\qquad \zeta_E(s)=\zeta_K(s)A(s)^2.
$$

In the open critical strip the other factors have no poles. Thus a zero
of $A$ there would be a zero of both Dedekind zeta functions, even if
another factor vanished at the same point. ERH for just $C$ would suffice.
More generally, for a nontrivial finite-order Hecke character over a
number field, take the abelian extension cut out by the character.
Its Dedekind zeta factors into the base zeta and the nontrivial Hecke
factors, which are entire. The same implication applies to these dihedral
inductions. Neither the separate Artin holomorphy announcement nor an
entire-quotient conjecture is needed. All uses of the announced ERH here
are conditional. See the [transfer argument](papers/erh_transfer.tex).

## Earlier scope comparisons

The original scope and quasi-RH audit below is dated 29 November 2026.
The Langlands–Tunnell and Ramanujan–Petersson follow-up at the end is dated
30 November 2026. The dates identify separate source inspections.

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
  weight-one example of discriminant $-23$ following Proposition 14:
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

## Langlands–Tunnell and Ramanujan–Petersson follow-up

Inspected on **30 November 2026** (America/New_York):

| Source | Pinned revision | Relevant scope and review limits |
|---|---|---|
| [Sahibzada Allahyar, Langlands–Tunnell GRH preprint](https://github.com/sahibzada-allahyar/math/blob/1933d006559ec58fed13389b03536855779f7768/preprint/langlands-tunnell-grh/grh_langlands_tunnell_maass_forms.pdf) | `1933d006559ec58fed13389b03536855779f7768` | Theorem 1.1 assumes even finite-image two-dimensional Artin representations; Proposition 1.5 explicitly excludes odd weight-one forms. Read all eight pages and the accompanying Lean archive. Static source audit only; no Lean rebuild. |
| [Axiom Ramanujan–Petersson](https://github.com/AxiomMath/RamanujanPetersson/tree/dd91d581966c5c49e9b1221afe2530e326718dba) | `dd91d581966c5c49e9b1221afe2530e326718dba` | Holomorphic cusp eigenforms of weight at least 2, arbitrary level and character. Read the technical report and the finite power-sum lemma in `RamanujanPetersson/Gamma0/Analysis/PowerSumPoly.lean`; polynomial error tolerance is already in the source. |

The Allahyar PDF has Git blob SHA
`fa88205e6b36a791c7d573a4facae0d35992a318`; the Lean archive has blob SHA
`3a2847f1e34c1dd13fa8e6f9b8d6f6c83b62c14a`.

The Lean package proves substantive field-classification and finite-group
lemmas, followed by conditional analytic deductions. Its Maass interface
takes arbitrary `zetaOf`/`LFunc` functions, ERH, nonvanishing at 1, and the
decisive pointwise product identity as inputs. Its projective-type tag is
not linked to the recorded representation's image. Chebotarev inputs
include the explicit-formula and zero-sum estimates. The same-function
reflection interface also needs conjugation or a contragredient pair for
general non-self-dual applications. No `sorry`/`admit` placeholders or
custom axiom declarations were found in the source scan; this is not a
fresh kernel build or certification of the missing instantiations.

Two printed algebraic prescriptions need local correction: the inverse
on the cochain in Lemma 2.2(b), and the impossible assignment of opposite
signs to conjugate disjoint transpositions in the degree-three `S4` case
of Proposition 2.3. The corrected constructions are given in the
[third note](papers/central_conjugation_descent.tex); they preserve the
underlying extension and monomiality conclusions.

For the conditional Brauer extension we use Brian Conrad,
[*L-functions and Dirichlet density for global fields*](https://math.stanford.edu/~conrad/252Page/handouts/dirdensity.pdf),
Section 4, especially Theorem 4.7, Artin induction formalism, and the
finite-order Hecke nonvanishing discussion. Negative Brauer exponents are
harmless where every Hecke factor is a holomorphic unit. The resulting
off-critical-line assertion is recorded without a priority claim; poles
on the critical line remain unresolved in the general Artin case.

The prime-trace comparison uses the Laguerre bound in
[NIST DLMF 18.14.8](https://dlmf.nist.gov/18.14.E8).
The fixed-interval criterion is proved directly in the note, including
the distinction from infinite-height mean square. It incorporates our
earlier trace-coherence discussion but supplies no new estimate for the
actual prime sum. Our odd finite-image family already has local roots
of unity; no new RP bound is needed for that local input.

## Literature checked on 1 December 2026

The Lean FRO and Mathlib Initiative published their joint verification of rational RH. Sutherland records independent exact-statement and proof checks for the Dirichlet results. Our rational and quadratic applications use these statements. [Joint verification](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/) · [Independent checks](https://math.mit.edu/~drew/grh/)

The totally real and CM deductions do not cover the specific nontrivial cubic class character over the imaginary quadratic field of discriminant −23. The cubic subfield defined by $X^3-X-1$ has signature $(1,1)$. The separate discriminant $+148$ example is totally real. Hu’s $7/8$ zero-free half-plane does apply to the target and suffices for the ordinary prime sum used in the partial index bound. The strongest global index exponent located here is still approximately 0.873332637445905 via Liu’s Theorem 7.33 and rational RH. We used the authors’ statements and did not rebuild their formal archives. [Axiom](https://hexagonmath.org/2611.01389v1) · [Liu on totally real and CM fields](https://hexagonmath.org/2611.01371v3) · [Jaswal](https://hexagonmath.org/2611.01307v1) · [Hu](https://hexagonmath.org/2610.00216v2) · [Liu on unitary Hecke characters](https://hexagonmath.org/2611.00741v1)

The index argument draws on Vaughan’s identity, derivative estimates for exponential sums, Vaaler’s trigonometric approximation, and Ingham’s oscillation method. The order-23 Jacobi-sum calculation uses the Gross–Koblitz valuation formula. The adjacent arXiv work on generalized factorial determinants gives a setting for local carry and global metric comparisons. [Vaughan](https://doi.org/10.4064/aa-37-1-111-115) · [Vaaler](https://doi.org/10.1090/S0273-0979-1985-15349-2) · [Ingham](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1942.Ingham.pdf) · [Gross–Koblitz](https://annals.math.princeton.edu/1979/109-3/p06) · [Diaz](https://arxiv.org/abs/2607.26321) · [Diaz–Normanyo](https://arxiv.org/abs/2603.13720)

## Finite verification and CM formal groups

Ng’s §4.3.5 tabulates 1,736 zeros of this exact conductor-23 factor through height 972.2 and gives the first ordinate as 5.1156833287. The original independent certificate reached 2,048. The extended certificate reaches 4,096 and contains 9,188 simple positive-ordinate zeros. Booker discusses rigorous finite-height verification for Artin functions and Bellotti and Wong give recent general zero-count bounds. The infinite upper-ordinate range is still open for the cubic character. [Ng, thesis](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=77) · [Booker](https://arxiv.org/abs/math/0507502) · [Bellotti–Wong](https://arxiv.org/abs/2606.31441)

Helfgott’s proof supplies an example where a finite computation and an analytic tail cover all cases with overlapping ranges. The corresponding analytic tail is missing here. The local arithmetic uses the height-one case of Lubin–Tate deformation theory and integral extension of CM endomorphisms at good primes. [Helfgott](https://arxiv.org/abs/1312.7748) · [Helfgott–Platt](https://arxiv.org/abs/1305.3062) · [Lubin–Tate](https://www.numdam.org/articles/10.24033/bsmf.1633/) · [Katz, Appendix II](https://web.math.princeton.edu/~nmk/old/highercong.pdf) · [Néron Models](https://link.springer.com/book/10.1007/978-3-642-51438-8)

## Compact companion estimates, 1 December 2026

Rezvyakova’s Lemma 2 gives a zero-density estimate for the individual class-character functions of an imaginary quadratic field. It implies the summability of the reciprocal ordinates a fixed distance to the right of the critical line, used to isolate one displaced pair with a positive compactly supported average. A recent family result of Wang averages different Hecke characters. Zeng’s 1 December reconstruction treats primitive Dirichlet characters. Jaswal’s cubic example has discriminant +148 and is totally real. The latter results do not supply the requested bound at −23. [Rezvyakova](https://doi.org/10.4213/im9664e) · [Wang](https://arxiv.org/abs/2503.17967) · [Zeng](https://hexagonmath.org/2612.00071v1) · [Jaswal](https://hexagonmath.org/2611.01307v1)

## Two-prime comparisons, 1 December 2026

Ford and Sneed study semiprime biases in Dirichlet progressions under two zero hypotheses. Their variable ranges and statistic differ from the compact product window and cubic Frobenius traces considered here. Kadlec’s audit includes conditional level-23 transfer statements. Liu’s stated bound for unitary Hecke characters gives the numerical specialization of the exponent in our double explicit formula. None of these inputs supplies the outstanding subpower bound. The finite experiment uses Platt’s verified Dirichlet and zeta zero heights, as well as the repository’s level-23 brackets. [Ford–Sneed](https://arxiv.org/abs/0908.0093) · [Kadlec](https://hexagonmath.org/2611.01152v2) · [Liu](https://hexagonmath.org/2611.00741v1) · [Platt on Dirichlet zeros](https://arxiv.org/abs/1305.3087) · [Platt on zeta zeros](https://doi.org/10.1090/mcom/3198)


## Literature checked on 2 December 2026

Liu’s arXiv paper on totally real and CM fields covers finite-order Hecke characters under a condition on the extension they cut out. For the cubic class character over the imaginary quadratic base, the extension has noncentral complex conjugation. The new preprint on Connes’s cutoff trace formula by Alderliefste, Corollaries 1.7 and 1.8, gives convergence to the harmonic measures of the zeros in this sector. Equality with the Weil distribution still requires RH. Its degree-two mean-value argument in Lemma 8.3 does apply to the sharp combined-dilate estimate. [Liu](https://arxiv.org/abs/2612.00545) · [Alderliefste](https://hexagonmath.org/pdf/2612.00155v1) · [Dirichlet theorem checks](https://math.mit.edu/~drew/grh/)

Helfgott’s treatment of irreducible quadratic forms in Section 3.3 of his thesis gives parity estimates over lattice regions. Granville and Koukoulopoulos’s Theorems 1 and 5 give cancellation to each fixed logarithmic order for the projected primitive coefficients using the cubic splitting table. The square-root upper bound for this particular parity sum remains open. [Helfgott](https://arxiv.org/abs/math/0305435) · [Granville–Koukoulopoulos](https://arxiv.org/abs/1710.01389)


## Inputs to the marked prime-factor estimates

The transfer uses the verified rational and quadratic Dirichlet zero theorems and the classical degree-two mean-square bound. Alderliefste’s Lemma 8.3 gives a derivation of the latter from the functional equation and Dirichlet-polynomial mean values. Neither input assumes the desired zero statement for the cubic class character. [Dirichlet theorem checks](https://math.mit.edu/~drew/grh/) · [Degree-two mean value](https://hexagonmath.org/pdf/2612.00155v1)

Montgomery and Vaughan’s Hilbert inequality gives a mean-square estimate for a Dirichlet polynomial with an error controlled by its frequency gaps. Applied to the completely split prime frequencies, it gives the bound for the perturbed count averaged over $T\le t\le2T$ when $T\ge x$. The fixed interval $1\le t\le2$ requires an additional estimate. [Montgomery–Vaughan](https://doi.org/10.1112/jlms/s2-8.1.73) · [Marked-count proof](papers/level23_marked_transfer.tex)

The sharp fixed-interval estimate uses the power-saving zero-density estimate for one nontrivial ideal-class character in Rezvyakova’s Lemma 2, together with the degree-two second moment. Hu’s zero-free half-plane gives the specialization of the frequency projections for scale parameter at least four. [Rezvyakova](https://arxiv.org/abs/2411.18492) · [Hu](https://hexagonmath.org/2610.00216v2)

## December 3 check of the totally real and CM scope

Liu's Theorems 1.1–1.4 specify a totally real or CM splitting field for the finite Artin parameter and for the finite-order character used in cyclic induction. At conductor 23, conjugation exchanges the two cubic characters and the field they cut out fails this condition. The character calculation in the linked note also rules out a deduction using virtual combinations of these induction identities alone. [Liu, arXiv:2612.00545v1](https://arxiv.org/html/2612.00545v1#S1) · [Induction and formal zero orders](papers/level23_transfer_orders.tex)

## Cohen–Lenstra and cubic fields with prescribed resolvent, 3 December 2026

Pagano’s two posted manuscripts give a mean of 2 for the size of 5-torsion over negative fundamental discriminants and an upper bound for the second moment of 3-torsion. The release reports an internal formalization. The pinned directory contains the manuscripts and README. The latter says that Lean source will follow. The second-moment theorem implies our upper bound for the absolute third moment of two-prime traces when averaged over discriminants. The fixed-resolvent conductor formula comes from the classical work of Cohen and Thorne. Our one-sided criterion concerns conductors in that fixed-resolvent count. [5-torsion manuscript](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/cohen_lenstra/average_5_torsion.pdf) · [3-torsion manuscript](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/cohen_lenstra/second_moment_3_torsion.pdf) · [Release](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/cohen_lenstra) · [Cohen and Thorne](https://arxiv.org/abs/1301.3563)

## Sources checked on 5 December 2026

The Weng manuscript proves a circle theorem for pure higher-rank zeta functions of curves of genus at least three over finite fields. The Duursma manuscript treats the zeta polynomials of extremal enumerators in the four classical Gleason rings. Their phase and real-zero arguments motivated the tests on our number-field functions. For generalized Laguerre expressions, rStation paper 41 gives a growing-order theorem for the ordinary Riemann xi-function. Blomer's bound for positive binary Epstein series gives the critical-line exponent 1/3 in our degree-two calculation. Sugiyama's Theorem 4.1 identifies the two theta series at conductor 108. [Weng manuscript](https://github.com/long-mathematics/weng-higher-rank-zeta/tree/fd3c2fa2f33532ec66d3131299f546536b10acd3) · [Duursma manuscript](https://github.com/long-mathematics/duursma-extremal-enumerators/tree/64f007eb03f690efcf92ec2607ffbd539d2c47f7) · [Growing-order Laguerre inequalities](https://rstation.ai/problems/riemann_hypothesis/papers/41) · [Blomer](https://arxiv.org/abs/1602.02326) · [Sugiyama](https://doi.org/10.14992/00015567)

The DeepMind Cohen–Lenstra directory still contains Pagano's two 3 December manuscripts. Their estimates concern averages over quadratic fields. Our fixed-field short-cofactor sign uses the level-23 Frobenius classes directly. [Release at the latest directory commit](https://github.com/google-deepmind/superhuman/tree/cec5818b73529a492d37c2cdc09e45d21dd368a0/cohen_lenstra) · [Fixed-field result](papers/level23_principal_cofactor_masks.tex)


## Masullo's original draft and the covariance comparison, 5 December 2026

The original 940-page PDF has SHA-256 `e039d3f6cf0a4b14f03c7edb85097752dd65c0a2fe543c76fe992be234f97bf5`. In §11.3.2 we checked the cutoff in (11.3.2.3) against the claimed local value. Section 12.3 leaves the global comparison to be supplied. Theorem 13.3.1.1 uses moment constraints and capped critical-line multiplicities. Theorem 13.3.1.2 is a placeholder. The official site preserves the November 20 release. [Masullo, pp. 492–496](https://math216.wordpress.com/wp-content/uploads/2026/11/the-music-of-the-primes.pdf#page=492) · [Chapters 12–13](https://math216.wordpress.com/wp-content/uploads/2026/11/the-music-of-the-primes.pdf#page=514) · [Author's site](https://sites.google.com/view/tmotp/home) · [Naslund's local calculation](https://github.com/enaslund/rh-verification/blob/f7d53baf0d09c5557a4dcd85c6e8efa0a3822064/review/trace-formula-obstructions.tex)

Proposition 6.3 of the separate November 21 companion motivates our prime-pair calculation. We center the cubic trace inside each shrinking prime interval, use its diagonal second moment, and derive a sign criterion for an integer count of semiprimes. The companion's proposition concerns the rational von Mangoldt sum. [Companion, pp. 39–40](https://anayebi.github.io/files/human_grh_unresolved.pdf#page=39) · [Cubic two-prime theorem](papers/cubic_prime_covariance.tex)


## Mean squares and zero density for cubic prime-pair sums, 5 December 2026

The centered prime-pair calculation uses a local version of Cramér’s conditional mean-square argument. The note gives the zero-sum proof for each individual weight-one factor. Booker, Milinovich and Ng’s Theorem 1.1 and the second moment of Barrett and coauthors allow us to remove semiprimes from the companion coefficients. [Brent, Platt and Trudgian](https://arxiv.org/abs/2008.06140) · [Booker, Milinovich and Ng](https://arxiv.org/abs/1707.01576) · [Barrett et al.](https://arxiv.org/abs/1410.7765)

Cossaboom’s Theorem 4.2 supplies a piecewise bound for the number of zeros of a cuspidal GL(2) function to the right of a fixed line. Its exponent determines how far a sharp prime-pair cap can detect a displaced zero. Proposition 9.2 supplies the short-interval input for an averaged upper cutoff. For that averaged cutoff we also give a separate calculation conditional on Hu’s reported seven-eighths zero-free half-plane. [Cossaboom](https://arxiv.org/html/2609.27715v1) · [Pintz](https://arxiv.org/abs/2408.00617) · [Balog and Ono](https://uva.theopenscholar.com/files/ken-ono/files/062.pdf) · [Hu, version 2](https://hexagonmath.org/2610.00216v2)
