# Grand Riemann hypothesis: dihedral folding research

**Status: rigorous partial results and explicit obstructions; no new RH proof.**

This repository records an attempt to use Rankin–Selberg self-convolution,
completely positive folding, and related kernel constructions for a family
outside the stated scopes of the Alpöge–Anthropic and Swaminathan–Axiom results
inspected on 29 November 2026. It is a research record, not a Lean formalization.
The external scope comparison is pinned in [SOURCE_STATUS.md](SOURCE_STATUS.md).

## New: transfer of the ERH mechanism and quasi-RH audit

The [second research note](output/erh_transfer.pdf) studies the actual
arithmetic determinant construction and attempts to transfer it to this family.
It adds the following fully stated reductions and identities:

- A direct Landau criterion: the exactly centered one-sided bound
  $R_\rho(y)\le C_\varepsilon y^{\theta-1+\varepsilon}$ implies
  zero-freeness for $\Re s>\theta$. No auxiliary twist, zero-density
  estimate, or advance exclusion of real zeros is needed for this direct target.
- An exact Rankin–Selberg finite-part formula at level 23 and its
  Fricke/Kronecker-limit simplification to a relative entropy identity.
- The permutation augmentation
  $\operatorname{End}\rho\oplus1=P_3\oplus P_2$, with character
  values $(5,1,2)$; primitive class projection is integral away from 3.
- A quantitative determinant criterion for weaker exponents, together with
  the finite-place, metric, and congruence estimates still missing.
- An unbounded sequence of shifted eta kernels with nonreal transform zeros,
  excluding an eventual large-shift closure argument. The target at level 23
  remains distinguished by its Hecke eigenform structure.
- An audit of the proposed quasi-RH fallback. **Quasi-RH is already covered
  for this family.** Cureton–Thorner state $31/32$, Hu states $7/8$, and the
  strongest primary preprint located in this audit, Liu's Theorem 7.33
  (20 November 2026), states a boundary near $0.873332637445905$ for all
  unitary Hecke characters. The note distinguishes the reported formalizations
  from the newest paper's formalization in progress. We did not rebuild them.

The determinant transfer and an improved zero-free exponent are **not proved**.
The entropy identity fixes an analytic constant; it does not identify the
primitive arithmetic metric required by the determinant argument.

For the normalized eigenform $f=\eta(z)\eta(23z)$, set
$H(z)=y|f(z)|^2$, $\kappa=\int H\,d\mu=3\log\alpha$,
$d\nu=H\,d\mu/\kappa$, and $d\mu_0=d\mu/(8\pi)$. The resulting identity is

$$
\frac{L'}L(1,\epsilon_{-23})+\frac{L'}L(1,\rho)
=2\gamma+\log\frac{8\pi^2}{23^{3/2}\kappa}
-D_{\mathrm{KL}}(\nu\Vert\mu_0).
$$

An [independent numerical check](output/eta23_entropy_check.json) compares
a one-dimensional Mellin derivative with integration on the 24 modular
tiles. It is a floating-point normalization check, not a zero verification
or a rigorous numerical certificate. The exact identity has a proof in the note.

- [Transfer note (PDF)](output/erh_transfer.pdf)
- [Transfer note source](papers/erh_transfer.tex)
- [Independent entropy calculation](scripts/eta23_entropy_check.py)

## Target family

Let $K$ be imaginary quadratic of fundamental discriminant $-D$, and let
$\chi:\mathrm{Cl}(K)\to\mu_3$ be nontrivial. Set

$$
\rho=\operatorname{Ind}_{G_K}^{G_{\mathbb Q}}\chi,
\qquad F_D(s)=L(s,\operatorname{End}\rho)
            =\zeta_K(s)L_K(s,\chi).
$$

The cyclic cubic extension cut out by $\chi$ has normal closure over
$\mathbb Q$ with group $S_3$ and noncentral complex conjugation. Its cubic
subfield has signature $(1,1)$, so it is neither totally real nor CM.

The first example is

$$
K=\mathbb Q(\sqrt{-23}),\quad
E=\mathbb Q(\alpha),\quad\alpha^3-\alpha-1=0,
\qquad L_K(s,\chi)=L(s,\eta(\tau)\eta(23\tau)).
$$

The unknown target occurs in
$\zeta_E=\zeta L_K(\chi)$ and
$\zeta_H=\zeta_K L_K(\chi)^2$.

## Main proved estimate

For the **complete centered Weil form** of $F_D$, including the conductor,
gamma, finite-prime, and signed endpoint-pole terms, the note proves

$$
Q_{D,L}(G)\geq\kappa\|G\|_2^2,\qquad\kappa>0.635,
\qquad 0<L\leq\frac{\log3}{2},\quad G\in C_c^\infty(-L,L),
$$

uniformly for the whole family above. The precise constant is certified by
exact rational intervals:

$$0.6352426850078<\kappa<0.6352426850079.$$

The proof uses the exact archimedean kernel, pole cancellation, disjoint
support estimates for long shifts, and the only nonzero prime correlation
in this window, at $2$. A reduced-form enumeration and a conductor comparison
make the bound uniform over all discriminants.

**Weil's criterion needs positivity for every support. That extension remains
unproved.** The estimate is not a finite-height zero verification and does not
prove RH for any member of the target family.

## Other established conclusions

| Result | Content and limit |
|---|---|
| Target-preserving self-fold | $\operatorname{End}\rho=1\oplus\epsilon_K\oplus\rho$ for order three. Ordinary self-convolution need not preserve a general anticyclotomic target. |
| Ramified complete positivity | The exact local coefficient is an inertia average of squared traces. Invariants are taken after forming $\operatorname{End}\rho$. |
| Actual finite theta insertion | Retaining the three class labels realizes the $S_3$ action in an integral theta block away from $3$; an unfolded Rankin–Selberg period contains $F_{23}$. This does not give the required growing determinant estimate. |
| Exact eta convolution | With $\phi(t)=e^{t/4}\eta(ie^t)$, its transform is $\Lambda(1/2+2iz,\chi_{12})$. The target transform is that of $\phi(t-a)\phi(t+a)$ at $a=\frac12\log23$. |
| Failure of general closure | Even the same eta kernel gives nonreal zeros at $a=\frac12\log(19/5)$, using $\eta(5\tau)\eta(19\tau)$ and Booker–Thorne. This form is not a Hecke eigenform; it is not a counterexample to automorphic GRH. |
| Multiplicity ceiling | For any pointwise nonnegative finite-group character, the multiplicity of an irreducible degree-$d$ target is at most $d$ times the trivial multiplicity. In the $S_3$ setting the target-to-pole ratio cannot exceed two. |
| CM comparison obstruction | The difference between the folded Weil form and that of $\zeta_K^2$ takes both signs, even after both pole moments vanish. |
| Global base obstruction | The form before restoring the pole term has a negative even direction at large support. Under RH, the odd Schur estimate must approach its threshold exponentially closely. |

The eta route also identifies an exact **unproved** target: total nonnegativity
of all Toeplitz minors formed from factorially normalized even kernel moments.
Positive moment Hankel matrices, which follow immediately from a positive
kernel, do not imply those Toeplitz inequalities.

## Read the note

- [Complete research note (PDF)](output/dihedral_folding.pdf)
- [Main LaTeX source](papers/dihedral_folding.tex)
- [Bounded-support theorem and proof](papers/sections/support.tex)
- [Eta convolution and counterexamples](papers/sections/eta_convolution.tex)
- [Global positivity obstructions](papers/sections/global_obstructions.tex)
- [Exact constant and discriminant certificate](scripts/s3_support_certificate.py)
- [Finite algebraic checks](scripts/check_finite_identities.py)
- [Verification record](VERIFICATION.md)

## Reproduce

Python 3 with its standard library is sufficient for the certificates:

```sh
make check
```

To rebuild the PDF, install a standard LaTeX distribution with `latexmk`,
`pdflatex`, `amsmath`, `amsthm`, `mathtools`, `lmodern`, `microtype`, and
`hyperref`, then run:

```sh
make pdf
```

The second note is built with `make transfer-pdf`. The optional
`make entropy-check` requires `numpy` and `mpmath` in addition to Python 3.

Alternatively, with Tectonic and its bundle available:

```sh
make pdf PDF_ENGINE=tectonic
```

Intermediate TeX output goes in the ignored `build/` directory; the PDF is
copied to `output/dihedral_folding.pdf`.

## What would finish the argument

The missing inequality is $Q_{D,L}(G)\geq0$ for **all** $L>0$.
A successful arithmetic approach would have to identify the complete
expression with a positive object while controlling exact finite valuations,
archimedean normalization, and the growing-support pole cancellation.
A successful eta approach must use the level-$23$ Hecke eigenform structure
to distinguish it from the explicit level-$95$ counterexample.

The classical identities and explicit reductions here are not claimed as
original discoveries. The purpose is to preserve a fully normalized attempt,
proved bounds, and the precise places where attractive shortcuts fail.
