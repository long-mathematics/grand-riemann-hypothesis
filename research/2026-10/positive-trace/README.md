# Positive traces of logarithmic derivatives

Recovered from the October 2026 discussion “Self Convolution Tricks”. The continuation of the prime-weighted class-number sum in (6) is an open hypothesis in this argument. The reduction uses positive weights and a finite cuspidal eigenbasis.

## The residue identity

Let $F_1,\ldots,F_m$ be nonzero holomorphic functions on a domain $D$, and let $w_j>0$. Define
```math
\mathscr D(s)
=
-\sum_{j=1}^m w_j\frac{F_j'(s)}{F_j(s)}.
```

If $\rho$ is a zero of one or more $F_j$, then
```math
\mathop{\mathrm{Res}}_{s=\rho}\mathscr D(s)
=
-\sum_{j=1}^m w_j\mathop{\mathrm{ord}}\nolimits_\rho F_j<0.
```

Therefore:

$$
\boxed{
\mathscr D\text{ holomorphic on }D
\quad\Longrightarrow\quad
F_j\ne0\text{ on }D\text{ for every }j.
}
\tag{1}
$$

The residues have the same sign. They cannot cancel.

This is fundamentally different from averaging $L$-values:
```math
\sum_j w_jL(s,\pi_j)
```
can be nonzero even when an individual summand vanishes. A positive average of $-L'/L$, by contrast, retains every zero as a pole.

The holomorphy assumption on the $F_j$ matters. Poles of the original functions would contribute residues of the opposite sign. That is one reason to work on the **cuspidal spectrum from the outset**, and to remove any Eisenstein contributions explicitly.

## Application to full-level holomorphic cusp forms

Start with the finite-dimensional space
```math
S_k=S_k(\mathrm{SL}_2(\mathbb Z)),
\qquad k\ge4\text{ even}.
```
Let $\mathcal B_k$ be its basis of normalized Hecke eigenforms, and use unitary normalization:
```math
\lambda_f(p)=a_f(p)p^{-(k-1)/2}.
```

Consider
```math
\mathscr D_k(s)
=
-\sum_{f\in\mathcal B_k}\frac{L'(s,f)}{L(s,f)},
\tag{2}
```
where $L(s,f)$ denotes the unitary-normalized standard $L$-function.

Initially, for $\Re s>1$,
```math
\mathscr D_k(s)
=
\sum_p\sum_{m\ge1}
\frac{\log p}{p^{ms}}
\sum_{f\in\mathcal B_k}
\bigl(\alpha_f(p)^m+\beta_f(p)^m\bigr).
\tag{3}
```
The standard analytic continuation of these cuspidal $L$-functions and their Hecke interpretation are part of the classical automorphic theory.

Set
```math
C_k(p)=\sum_{f\in\mathcal B_k}\lambda_f(p).
```
This is the trace of the normalized Hecke operator, not an unknown coefficient attached to one chosen $f$.

The Eichler–Selberg trace formula gives an explicit arithmetic expression. Let
```math
\frac1{1-tz+nz^2}
=
\sum_{j\ge0}P_j(t,n)z^j,
```
and let $H(D)$ be the Hurwitz–Kronecker class number with the standard weights. For prime $p$,
```math
\boxed{
C_k(p)
=
-p^{-(k-1)/2}
-\frac1{2p^{(k-1)/2}}
\sum_{t^2<4p}
P_{k-2}(t,p)H(4p-t^2).
}
\tag{4}
```
This is the prime specialization of the trace formula; Popa–Zagier gives an algebraic derivation through Hecke actions on period polynomials.

Equivalently, using the Chebyshev polynomial $U_{k-2}$,
```math
C_k(p)
=
-p^{-(k-1)/2}
-\frac1{2\sqrt p}
\sum_{t^2<4p}
U_{k-2}\!\left(\frac{t}{2\sqrt p}\right)
H(4p-t^2).
\tag{5}
```

Thus we can take $B$ to be the explicit prime-weighted class-number distribution
```math
\boxed{
\mathfrak B_k(s)
=
\sum_p C_k(p)\log p\,p^{-s},
}
\tag{6}
```
with $C_k(p)$ defined geometrically by (4), rather than spectrally.

The prime-power terms $m\ge2$ in (3) are holomorphic on $\Re s>1/2$, using the tempered bounds for these holomorphic forms. Consequently,
```math
\mathscr D_k(s)=\mathfrak B_k(s)+R_k(s),
\qquad
R_k\text{ holomorphic on }\Re s>1/2.
\tag{7}
```
Those local bounds come from the geometric theory underlying Deligne’s theorem.

Combining (1) and (7) gives an exact reduction:

> **Trace-to-QRH reduction.** If the geometric distribution $\mathfrak B_k(s)$ continues holomorphically to $\Re s>\beta$, where $1/2<\beta<1$, then every standard $L(s,f)$, $f\in\mathcal B_k$, is zero-free there.

Run `python3 check_prime_traces.py` to compare the unnormalized class-number expression with independent Fourier coefficients. The checker covers every prime through 47 in six weights. It checks the finite trace formula and its normalization.
