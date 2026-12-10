# Real-axis approximation and the sign of the Weil jump kernel

The October 7 Connes discussion gives a compactness criterion for real-rooted transforms, a sharp obstruction to pointwise positivity of the full semigroup, and a conditional estimate for the prime contribution. The operator is on the centered interval $(-\ell,\ell)$ with $\ell=\log\lambda$. The [later Weil-form manuscript](../../november/connes_rh_consequences_and_gaussian_proof.tex) records the spectral framework and references. The real-zero theorem of Connes and van Suijlekom and the prolate approximants of Connes, Consani and Moscovici are external inputs. The hypothesis of the application, including identification of the ground-state line and convergence of its transforms, remains open.

### Local real-axis convergence lemma

Let $F_n$ be real, even entire functions of exponential type, all of whose zeros are real. Suppose
```math
F_n(x)\longrightarrow F(x)
```
uniformly on a real interval containing $0$, where $F$ is entire and $F(0)\ne0$.

Then $F_n\to F$ locally uniformly on all of $\mathbb C$, and every zero of $F$ is real.

**Proof.**

Shrink the interval to $[-r,r]$ so that $F$ has no zero there. Uniform convergence implies that, for sufficiently large $n$, $F_n$ also has no zero there and $F_n(0)\ne0$.

Hadamard factorization, exponential type, and evenness give
```math
F_n(z)
=
F_n(0)\prod_j\left(1-\frac{z^2}{t_{n,j}^2}\right),
\qquad t_{n,j}>r,
```
where the positive zeros are counted with multiplicity and
```math
\sum_jt_{n,j}^{-2}<\infty.
```
Evenness removes the linear exponential factor; exponential type excludes a quadratic exponential factor.

Fix $a\in(0,r)$. The ratios
```math
\frac{F_n(a)}{F_n(0)}
```
are positive and bounded away from zero. Therefore
```math
\begin{aligned}
-\log\frac{F_n(a)}{F_n(0)}
&=
\sum_j-\log\left(1-\frac{a^2}{t_{n,j}^2}\right)\\[0pt]
&\ge
a^2\sum_j\frac1{t_{n,j}^2}.
\end{aligned}
```
Hence
```math
\sup_n\sum_j\frac1{t_{n,j}^2}<\infty.
```

For every complex $z$,
```math
\begin{aligned}
|F_n(z)|
&\le
|F_n(0)|
\prod_j\left(1+\frac{|z|^2}{t_{n,j}^2}\right)\\[0pt]
&\le C_0e^{C_1|z|^2}.
\end{aligned}
```
Thus the sequence is locally bounded on the whole plane.

Every subsequence has a locally uniformly convergent further subsequence. Its limit agrees with $F$ on $[-r,r]$, so the identity theorem identifies it with $F$ everywhere. Therefore the whole sequence converges locally uniformly to $F$.

Finally, Hurwitz excludes nonreal zeros of $F$. ∎

### Application to the Connes program

On the real axis, Cauchy–Schwarz costs only
```math
|\widehat e_\lambda(x)|
\le
\sqrt{2\log\lambda}\,\|e_\lambda\|_2.
```

We therefore obtain the stronger conditional theorem
```math
\boxed{
\begin{gathered}
\text{The selected full Weil ground states satisfy the real-zero theorem,}\\[0pt]
\sqrt{\log\lambda}\,
\inf_{c\in\mathbb R}\|K_\lambda-cu_\lambda\|_2\longrightarrow0
\\[2mm]
\Longrightarrow\quad \mathrm{RH}.
\end{gathered}}
```

**No quasi-RH assumption is needed in this implication.**

Equivalently, the sufficient norm target is
```math
\boxed{
d_\lambda=o\!\left((\log\lambda)^{-1/2}\right),
}
```
not $o(\lambda^{-3/8})$.

Any positive power saving would more than suffice. An $L^1$ error tending to zero would also suffice. More weakly still, one can directly prove convergence of the Fourier transforms on a single short real interval.


## Threshold for positivity preservation

Our manuscript identifies
```math
A_\lambda
=
B_\lambda
+
|h_e\rangle\langle h_e|
-
|h_o\rangle\langle h_o|,
```
where $B_\lambda$ is the base operator and
```math
h_e(t)=\sqrt2\cosh(t/2),\qquad
h_o(t)=\sqrt2\sinh(t/2).
```
Thus
```math
A_{\lambda,+}=B_{\lambda,+}+|h_e\rangle\langle h_e|,
\qquad
A_{\lambda,-}=B_{\lambda,-}-|h_o\rangle\langle h_o|.
```
The pole term raises the even block and lowers the odd block—the unfavorable direction for preserving the base ordering.

Nor is this perturbation small in operator norm:
```math
\|h_e\|_2^2=2\ell+2\sinh\ell,
\qquad
\|h_o\|_2^2=2\sinh\ell-2\ell.
```
Both grow on the scale of $\lambda$.

More decisively, our combined continuous jump kernel is
```math
j(t)=w(t)-2\cosh(t/2),
\qquad
w(t)=\frac{e^{t/2}}{2\sinh t}.
```
Putting $x=e^t$,
```math
j(t)
=
-\frac{x^3-x-1}{\sqrt{x}(x^2-1)}.
```
This is the calculation underlying our explicit small-support theorem.

It also proves the converse statement for the **positivity-preserving mechanism**.

### Proposition: the full semigroup loses positivity beyond the small-support threshold

Let $r_0>1$ satisfy
```math
r_0^3-r_0-1=0.
```
For
```math
\lambda>\sqrt{r_0},
```
the full Weil operator’s semigroup is not positivity preserving in the ordinary pointwise cone of $L^2(-\ell,\ell)$.

**Proof.** Choose a displacement
```math
t_0\in(\log r_0,2\ell)
```
which is not one of the finitely many prime-power displacements present in the restricted operator.

Take nonnegative smooth functions $f,g$ with small disjoint supports separated by $t_0$. Make their supports sufficiently small that no prime-power translation couples them.

Since $j(t)<0$ near $t_0$, the off-diagonal operator kernel $-j(t)$ is positive there. Consequently,
```math
q_\lambda(f,g)>0.
```

But a positivity-preserving semigroup generated by a lower-bounded selfadjoint form requires
```math
q_\lambda(f,g)\le0
```
for nonnegative disjointly supported $f,g$. Equivalently, for these smooth vectors, the positive cross-form produces a negative first-order term in
```math
\langle f,e^{-sA_\lambda}g\rangle
```
as $s\downarrow0$. ∎


## Conditional discrepancy estimate

Assume the zero confinement giving the displayed Chebyshev estimate below.

For each fixed $\varepsilon>0$, the explicit formula applied to the zero confinement gives
```math
\psi(X)
=
\sum_{n\le X}\Lambda(n)
=
X+O_\varepsilon(X^{7/8+\varepsilon}).
\tag{1}
```
One obtains this by bounding the zero terms in a truncated explicit formula; the logarithmic factors can be absorbed into $X^\varepsilon$. The external input is precisely the fixed $7/8$ bound.

Partial summation now yields
```math
\sum_{n\le X}\frac{\Lambda(n)}{\sqrt n}
=
2\sqrt X+O_\varepsilon(X^{3/8+\varepsilon}).
\tag{2}
```

Indeed, writing $\psi(x)=x+E(x)$,
```math
\sum_{n\le X}\frac{\Lambda(n)}{\sqrt n}
=
\frac{\psi(X)}{\sqrt X}
+
\frac12\int_1^X\frac{\psi(x)}{x^{3/2}}\,dx,
```
and substituting (1) gives (2), with an immaterial constant absorbed into the error.

In logarithmic displacement coordinates, define the signed measure
```math
\nu(dt)
=
\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}\,
\delta_{\log n}(dt)
-
e^{t/2}\,dt,
\qquad t\ge0.
```

Equation (2) becomes
```math
\boxed{
|\nu([0,T])|
\ll_\varepsilon e^{(3/8+\varepsilon)T}.
}
\tag{3}
```

This is exactly the discrepancy between the prime jump measure and the growing exponential part of the pole kernel.

For any $f\in C_c^1([0,\infty))$, integration by parts gives the usable estimate
```math
\boxed{
\left|\int_0^\infty f(t)\,\nu(dt)\right|
\ll_\varepsilon
\int_0^\infty
e^{(3/8+\varepsilon)t}|f'(t)|\,dt.
}
\tag{4}
```

### Why this matches the operator

The positive-displacement interior jump measure of the full form is
```math
\bigl(w(t)-2\cosh(t/2)\bigr)\,dt
+
\sum_{n\ge2}\frac{\Lambda(n)}{\sqrt n}\delta_{\log n}(dt),
```
restricted to the relevant support range. Its decomposition is
```math
\boxed{
\bigl(w(t)-e^{-t/2}\bigr)\,dt+\nu(dt).
}
\tag{5}
```

The first term has a favorable sign:
```math
w(t)-e^{-t/2}
=
\frac{e^{-5t/2}}{1-e^{-2t}}>0.
```
The remaining term is the arithmetic discrepancy $\nu$, now controlled by quasi-RH. The usual diagonal regularization and killing terms still need to be retained when passing from this interior identity to the full form.

Thus **$3/8$ does appear naturally—but as a growth exponent for the prime-minus-pole discrepancy, not as a necessary eigenvector-approximation exponent.**

For spectral matrix elements, the test functions in (4) are correlations such as
```math
f_{v,w}(t)
=
\langle S_t\widetilde v,\widetilde w\rangle.
```
This gives an explicit way to feed quasi-RH into estimates for selected prolate packets and resolvent observables.


The arithmetic bound requires derivative control for the particular test functions used in a spectral application. The [finite checks](verify.py) verify the kernel algebra, several exact signs and sample paired-zero products.
