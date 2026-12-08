# Verification record

Latest update, 7 December 2026.

## December 7 review of the cubic papers

The 15 conductor-108 notes and four companion notes on cubic primes use analytic arguments as well as finite checks. The December 7 [statement archive](SOURCE_STATUS.md#december-7-statement-archive) is independent of these arguments. The checks below do not establish a sign at arbitrarily large cutoffs.

### Proof review

- **Semiprime windows.** In the [sharp interval](papers/level108_semiprime_windows.tex), the open left and closed right endpoints give $8\le y/(pq)<12$. Only the coefficient at seven contributes to the inner sum. Removing the diagonal therefore gives the negative of the difference of a square and its diagonal, times $(\log 7)/2$. The unconditional upper bound controls the positive part only. The lower excursion uses a smoothed first difference, including a derivative bound for its remainder. The extra full-shell statement with prescribed cutoff assumes that the rightmost real part is attained.
- **Sparse translates.** In the [spline argument](papers/cubic_sparse_translated_pairs.tex), the zero-density exponent is strictly below one for each fixed line to the right of the center. Thus the number of zeros to cancel is eventually smaller than the number of translations. The cost of inversion is subpower even at the prescribed spacing. The interpolation coefficients enter the lower-bound proof only. The actual pair weights remain nonnegative.
- **Divisor counts and valuation masks.** The [split-product argument](papers/cubic_positive_divisor_counts.tex) needs even truncation order for the sign of the remainder. One more difference than that order kills the pole after differentiation. The two fields cancel the unwanted quadratic contribution. The [mask argument](papers/cubic_heavy_prime_masks.tex) uses a separate local bound at transpositions. The version deleting those primes moves the contour strictly to the right of the center and gives an exponent criterion.
- **Balanced triples.** The [matching argument](papers/cubic_balanced_prime_packets.tex) uses [Cossaboom, Theorem 1.1 and Lemma 9.1](https://arxiv.org/abs/2609.27715v1), including the separate near-one estimate. For a layer of excess $j$, at least $M-j+1$ small singleton slots remain. The finite cutoff is removed before differencing. For the stated parameters the limiting excess fraction is $1/9$, so the exponent is $1-(8/9)(23/40)=22/45$. The unsigned mass estimate for omitted terms does not give the missing square-root bound.
- **Conductor 108.** The [signed range](papers/level108_signed_cofactor_range.tex) through $y^{6/17}$ is pointwise. The [energy estimate](papers/level108_cofactor_energy.tex) through the square root is integrated. The [larger blocks](papers/level108_far_cofactor_blocks.tex) use [Aggarwal, Theorem 1.3](https://arxiv.org/abs/1810.10479) for the Weyl estimate. The [parity contrast](papers/level108_far_cofactor_blocks.tex) cancels the linear Euler term. Neither that contrast nor the [opposite leading terms](papers/level108_cofactor_sign_classes.tex) bounds the required full signed sum at square-root scale.
- **Positivity and zeros.** The [Weil estimate](papers/level108_short_weil_form.tex) restricts the support. The [even-product bound](papers/level108_even_prime_products.tex) restricts the cofactor set. The [strip bound](papers/level108_strip_defect.tex) uses upper bracket endpoints to subtract a lower bound for the known zeros from a positive Hadamard sum. Its very small upper bound still permits a positive defect. The [Mellin truncation estimate](papers/level108_masullo_trace.tex) concerns exact ordinates and gives no allowance for substituting bracket centers.

### Additional finite checks

After recomputing the zeros, `make two-cubic-zero-check` runs the [overlap check](scripts/check_zero_overlaps.py). It decodes both delta lists, recomputes their digests and checks the earlier 4,143, 9,188 and 936 brackets against the height-8,192 tables. All 4,143 brackets at discriminant −23 also agree with the class theta calculation after conversion to denominator 128. These overlapping counts must not be added together.

The optional `make entropy-check` tests both differences against the documented tolerance of `2e-12`. It writes a fresh result under `build/` and leaves the published sample intact. Small floating-point differences in the last digits are expected.

Run `make cubic-centered-check`. The [mask verifier](scripts/check_cubic_heavy_prime_masks.py) compares local expansion with direct Dirichlet convolution on divisor-closed sets, with and without transpositions. It checks 534 indices at conductor 23 and 554 at conductor 108 in each version. The [window verifier](scripts/check_cubic_window_identities.py) tests 162 endpoint and neighboring samples, both signs and zero, two-variable split Euler products of degrees 2 and 6 at orders 2, 4 and 6, and multinomial cancellation through six slots. Its integer translations test the algebra independently of the asymptotic spline estimates.

Run `make level108-check`. The [GP verification](scripts/verify_level108_cm.gp) now also certifies the unramified degree-three extension of the sextic field, checks the degree-18 field's trivial class group, and compares the weight-three theta expansion with the newspace through index 54. The finite aspect-ratio sum consists of 39,816 primitive pairs and has integer numerator 10,043,283,787 over ten billion. Each floor is checked by two integer inequalities. The program also checks the integer tail comparison at height 8,192. The conductor-108 zero target compares the complete regenerated JSON file, including the contour data.

## Centered prime-pair sums and composite companions

Run `make cubic-centered-check` for the integer calculations and `make cubic-centered-pdfs` for the proofs. At conductor 23 the centered prime-pair sum is negative at 855,576 of the 900,001 cutoffs from 100,000 through 1,000,000 and at 9,860 of the 9,991 square cutoffs from 100 through 100,000,000. The respective counts at conductor 108 are 784,932 and 8,995. Each centered sum is also checked against direct enumeration for every cutoff from 8 through 599. With the modified coefficients that remove all semiprimes and proper prime powers, the original triangular sum is negative at all 900,001 tested cutoffs at conductor 23 and at 861,416 cutoffs at conductor 108. For each conductor the same verifier also checks 12,600 vanishing coefficients and 3,434 first omitted coefficients of the truncated logarithms of degrees one through six. Twelve further prime-power-times-prime examples exercise both signs in all six degrees. [Centered prime-pair calculation](scripts/check_cubic_centered_pairs.py) · [Composite coefficient calculation](scripts/check_cubic_semiprime_companions.py)

## Masullo's shell calculation, trace tests and prime-pair signs

Run `make masullo-check` and `make masullo-pdfs`. The local calculation compares the first 8,192 coefficients of each depleted Artin factor with an independent theta expansion. Exact inequalities check the numerical bounds in both trace estimates. For 900,001 integer cutoffs per conductor, the prime-pair verifier finds 843,845 negative integer sums at conductor 23 and 769,240 at conductor 108. The rational companion is checked by fixed-point enclosures and exact fractions. [Shell verifier](scripts/check_cubic_masullo_shells.py) · [Trace constants](scripts/check_cubic_masullo_trace.py) · [Prime-pair verifier](scripts/check_cubic_prime_covariance.py)

## Cubic-character prime windows

Run `uv run scripts/check_cubic_trace_windows.py`. Ball arithmetic verifies the first positive integer ratio in each of the seventeen rows and a common ratio of 59. The finite margin uses only prime powers through 59. A separate rational calculation checks all real cutoffs through one million for conductors 23 and 108, and ten thousand for the other fifteen. A quadratic-form calculation checks the prime classification independently through 2,000. [Trace comparison and proof](papers/cubic_trace_windows.tex) · [Verifier](scripts/check_cubic_trace_windows.py)

## Split-prime centers through ten billion

Run `make cubic-window-check` for all three verifiers, or use the C++ commands in the paper for the two large sieves alone. The level-23 check reaches 75,840,555 split prime centers and the level-108 check reaches 75,839,979. Integer enclosures and concavity prove the margins on the full real interval. [Split-prime certificate](papers/cubic_deficit_center_counts.tex) · [Streaming verifier](scripts/check_cubic_deficit_centers.cpp)

## Signed cofactor inversion and Laguerre tests

Run `python3 scripts/check_level23_unit_cofactor_inversion.py` to verify the signed inversion with rational coefficients for two cutoffs and two budgets. The density cancels exactly in all four cases. The Laguerre density estimate and the small-order mean are analytical results. Run `make cubic-window-pdfs` to build all four papers. [Cofactor proof](papers/level23_unit_cofactor_inversion.tex) · [Laguerre proof](papers/cubic_laguerre_density.tex)

## Complete zero counts through height 8,192

Run `make two-cubic-zero-check`. The contour counts 20,185 positive-height zeros at conductor 23 and 22,201 at conductor 108. Distinct sign-change intervals on the critical line, each of width 1/64, exhaust both counts with multiplicity. The certificate records every interval by successive differences of its lower numerator. The zero product then gives nonnegative Laguerre coefficients of every order on the full real interval $|t|\le8191.5$. [Argument-principle verifier](scripts/check_two_cubic_zero_height.py) · [Both certificates](output/two_cubic_zeros_8192.json)

## Laguerre tests for the original cubic functions

At conductors 23 and 108, the Arb verifier certifies orders 0 through 6 at every integer height from 0 to 8,192 inclusive. Its error bound covers the spatial truncation and all Fourier aliases before differentiation. The analytic proof also covers orders above a logarithmic threshold at every real height. That threshold has an unspecified initial constant. [Laguerre proof](papers/cubic_laguerre_tests.tex) · [Arb verifier](scripts/check_cubic_laguerre_orders.py)

## Combined cofactor estimates

Run `make cubic-descent-check` for the calculations and `make cubic-descent-pdfs` for all four papers. The shell verifier encloses both limiting constants and checks the signs of the combined deficits between all successive corners through 100,000, starting at 4602/16 and 100 for the respective conductors. The principal-cofactor script checks the local expansions and encloses the short and long sums at three cutoffs. The unexcised short sum is positive at 100,000, so the eventual negative sign has genuine finite exceptions. The two-prime verifier checks the nonnegative Euler coefficients through degree 36, both dyadic cancellations, and seven cases of the change of variables in the integral formula. [Shell sums](scripts/check_cubic_shell_cofactors.py) · [Squarefree conductor cofactor proof](papers/level23_principal_cofactor_masks.tex) · [Two-prime verifier](scripts/check_level23_one_long_prime.py)

## Conductor 108 and the splitting field of the cube roots of two

Run `make level108-pdfs` for the conductor-108 notes and `make level108-check` for the finite certificates. The cofactor check compares the reciprocal eta coefficients with the local Artin factors through 1,024 and checks both sharp boundaries of the $d>y/13$ identity. The zero check uses interval arithmetic to count and isolate all 936 zeros of positive ordinate through height 512. The CM check uses PARI/GP and FLINT to certify the real cubic and sextic class groups, construct symplectic bases for nine polarized ideals, and distinguish the theta trace from both conjugates. The cofactor and prime-window estimates at unbounded heights are analytic. [Cofactor check](scripts/verify_level108_cofactors.py) · [Zero brackets](output/level108_zeros.json) · [Zero verifier](scripts/verify_level108.py) · [CM verifier](scripts/verify_level108_cm.py)

The even-product lower bound follows from the recurrence for elementary symmetric functions and Chebyshev’s bound for primes. The cofactor verifier checks the constant values of the eta-product sum on each of the three product ranges by exact rational arithmetic. [Even-product proof](papers/level108_even_prime_products.tex) · [Verifier](scripts/verify_level108_cofactors.py)

The pointwise, parity, and rough-cofactor estimates are analytic. The integer check independently reconstructs the elementary squarefree weights and the rational and ideal parity identities through 1,024. The strip verifier reads the height-8,192 certificate, checks its conductor-108 bracket digest, and bounds the tail of the Hadamard sum using 160-bit interval arithmetic. This bounds the nonnegative strip scalar by $10^{-22347}$. [Pointwise cofactor estimates](papers/level108_far_cofactor_blocks.tex) · [Strip identity](papers/level108_strip_defect.tex) · [Strip verifier](scripts/verify_level108_strip_defect.py)

For the sign-class profile, the same integer verifier proves the endpoint inequalities from 9 through 65,536. The analytic tail proves that the unique minimum of the profile on $[8,\infty)$ occurs at 8, with value $(\log 7)/56$. [Cofactor sign classes](papers/level108_cofactor_sign_classes.tex)

The quadratic Riesz verifier uses integer logarithm enclosures and the three Bernstein coefficients on each unit interval from 8 to 65,536. It bounds the quadratic mean below by 0.024 throughout this range and verifies the negative first-order mean at 59. A Bessel estimate covers all larger real arguments. The pointwise-square cofactor average uses Euler factors and analytic mean-value bounds. [Riesz verifier](scripts/verify_level108_riesz.py) · [Positivity proof](papers/level108_prime_cofactors.tex) · [Cofactor average](papers/level108_positive_cofactor_average.tex)

The good-prime witness at norm 25 is an exact translation calculation. The finite Mellin kernel estimate uses the 8,192 height certificate above and the integer comparison in the trace note. The short-support verifier uses 100-bit Arb intervals to certify both lower bounds for the Weil form. The gamma cutoff and cofactor energy estimates at unbounded centers are analytic. [Trace calculation](papers/level108_masullo_trace.tex) · [Weil verifier](scripts/verify_level108_short_weil.py) · [Gamma cutoff](papers/level108_gamma_cofactor_window.tex) · [Energy estimate](papers/level108_cofactor_energy.tex)

## Local cubic prime inequalities and circle tests

Run `make local-cubic-check` and `make local-cubic-pdfs`. Arb encloses both field constants. Outward-rounded prefix sums certify the sign at all 959,887 split prime centers through $10^8$ at level 23 and 110,587 through $10^7$ at level 108, as well as the two interval endpoints in each case. Concavity covers intermediate real centers. The Fricke verifier encloses seven eleventh-derivative values at conductor 23 and five fifth-derivative values at conductor 108. The high-derivative theorem uses analytic estimates at unbounded orders. The cofactor verifier checks the finite local moments and the optimal signed weight by exact enumeration. [Prime inequality](papers/local_cubic_prime_deficits.tex) · [Circle tests](papers/level23_circle_phase_tests.tex) · [Torsion averages](papers/level23_torsion_cofactor_moments.tex)

## Principal-form crossings and cubic-field prime products

Run `make prime-product-check` and `make prime-product-pdfs`. The segmented sieve and Arb check the normalized product at 8,474,030 represented primes through one billion and identify exactly fourteen upward crossings. The family verifier encloses residues and zero masses for all sixteen discriminants, evaluates thirteen finite prime sums, and verifies two additional phase bounds from disjoint critical-line brackets. It uses PARI/GP for initial ordinates and Arb to certify the signs needed from them. The cofactor verifier independently encloses the central value after the local factors are removed and checks the interpolation and Euler-factor identities. [Crossings](scripts/check_level23_principal_crossings.py) · [Sixteen fields](scripts/check_class_three_prime_products.py) · [One long prime](scripts/check_level23_one_long_prime.py)

## Class-group weighted cofactors and the moving two-prime sum

Run `make cofactor-moment-check` for four independent finite calculations and `make cofactor-moment-pdfs` to build the notes. The moment verifier checks all 243 local configurations on five primes and encloses the limiting mean and root mean square at three positive scales using Arb. The residual-layer checker verifies 192,864 identities, including the signs of the Stirling weights. The square-tail checker compares 100,000 coefficients at each of three cutoffs and uses rational bounds for its nonvanishing estimates. The Dedekind prime-product verifier certifies the sign at all 443,275 occupied prime-ideal norm levels in $[5,10^7]$. Its maximum occurs on the final plateau starting at 9,999,991. [Moment check](scripts/check_level23_torsion_cofactor_moments.py) · [Residual layers](scripts/check_level23_residual_layers.py) · [Square tail](scripts/check_level23_hard_square_tail.py) · [Prime product](scripts/check_level23_prime_product.py)

## Norm-square sieve and prime square cofactors

Run `make square-cofactor-check` and `make square-cofactor-pdfs`. The integer checker verifies 95,640 divisor identities and the norm-form count at 2,917 conductors. Passing `--pari` to the lattice checker independently verifies eight cubic-field enumerations. The Arb verifiers enclose the coefficients of a sharp ideal cutoff and a fixed interval of ideal norms, and prove a unique zero of the completely split prime sum between 48,227,426 and 48,227,427 using interval values and a bound on its second derivative. [Lattice checker](scripts/check_level23_norm_square_cutoff.py) · [Cutoff integrals](scripts/check_level23_ideal_cutoff_profile.py) · [Prime sum](scripts/check_level23_prime_square_cofactors.py)

## Cubic fields of discriminant 69 times a square

Run `make ring-class-counts-check` for the three verifiers and `make ring-class-counts-pdf` to rebuild the paper. The group enumeration checks 392 conductors and all 253 distinct pairs of good primes up to 101. Running `python3 scripts/check_level23_ring_class.py --pari` also checks eleven group decompositions and two exact cubic-field counts with PARI/GP. The other two verifiers enclose the linear and cube-root coefficients with Arb and enclose the field counts, the two signed sums, and both square-ideal averages at five centers through 100,000. Each sum includes a bound for its infinite tail. [Paper](papers/level23_ring_class_counts.tex) · [Class groups](scripts/check_level23_ring_class.py) · [Density coefficients](scripts/check_level23_conductor_constants.py) · [Smoothed sums](scripts/check_level23_conductor_sums.py)

## Collision densities and the quartic field

Run `make cubic-arithmetic-check` for the five verifiers and `make cubic-arithmetic-pdfs` for the five papers. The image checker verifies the six coefficient witnesses, enumerates 384 image elements modulo four and 49,152 modulo eight, and checks the principal residue recurrence. The proof lifts the commutator directions to all depths. The inert-prime checker independently calculates the five squareclass witnesses, their rank and the field discriminants. [2-adic image and density](papers/level23_collision_densities.tex) · [Image verifier](scripts/check_level23_collision_densities.py) · [Quartic splitting proof](papers/level23_inert_quartic.tex) · [Quartic verifier](scripts/check_level23_inert_quartic.py)

## Curvature, mixed power tests and real zero pairs

The interval verifier bounds the centered second difference of the combined six-cofactor sum at every real cutoff through one hundred million. Exact prime-product comparisons exhaust every integer endpoint through 262,144. The positive sign last fails at 151 and the negative sign at 481. [Proof](papers/level23_curvature_range.tex) · [Verifier](scripts/check_level23_curvature_range.py)

The Pell verifier compares the principal norm form, polynomial Frobenius and norm-one power tests at every good prime through one million. The Fricke verifier checks derivative inequalities for the original density and its first pair removal with interval arithmetic. The all-height positivity and the counterexample use the analytic arguments in their respective papers. [Pell proof](papers/level23_kummer_information.tex) · [Pell verifier](scripts/check_level23_kummer_information.py) · [Fricke proof](papers/level23_fricke_deconvolution.tex) · [Fricke verifier](scripts/check_level23_fricke_deconvolution.py)

## Fixed averaging and sparse cofactor estimates

Run `make cubic-local-check` and `make cubic-local-pdfs`. The positive-average verifier uses all 9,188 certified positive ordinates through 4,096 and bounds the reciprocal-square contribution of the unknown high zeros without a critical-line assumption. It gives an upper limit below −0.01763244 for the averaged sum. Under cubic RH the positive curvature has upper limit below 0.009705. [Proof](papers/level23_positive_average.tex) · [Interval verifier](scripts/check_level23_positive_average.py)

The cofactor verifier checks exact coefficients from the two norm forms against the Frobenius traces and bounds the compact weight by an interval Fourier series. On the rounded logarithmic-square grid the second difference is greater than 1 at eleven indices and less than −1 at eleven among $2\le n\le29$. It also checks twelve cubic and eight fourth-power centers. The fixed-ratio theorem on the sparser grid follows from a positive quadrature and the class-character zero-density estimate. [Sparse integer cutoffs](papers/level23_sparse_geometric_mesh.tex) · [Power grids](papers/level23_sparse_curvature.tex) · [Cofactor verifier](scripts/check_level23_sparse_curvature.py)

## Derivative zeros and Hankel matrices

The derivative verifier covers the low closed rectangle with 1,024 boxes and gives a lower bound above 0.08874 for the modulus of the rescaled derivative. The proof extends the exclusion to height 4,095.5 using the existing zero certificate. The Pick verifier tests the interpolation estimates in all sixteen fields and checks the finite translate counterexample. At shifts of at least 200,000 the resulting Hankel rank bound is 8,284 for −23 and 3,690 uniformly. [Derivative proof](papers/level23_derivative_caps.tex) · [Derivative verifier](scripts/check_level23_derivative_caps.py) · [Hankel proof](papers/level23_hermite_biehler.tex) · [Matrix verifier](scripts/check_level23_hermite_biehler.py)

## Cubic orders, finite witnesses and heat repulsion

Run `make cubic-witness-check CUBIC_WORKERS=8` and `make cubic-witness-pdfs`. The order sweep checks all orders through 40,000 by exact gcds. It excludes irreducible primes of order at most 2.5 times the cube root of the prime through 4,096,000,000,000. The heat verifier uses interval arithmetic for the uniform exterior probe and the initial contraction bound. The finite-witness endpoint is proved analytically from the cutoff transform, a zero-count estimate, and a contour around a cluster. [Order proof](papers/level23_cubic_unit_orders.tex) · [Heat verifier](scripts/check_level23_heat_repulsion.py) · [Finite-witness proof](papers/level23_finite_prime_witness.tex)

## Sixteen critical-line certificates and Bessel prime signs

The class theta verifier compares a full-rectangle argument-principle count with disjoint critical-line sign brackets in each field. It reproduces the 77,866 positive-ordinate brackets through height 2,048. The finest required mesh has spacing 1/128 for discriminant −499. The prime-sign verifier encloses both sums on 120 panels in each field for logarithmic centers from 0 to 30. For centers from 30 to exp(2048), it uses the explicit formula with the finite zero certificates and a bound on the entire unchecked tail. [Certificate](output/class_three_zeros.json) · [Zero verifier](scripts/check_class_three_zero_height.py) · [Prime-sign verifier](scripts/check_class_three_prime_signs.py) · [Proof](papers/class_three_prime_signs.tex)

## Long six-cofactor runs and fixed Bessel prime signs

Run `make sparse-cubic-check` and rebuild the five notes with `make sparse-cubic-pdfs`. The fixed-point prime-product sweep certifies the sign at every real cutoff from 1 through one million using piecewise quadratics, and resolves both crossings above 2. The two-frequency estimate uses the 142 regular differences and two certified zero brackets. The sparse-sample verifier compares its windows with the exact integer smooth-norm run. [Product](scripts/check_level23_six_prime_product.py) · [Peak bound](scripts/check_level23_fixed_smooth_spectrum.py) · [Sample intervals](scripts/check_level23_sparse_samples.py)

The Bessel calculation uses Fourier inversion with interval enclosures on $0\le U\le30$ and an explicit formula for $30\le U\le e^{4096}$. Its high-frequency bound uses the classical critical strip, the cubic zero count through 4,096 and the finite Dirichlet zero checks cited in the paper. The heat-deformation theorem is asymptotic and does not evaluate the onset height. [Initial interval](scripts/check_level23_bessel_initial.py) · [Explicit constants](scripts/check_level23_fixed_bessel_prime.py) · [Heat proof](papers/level23_heat_zeros.tex)

## Eta prime signs and additive norm counts

Run `make eta-prime-research-check` for the integer sieve, the prime-power interval calculation, the spectral constants, the first two zero residues and the depth-two convolution values. The smooth-norm sieve enumerates every square cutoff through $j=10000$ and cross-checks the first 50 against direct lattice enumeration. The integer verifier compares the prime-weighted and distinct-divisor fourth prefixes with zero at every $2\le N\le10^8$ in two exact runs. The finite sign proof for $X\le e^{12750}$ uses direct integer bounds through $X=10^6$, the prime-power calculation on $13.75\le\log X\le30$, and a finite-height explicit formula from 30 onwards. Its inputs include the classical critical strip, Platt’s finite results for Dirichlet functions, and the cubic height-4096 certificate. Hu’s stated half-plane is an additional input for $e^{17000}$. [Spectral proof](papers/level23_eta_spectral_range.tex) · [Integer proof](papers/level23_integer_prime_sign.tex) · [Quadratic forms](papers/level23_additive_norm_counts.tex)

The fixed-cutoff lattice sieve checks every integer $N$ through one million. It counts lattice points independently for every coefficient and recomputes the weighted totals at the sign changes directly. The only negative half-differences occur at $2420\le N\le3376$. The fixed-cutoff spectral verifier bounds the contributions from both the 9,188 bracketed positive ordinates and all higher zeros under cubic RH. The resulting lower margins are 0.0120090 for the six-cofactor test and 0.0101284 for the linear weight at cutoff $N/2388$. [Fixed-cutoff proof](papers/level23_fixed_smooth_norms.tex) · [Integer calculation](scripts/check_level23_fixed_smooth_counts.py) · [Spectral verification](scripts/check_level23_fixed_smooth_spectrum.py)

## Compact semiprime windows

The interval verifier bounds the total oscillating coefficient for the factor-nine window by 0.209590 on cubic RH. On the dyadic window a separate interval calculation proves that the first four positive zero ordinates and their negatives force both signs regardless of RH. Both scripts use the existing argument-principle certificate through height 4096. The semiprime checker independently verifies the arithmetic inequality at every real center $2<x\le1000$ and at $10^4,10^5$. Run all three with `make compact-pair-check`. [Wide spectrum](scripts/check_level23_threefold_prime_window.py) · [Dyadic spectrum](scripts/check_level23_compact_pair.py) · [Direct counts](scripts/check_level23_semiprime_counts.py)


## Sharp weighted prime prefixes and cubic factorials

Run `make prime-sign-check`. The first verifier checks every nonzero prime step through $10^8$ at $s=1/2,9/10,1$ and then bounds the analytic tail at $s=9/10$ for every real cutoff. It reads the height-4096 zero certificate and recomputes the Fricke ratio and the centering constant. The bounds for the endpoint envelope and the integrated term are respectively below 1.318 and 0.019. The factorial checker verifies the local identities through degree 10,000 and the dyadic binomial comparison through degree 5,000. Of these 5,000 ratios, 2,062 exceed one and 2,938 are smaller. Rebuild the three new notes with `make prime-sign-pdfs`. [All-cutoff proof](papers/level23_weighted_prime_sign.tex) · [Factorial proof](papers/level23_cubic_factorials.tex) · [Cofactor proof](papers/level23_eta_prime_race.tex)

## Weighted prime race at discriminant −23

Run `make level23-prime-race-check` to reproduce the interval certificates. The centered sum is positive at all 959,887 completely split primes through $10^8$. Its normalized minimum over those primes occurs uniquely at 58,100,557. The uncentered comparison at $X$ and $5X/3$ checks 4,069,111 upward slope jumps and the endpoint. Concavity extends both positive signs to all real cutoffs in their stated ranges. The separate zero calculation proves an asymptotic margin greater than 0.00198 under RH. [Proof](papers/level23_sparse_prime_race.tex) · [Centering verifier](scripts/check_level23_centered_primes.py) · [Prime-race verifier](scripts/check_level23_sparse_prime_race.py)

## CM eigenforms, angular separation and two-prime selections

Run `make dihedral-packet-check` to check 1,116 local eigenform identities at discriminants −23, −31 and −59, test both angles on 20,301 distinct prime pairs through 10,000 in the Gaussian stratum, and reproduce the exact sign calculation on seven cofactor primes at $x=10^{12}$. The separation checker tests all 324,816 relative orientations. The proof gives the separation for every prime and prime power in the specified strata. Rebuild the four papers with `make dihedral-packet-pdfs`. [Eigenpacket checker](scripts/check_dihedral_cm_eigenpacket.py) · [Two-angle checker](scripts/check_level23_two_cm_angles.py) · [Two-prime checker](scripts/check_level23_balanced_prime_rectangles.py)

## Two-interval Weil pairing

Run `uv run scripts/check_level23_weil_intervals.py --limit 100000000` to reproduce the continuous minimum. The 176-bit Arb calculation integrates the Fricke-split eta product, encloses the Fourier and integration tails, and uses all 9,188 certified positive zero brackets when bounding the high-zero mass. It checks 227 early subintervals and 960,754 later positive jumps or endpoints. At the unique minimizer $X=23$ it encloses the pairing at $0.3956772898236086825468437732307212$ with radius below $5.3\times10^{-35}$. [Proof and normalization](papers/level23_weil_intervals.tex)

## Split-index congruence modulo four

Run `python3 scripts/check_level23_mod_four.py`. Two independent eta expansions give the same input modulo four through the full Sturm bound 2,208. The projection at level 8,464 leaves exactly 528 coefficients to compare. The argument applies Sturm’s theorem twice, so the finite calculation proves the stated congruence at all indices in its scope. [Checker](scripts/check_level23_mod_four.py) · [Proof](papers/level23_mod_four.tex)

## Theta coefficients, quaternion ideals and Frobenius graphs

Run `make theta-determinant-check` for the complete package, including both checks above, and `make theta-determinant-pdfs` to build its nine papers. The harmonic trace check compares a direct count of cubic roots with the two weight-three Fourier coefficients at all 428 good odd primes through 3,000. Integer enumerations compare all nine ideal-class pairings through 25,000, signed four-dimensional Gram counts through 128, and the quaternion local factors with 630 small prime-power comparisons. At 2 and 3 the separate checker enumerates every orientation through rank 12. A displayed rank-six frame at each of 13 and 59 gives a witness of the opposite orientation to the direct sum of binary frames. The Frobenius graph identity is proved by intersections of explicit divisors on a product of elliptic curves. [Enumeration](scripts/check_level23_oriented_theta.py) · [Prime-power verifier](scripts/check_level23_quaternion_prime_powers.py) · [Graph construction](papers/level23_frobenius_graphs.tex)

## Large primes in the short-cofactor sum

Run `make rough-prime-check` for three exact integer calculations. They verify the marked Euler factors and finite differences, compare all 1,024 prime-parity masks through 31 at $x=100000$, and compare the Pell order with cubic factorization at 149,203 primes. The first checker includes simultaneous tests of completely split and irreducible primes and includes square divisors. The asymptotic prime-factor bounds use the analytic inputs stated separately in each paper. Build the five papers using `make rough-prime-pdfs`. [Large-prime theorem](papers/level23_rough_prime_factors.tex) · [Two-class variant](papers/level23_two_class_windows.tex) · [Pell orders](papers/level23_pell_ranks.tex)

## Bessel prime windows and signed cofactor smoothing

Run `make bessel-window-check` for the 352-bit Arb calculation. It uses the published height-4,096 zero count, re-encloses the first positive ordinate with the eta integral, and bounds the contributions of every other zero and the contour remainder. On each full period of the first pair inside the certified interval, the average of the positive part lies between $1.1401757095689\times10^{-36}$ and $1.1401757095691\times10^{-36}$. The finite grid criterion and the signed cofactor decay statement have analytic proofs. Build both papers with `make bessel-window-pdfs`. [Prime-window proof](papers/level23_bessel_prime_windows.tex) · [Cofactor proof](papers/level23_bessel_positive_kernel.tex)

## Positive heat and the elliptic cubic twist

Run `make positive-heat-check` for the 88-bit FLINT interval calculation of the centered mark. The verifier checks the spectral interpolation over the entire frequency interval, counts squarefree marked norms, bounds the count in 10,000 adjoining size intervals, and encloses the infinite positive-part Gaussian tails. The finite certificate uses the earlier verified enclosure of the residue. The ordinary growth-rate theorem uses the Dirichlet zero input and the earlier marked-count analysis. [Numerical proof and all-center theorem](papers/level23_positive_heat.tex)

Run `make cubic-twist-check` with PARI/GP installed for the independent finite calculations on the two elliptic curves. Exact computations check 300 rational-prime types, the nine local Taylor product ideals through degree 214, and the supersingular layers at degrees 841 and 3,481. The accompanying Arb check certifies the twisted central value between 0.9571325096379145726377 and 0.9571325096379145726379 and the bounds for the zero-free rectangle. The all-order valuation theorem is analytic and algebraic. For the global equivalence the square-root estimate for the index remains a hypothesis. Build both papers with `make positive-heat-pdfs`. [Proof](papers/level23_cubic_twist_jets.tex)

## Marked counts and the height-4,096 certificate

Run `make marked-transfer-check` to reproduce the exact counts and the interval enclosures at $x=10^7$. Norm-form enumeration and factorization of $X^3-X-1$ modulo each unramified prime identify the completely split primes independently. Direct enumeration and an Euler-factor sieve give 1, 110,567, 16,373 and 158 squarefree products with zero, one, two and three prime factors. Weighting by $6^{\omega(n)}$ gives 1,286,959. The Arb verifier encloses $\kappa$ between 0.12883080700967 and 0.12883080700973. For the 1% cosine mark it certifies that the count minus its explicit main term lies between −21,276 and −21,263. The signed change from the unmodulated excess lies between 390 and 404. For the ordinary signed frequency interval, the sine addition contributes −295.366239810554 to the raw count, rounded to 12 decimal places. Its integrated main term is separate. The residue calculation uses the Fricke-split eta integral, the quadratic Dirichlet function, and Euler products with explicit tail bounds. [Two exact counting methods](scripts/check_level23_marked_transfer.py) · [Arb verifier](scripts/check_level23_marked_residue.py)

The uniform square-root estimates for the unmarked, logarithmically marked, and squared-logarithmically marked counts use Dirichlet RH as the only zero-location input. The frequency-averaged bound uses Montgomery and Vaughan’s mean-value inequality. The signed estimate with a Fourier cutoff follows by projection onto prime sizes through $e^L$. The reciprocal smoothing uses the degree-six Dedekind functional equation. Its endpoint cancellation estimate follows by integration by parts after the explicit formula. Hu’s seven-eighths theorem enters only the scale-parameter specialization. For the sharp cutoff in the size variable the same saving also uses Rezvyakova’s zero-density estimate. The Gaussian estimate (H) follows from the finite height and the abelian input. The ordinary fixed-interval criterion follows from a logarithmic branch at the first displaced zero on its vertical line. Its one-sided estimate remains open. Run `make marked-transfer-pdf` to rebuild the paper. [Analytic arguments](papers/level23_marked_transfer.tex)

Run `make zero-height-4096-check` to regenerate all 9,188 positive-ordinate brackets through height 4,096 and compare the file byte for byte with the published certificate. The run uses a grid of step $1/64$, 10,432-bit working precision, 26,076 positive quadrature nodes and 13 panels on the top edge. Its contour count encloses the integer 9,188, which equals the number of disjoint sign changes. The first 4,143 bracket pairs agree exactly with the height-2,048 file. [Certificate through 4,096](output/level23_zeros_4096.json) · [Zero verifier](scripts/check_level23_zero_height.py)

## Primitive parity and class-number-three nonvanishing

Run `make primitive-parity-check` for two independent calculations. The standard-library verifier checks every coefficient through 10,000,000 by enumerating primitive vectors and by extracting the level-23 eta-product coefficients and applying odd-square Möbius inversion. It compares extrema using integer arithmetic. The Arb verifier encloses two residues using the Fricke-split Mellin integral, checks 142 other frequencies in the degree-eight positivity argument, and certifies the elementary Gaussian constants in the real-axis and rectangle estimates. The resulting lower amplitude 0.20703922975 holds for each sign on an unbounded sequence. The finite lattice count and the unbounded oscillation theorem impose different kinds of constraints on the proposed one-sided upper bound. [Proof and hypotheses](papers/level23_primitive_parity.tex)

Use `make primitive-parity-pdf` to rebuild the paper. The equivalence and the oscillation theorem use no abelian RH input. The quarter-power bound for the combined dilates uses RH for the quadratic Dirichlet character. The upper exponent 0.873333 for the individual sum uses Liu’s stated half-plane.

## The two-prime estimate

Run `make two-prime-check` to reproduce the continuous bounds and the opposite-sign values for the cofactor weight (F). The script computes every prime trace in the cofactor range by Frobenius in the cubic quotient and independently by the two reduced norm forms. An integer sweep through the breakpoints of piecewise affine functions covers every intermediate value of the frozen cofactor scale. The calculation uses the existing level-23 zero brackets, four further bisections for the first 179 ordinates, Arb enclosures and the published finite checks for the two abelian functions in the square-prime correction. The interval-wide bound applies to any nonnegative smoothing density specified in (F). Its cofactor weight has logarithmic integral $1/4$. The two signed examples use the narrower smoothing radius $10^{-5}$. [Bounds and assumptions](papers/level23_two_prime.tex) · [Verifier](scripts/check_level23_two_prime.py)

The large-scale logarithmic saving and the every-scale detection inequalities are analytic. The positive counting criterion on the principal quadratic form uses rational and quadratic RH, and its derivation specifies the centering term. The finite calculation uses no RH assertion about unverified zeros. Run `make two-prime-pdf` to compile the [paper](output/level23_two_prime.pdf).

## Upper bounds for the compact companions

`make companion-check` reads the existing zero brackets through height 2,048. It uses 128-bit Arb intervals to bound 56 transform factors at every certified zero, the unknown zero tail, and the errors from replacing the compact sums by their prime-power completion. For the first numerical row the high zeros use only the classical strip. The second row uses Liu’s stated half-plane. The script also bounds the derivative of the completed eta integral on the first zero bracket, checks the cubic Euler factors and checks the longer-cutoff exponents with rational arithmetic. A growing-order contour estimate gives an explicit bound on the cutoff errors above $\log x=95$. This yields the all-center envelope (E) and the numerical threshold equivalent to RH. The central-value upper endpoint used in the derivative normalization comes from `make signed-cofactor-check`. [Numerical proof](papers/level23_companion_windows.tex) · [Verifier](scripts/check_level23_companion_upper.py)

The squarefree and parity results and the two-prime criterion are analytic. The fixed-interval detection proof uses Rezvyakova’s Lemma 2. The two-prime converse applies without rational RH. The power savings at outer cutoff $x^{7/8}$ or $x^{6/7}$ use rational RH and the indicated Hecke zero-free strip. Compile both new papers with `make companion-pdfs`. [Cofactor arithmetic](papers/level23_companion_packets.tex)

## Signed cofactors and the heat trace

Run `make signed-cofactor-check` to reproduce the arithmetic in the [cofactor note](papers/level23_signed_cofactors.tex). The script computes 96 coefficients independently from the eta product and the two norm forms, bounds the remaining central-value series by less than $10^{-54}$, and uses 192-bit Arb intervals. It checks $0.17403632698793418<A(1/2)<0.17403632698793419$ and encloses the Gaussian cofactor limit between −0.061668279489765 and −0.061668279489764. Exact rational comparisons check the exponents used in the extension of the pointwise prime range. Through degree 96 it also checks cancellation for the truncated reciprocal and the compact-window convolution coefficient at each prime logarithm, using root counts of the cubic modulo each unramified prime.

The cofactor identities and signed block exponent are analytic results. The pointwise bound for the centered carry is independent of zero estimates. The bound for the index with the mean restored uses Hu’s Theorem 1.2. The narrower signed prime band uses Liu’s Theorem 7.33. The [heat note](papers/level23_heat_density.tex) uses Inoue–Li’s logarithmic moment estimate and Rezvyakova’s density bound for its almost-all assertion. Its integer-box criterion uses the known low-zero certificate. Run `make signed-cofactor-pdfs` to build both notes. The numerical inputs for those notes use the height-2,048 certificate.

## Gaussian index averages and prime ranges

`make gaussian-index-check` reads the existing 4,143 certified brackets. It uses exact rational arithmetic and 128-bit Arb intervals to check the Gaussian prime-power bounds, the integer cutoffs 2,896 and 3,351 from their respective strips, and positivity of the heat trace through derivative order 40,000. The lower-order calculation uses one bracket near ordinate 2,000. The high-order assertion at small heat times uses an analytic inequality. `make gaussian-index-pdf` builds the [research note](output/level23_gaussian_index.pdf).

The bound for the centered prime carry through $n^{5/9}$ uses an analytic exponential-sum argument on the two discriminant −23 quadratic forms. Restoring the mean for the actual index uses the cited $7/8$ zero-free half-plane. The reduction to primes in a band around $X$ in Section 3 uses the classical prime ideal theorem. Its converse for RH also uses rational RH to ensure the carry multiplier sees each off-line zero. The signed estimate for unbounded width parameters remains open. [LaTeX source](papers/level23_gaussian_index.tex)

## High-ordinate estimates at discriminant −23

The [high-zero note](papers/level23_high_ordinates.tex) takes the short-polynomial estimates of Baier, Kotyada and Sangale as inputs. Their November 2026 preprint supplies the exponent $2/5$. Their earlier estimate supplies $3/7$. The transfer uses the common cutoff for both discriminant −23 quadratic forms and the Euler factors of the class character. The analytic argument gives an asymptotic theorem with an unspecified starting height. The location of every zero above the current height-4,096 certificate remains open.

`make high-ordinate-check` uses exact rationals and 128-bit Arb intervals to verify the Jensen and Toeplitz cutoffs, the first excluded degree and order for the sector examples, and the cubic Dedekind zero-free-region refinement. `make high-ordinate-pdf` builds the [paper](output/level23_high_ordinates.pdf). The numerical assertions here concern the sector bounds. The oscillation and density results use the analytic arguments and cited theorems in the note.

## CM theta derivatives and zero count

The [CM and zero-count note](output/level23_cm_jets_and_zeros.pdf) gives both the all-order local proof and the contour and quadrature error estimates. Its PDF builds with `make cm-jets-pdf`.

* `make cm-jets-check` runs the integral theta-derivative recurrence, the normalized sigma-jet and frame calculation, and exact formal composition over the cubic field. It needs Python 3.10 or later, `uv`, and PARI/GP with `polclass` data. The GP run checks the quadratic correction and elliptic denominator exponents separately at 41, 43, and 59, and a higher carry at 13.
* `make zero-height-check` reruns the height-2,048 certificate and compares its JSON output with the published file. The reference computation used python-flint 0.9.0 with FLINT 3.6.0, one thread, and about 1.3 GiB. The full calculation was repeated and the output matched byte for byte. For a quick run use `uv run scripts/check_level23_zero_height.py --height 32 --grid 8`.
* Each pair of integers in [the certificate](output/level23_zeros_2048.json) gives the endpoints of an open bracket after division by 64. The argument count and sign-change counts each give 4,143. At height 972.2 the file gives 1,736 brackets and none crossing the endpoint, as in Ng’s table. The computation reads no external zero data.

## Binomial index and prime-range estimates

`make level23-check` runs five independent programs. It requires Python 3.10 or newer, `uv`, a C++17 compiler with signed 128-bit integers, and the MPFR and GMP development libraries. The three Arb scripts pin `python-flint==0.9.0`. `make level23-pdfs` builds all five December 1 PDFs with the repository’s LaTeX setup.

| Program | Scope of check |
|---|---|
| [verify_support.py](scripts/verify_support.py) | Enumerates the small discriminants and certifies every one of 1,024 cells in each of the four cases for the wider Weil support. |
| [check_level23_floor.py](scripts/check_level23_floor.py) | Encloses the finite candidate for the lower limit of the smoothed prime window between −19.512122718543 and −19.512122718542. Selection of this alternative remains open. |
| [check_level23_jet_index.py](scripts/check_level23_jet_index.py) | Checks the gcd and integer matrix formulas at 259 indices against direct cubic root counts. |
| [check_critical_zero.py](scripts/check_critical_zero.py) | Certifies two sign changes, the carry multipliers, nonvanishing at harmonics 2 through 12 of the first ordinate, and 38 pairs of regular frequencies for the two-ordinate oscillation argument. Uses 352-bit ball arithmetic and an explicit eta-series tail. |
| [check_level23_index_bound.cpp](scripts/check_level23_index_bound.cpp) | Certifies the upper bound with coefficient 6.32 for every index from 1 through 10,000,000. Integer comparisons use an explicit allowance for logarithm rounding. Cubic roots are counted directly at good primes up to 2,000 as a check on the form sieve. |

The full-index run gave a largest rounded diagnostic of 6.31481440006 at index 320186. A separate calculation with directly factored central binomials and direct modular root counts checked the recurrence and its logarithm error for all indices up to 1,200. The pointwise analytic bound in the note also requires Hu’s fixed zero-free half-plane for the ordinary prime trace sum. The classical centered carry estimate and the two-ordinate oscillation theorem are independent of that premise. The proofs received mathematical review within this research session. The analytic lemmas are given as mathematical proofs in the note and have no accompanying proof-assistant formalization.

## Central conjugation and prime-trace follow-up

The third note is `papers/central_conjugation_descent.tex`.
Separate assistant derivation reviews checked:

- Integer Brauer descent through cyclic subextensions of a Galois totally
  real/CM field, including negative exponents and the exact order
  `-dim V^G` at 1. The dual functional equation only excludes the divisor
  off the critical line; possible poles on that line remain.
- The target-retaining central-conjugation obstruction, the `S3`
  symmetric-power/adjoint identities, and the two local corrections to
  the external preprint's printed representation-theoretic proofs.
- The prime-only Laguerre generating identity, absolute convergence for
  each fixed order, uniform compact Cauchy estimates, and the Tonelli
  argument turning a subexponential finite-interval norm into scalar
  disk analyticity almost everywhere.
- The off-diagonal finite-interval expansion, its distinction from the
  normalized infinite-height mean square, and the exact exponential
  contribution of the Rankin–Selberg pole before centering.

The abstract was corrected during review to retain the expected pole at 1
for representations with invariant vectors. The analytic criterion's
required prime estimate is explicitly unproved; the note does not claim
RH or an improved quasi-RH bound for the odd family.

The external Lean archive received a static source audit only. It was
not rebuilt, and neither this note nor the source scan is a formal proof
certificate. Pinned versions and precise scope are in `SOURCE_STATUS.md`.

`make descent-pdf` built the eight-page addendum with pdfLaTeX/latexmk
and shell escape disabled. The final log has no unresolved references,
overfull boxes, or underfull boxes. All pages were rendered and visually
inspected; the source-audit page was checked again after its layout fix.
`git diff --check` passed. No original executable mathematics changed, so
the earlier certificate runs were not repeated for this documentation
and proof-note addition.

## Documentation follow-up

The README now identifies both current papers and records the precise scope
and quantifiers of the Landau criterion. Its proposed boundary `0.87` and
net-saving threshold are taken from Sections 2, 3, 6, and 8 of the transfer
note; they are research targets, not established zero-free results.
The direct residual is explicitly distinguished from the auxiliary
arithmetic quotient, including the need for twist separation and ramified
corrections. These documentation changes add no mathematical theorem.

## Follow-up: ERH transfer and quasi-RH

The second note is `papers/erh_transfer.tex`, with five included sections
under `papers/transfer_sections/`.

Independent derivations checked the signed residual transform, the essential
`+1` in the pole-centered fold, and the sign of every zero residue in the
Landau criterion. The criterion is stated for an arbitrary boundary
`1/2 <= theta < 1`; its arithmetic upper-bound premise remains unproved.

The Rankin–Selberg calculation was checked at all three good Frobenius types
and at the ramified prime 23. Separate derivations checked the Fricke
decomposition of the two Eisenstein series, their residue `1/(8*pi)`, the
Kronecker-limit constants, the entropy identity, and the functional-equation
relation with the next Taylor coefficient at zero.

`scripts/eta23_entropy_check.py` provides an additional **floating-point**
check using independent formulas. A one-dimensional Mellin integral and
quadratic Gamma-value calculation predict relative entropy
`0.395225885836294491...`. Integration over the 24 modular tiles with
Gauss–Legendre orders 72, 108 and 144 agrees within `2e-12`; the norm agrees
with `3*log(alpha)` to the same scale. Results are recorded in
`output/eta23_entropy_check.json`. These are not interval certificates and
do not verify any zero-free region.

The five-point permutation augmentation, primitive projector away from 3,
simple trivial zeros at nonpositive integers, type-(6,0) Hecke character,
and cross-induction identity were checked independently. The auxiliary
weighted-jet target is explicitly distinguished from the direct residual:
its factor `1-eta(p)^r` reintroduces a quotient and the need to control the
auxiliary twist. No weighted jet-image or regulator estimate is asserted.

The unbounded eta counterexamples use the good-prime coefficient of `T_p`
and the **corrected** Booker–Thorne theorem; the eta cusp criterion is
checked for all `N=24m-1`, with no squarefree restriction.

For the quasi-RH audit, the primary theorem statements and scope were read:
Cureton–Thorner `2610.00200v2`, Hu `2610.00216v2`, and Liu `2611.00741v1`,
Theorem 7.33. The source reports of completed formalizations and formalization
in progress are distinguished. This project did not rerun those builds or
independently certify their full arguments.

Both original exact certificate scripts still pass. The transfer PDF is
compiled without unresolved references or overfull/underfull boxes; every
page is rendered and visually checked. The checks establish the stated
partial identities and normalization consistency. They do not establish
the missing determinant, a new quasi-RH bound, or RH.

## Mathematical review

The completed-form normalization and bounded-support argument were checked in
a separate review pass. The review included the conductor and gamma scalar,
truncation tail, exact pole-to-jump identity, disjoint-interval inequalities,
prime-3 endpoint cancellation, and the uniform discriminant argument.

The exact eta transform constants, Fourier convolution phase, level-95 cusp
orders, failure of the T₂ eigencondition, and the hypotheses of corrected
Booker–Thorne Theorem 1.1 were independently checked. The Schoenberg–Edrei
equivalence and finite-group multiplicity bound also received a separate
review pass. The finite theta statement deliberately does not rely on a
historical numerical Petersson-norm evaluation.

These were assistant mathematical review passes, not external peer review
or formal verification. A final presentation check separated the inequality
`Q(G) >= kappa ||G||^2` from `kappa > 0.635`, so the zero test function is
included without a false strict inequality.

## Exact certificates

`make check` completed successfully. The standard-library rational-interval
certificate proves:

```text
1.1913557514153 < kappa0 < 1.1913557514155
0.6352426850078 < kappa1 < 0.6352426850079
0.0422649491601 < 2 log(49/23) - 3 log(2)/sqrt(2) < 0.0422649491602
```

It also exhausts reduced primitive positive binary quadratic forms for all
fundamental negative discriminants of absolute value below 49, and checks
the norm-2 obstruction used at discriminants -23 and -31. Assertions use exact
fractions and the explicitly stated analytic remainder estimates, without
floating point comparisons.

The second script checks the S₃ representation, its invariant Hermitian
metric, tensor decomposition, inertia projection, and ramified Kraus trace.
It verifies the good and bad local coefficient-square identities through
degree 36 and the exact eta coefficients used in the T₂ contradiction.
The rational-function Euler identities themselves are proved in the note;
finite series agreement is a consistency check, not a substitute for proof.

## Original note PDF

The original note, `output/dihedral_folding.pdf`, has 18 pages.
It was compiled with pdfLaTeX/latexmk with
shell escape disabled. The final log has no overfull or underfull boxes and
no unresolved references or citations. Extracted text contains no unresolved
`??` markers. All pages were rendered with Poppler and visually checked;
the theorem and eta-counterexample pages received a larger-scale inspection.

## Boundaries of the result

There is no all-support positivity certificate, no claim of a completed RH
proof, no numerical zero verification advertised as a proof, and no claim
that the external Lean repositories were independently rebuilt. The exact
remaining inequality and the scope restriction are stated in the abstract,
README, theorem discussion, and final section of the note.
