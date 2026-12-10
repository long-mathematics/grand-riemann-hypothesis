# Grand Riemann hypothesis: dihedral folding research

**Status.** The papers give partial bounds, equivalent criteria and explicit obstructions. They do not prove RH or improve the quasi-RH bound.

The standard cubic factors at conductors 23 and 108 are the main examples in this study of dihedral folding. The [December 7 source review](SOURCE_STATUS.md#december-7-statement-archive) explains why the announced all-number-field ERH would cover them. The supplied Lean archive contains statements with proof placeholders. The new results below do not assume that announcement.

## Current papers

The December notes study the odd cubic class character at discriminant −23, its associated family of Weil forms, and the conductor-108 factor for the splitting field of $x^3-2$.

| Paper | Main contribution | What remains open |
|---|---|---|
| [Closely spaced prime windows](output/cubic_sparse_translated_pairs.pdf) | For each of the 17 cubic factors, the distinct-pair sum divided by its diagonal tends to $-1/2$ on RH. Off RH the sum is eventually positive, using $o(\log N)$ translates. | Negative signs at unbounded cutoffs. |
| [Positive divisor counts](output/cubic_positive_divisor_counts.pdf) | Either sign of a finite difference of two split-prime counts recovers the supremum of the real parts of the zeros, with a square-root floor. | A one-sided estimate along an unbounded sequence. |
| [Heavy prime powers](output/cubic_heavy_prime_masks.pdf) | A signed subset sum restricts the composite criterion to integers with many distinct small primes raised to high powers. A surviving family has large contributions of both signs. | Cancellation across the surviving composites. |
| [Balanced prime triples](output/cubic_balanced_prime_packets.pdf) | Matching traces $2,-1,-1$ gives a signed bound of $N^{22/45+o(1)}$ for the retained terms across all admissible layers in one specified prime range. | The discarded terms and the other prime ranges. |
| [A two-prime sign at every large cutoff](output/cubic_centered_prime_pairs.pdf) | Averaging over both ends gives an integer count of prime pairs. On RH it is eventually negative at every cutoff. A displaced zero makes it eventually positive at every cutoff. | Proving negativity infinitely often on even one sequence. |
| [Composite companions with three or more prime factors](output/cubic_semiprime_companions.pdf) | After removing semiprimes and prime powers, the variance of explicit composite coefficients tests RH on any prescribed sequence. The corresponding triangular sum with its prime terms included is negative at a set of cutoffs of density one. | Bounding the variance of the composite terms alone. |
| [A criterion on integers with many prime factors](output/cubic_many_factor_companions.pdf) | A finite truncation of the logarithm confines a smooth RH test entirely to composites with more than $c\log N/\log\log N$ prime factors, for any fixed $c<1$. On the first squarefree layer alone both signs have total absolute weight at least $N^{1-o(1)}$. | Square-root cancellation for the full signed sum. |
| [Reducing the sum to repeated small prime factors](output/cubic_repeated_prime_companions.pdf) | With a wider range of composite indices, a second RH test requires a small prime to divide each index to a growing power. A specified group of terms has large contributions of both signs and a provably smaller signed total. | Controlling the signed total across all admissible indices. |
| [Averaging the upper prime cutoff](output/cubic_regularized_cap.pdf) | On an unbounded sequence of squares, inward averaging in a terminal strip extends the provable negative sign to caps larger than the square-root scale by a stretched exponential. | Controlling the signed contribution of the terminal strip at a common sharp cutoff. |
| [Prime-pair caps at fixed logarithmic powers](output/cubic_log_cap.pdf) | Infinitely many nonpositive signs with cap $N/(\log N)^{1/10}$ would put every zero in the strip from $5/12$ to $7/12$. A sequence of fixed cap exponents approaching zero tests RH. | Proving the nonpositive signs for these caps at unbounded cutoffs. |
| [A lower bound for even products of comparable primes](output/level108_even_prime_products.pdf) | The original signed sum over explicit squarefree products in $(y/49,y/32]$ is at least $-C\sqrt y/\log y$ for every $y\ge49^2$. The estimate includes every even number of prime factors and pairs with negative $B(y/d)$. A $y^{1/2+o(1)}$ lower-error bound permits arbitrary square parts and additional small prime factors on specified intervals. | A uniform lower bound for the complementary cofactors in an unbounded sequence of windows. |
| [A window criterion using two prime factors](output/level108_semiprime_windows.pdf) | The negative part of the original sum over distinct primes $p,q\in(\sqrt{y/12},\sqrt{y/8}]$ detects the rightmost conductor-108 zero in every logarithmic window. The same holds for prescribed intervals of shrinking relative width $x^{-o(1)}$. | A square-root lower bound for this single prime interval on an unbounded sequence of windows. |
| [Sharp intervals of large conductor-108 cofactors](output/level108_far_cofactor_blocks.pdf) | For either parity, RH for the factor is equivalent to a one-sided bound on squarefree cofactors whose primes exceed any fixed power of $\log x$. The same criterion uses only the elementary weights $c(d)$ over $ye^{-1/\log x}<d\le y$. The original signed sum is $O_\varepsilon(y^{7/12+\varepsilon})$ through $d\le\sqrt y$ or $\mathrm{rad}(d)\le\sqrt y$. | The lower bound for these rough cofactors along an unbounded sequence of windows. |
| [A strip integral for the cubic Artin factor](output/level108_strip_defect.pdf) | A nonnegative scalar vanishes exactly under RH for the conductor-108 factor. The height-8,192 certificate bounds it above by $10^{-22347}$. At widths $1/n$, an off-line zero forces each sign on more than a quarter of every sufficiently long block. | Proving a weak sign on at least three quarters in the limit along arbitrarily long blocks. |
| [Opposite main terms for the two cofactor signs](output/level108_cofactor_sign_classes.pdf) | The two coefficient signs in the original $d>y^{1/4}$ sum give opposite terms of order $y/(\log y)^{1/3}$. Their logarithmic expansions agree in magnitude to every fixed order. Their individual signs persist for every extra endpoint cutoff $d>y/T$ once $y$ is large. | Square-root cancellation between the two sign classes. |
| [The cubic character in Masullo’s trace formula](output/level108_masullo_trace.pdf) | At the prime of norm 25, a translation changes the printed spectral sum by a factor of five and preserves the printed orbital sum. The corrected local identity and a radial test satisfying both Mellin moments give an explicit finite-height error bound. | Excluding the exterior zeros in the global trace. |
| [Localizing the prime sum to large cofactors](output/level108_gamma_cofactor_window.pdf) | A positive gamma weight localizes the conductor-108 prime-power sum to $d>y/(C\log^2 x)$ with absolute truncation error $O(x^{-10})$ throughout the window. Both signs occur at square-root scale, including for the prime-only sum. | A one-sided square-root bound for the remaining signed cofactors. |
| [Cofactor energy through the square root](output/level108_cofactor_energy.pdf) | In mean square the cofactor sum has square-root size through $d\le\sqrt y$, and through $k\ell\le\sqrt y$ for cube-free $d=k\ell^2$. The square-root cutoff is optimal for arbitrary coefficients of subpower growth. | The one-sided energy estimate for $k\ell>\sqrt y$ on an unbounded sequence of windows. |
| [A positive Weil form on short intervals](output/level108_short_weil_form.pdf) | The conductor-108 Weil form is positive for every complex test supported in a logarithmic interval of length at most $2.15$. It is also positive on two intervals separated by $\log X$ when their widths are $o(\log X/\sqrt X)$. | Positivity on arbitrary compact supports. |
| [Prime cofactors at a power cutoff](output/level108_prime_cofactors.pdf) | For every real $X>7$, the quadratic Riesz mean of $-a(n)\log n$ is positive. Order one fails at $X=59$. An off-line zero forces both signs in every sufficiently large logarithmic window for prime cofactors $p>y/U_x$, with $U_x\sim(\log x)^2/\log\log x$. | An unconditional one-sided bound in an unbounded sequence of windows. |
| [Positive cofactor averages for the prime trace](output/level108_positive_cofactor_average.pdf) | Weighting each cofactor by $\lvert c(d)\rvert^2$ gives a negative main term and an unconditional $O_\varepsilon(x^{1/2+\varepsilon})$ error for the prime sum averaged at $x/d$. Both persist when cofactor prime divisors up to $(\log x)^2$ are removed. | Controlling the individual prime sum at $d=1$. |
| [Signed cofactor sums for the cube roots of two](output/level108_signed_cofactor_range.pdf) | The signed sum is $O_\varepsilon(y^{1/2+\varepsilon})$ on every subinterval of $d\le y^{6/17}$. For $d=k\ell^2$ the estimate extends to $k^{17/6}\ell^2\le y$. A separate large-square-divisor estimate uses one common cutoff for all $y$ in each logarithmic window. | The one-sided bound for the remaining cofactors throughout an unbounded sequence of windows. |
| [Prime sums in fixed multiplicative windows](output/level108_fixed_prime_windows.pdf) | The power of the largest local prime deficit detects the rightmost zero. The part with $d>y/13$ has an exact expression in reciprocal coefficients and a one-sided RH criterion of its own. | An arithmetic bound on these deficits or on the reciprocal-coefficient sum. |
| [A Hilbert class field containing the cube roots of two](output/level108_hilbert_class_reduction.pdf) | The conductor-108 factor divides the Hecke $L$-function of an explicit unramified cubic character. A trace of three genus-three CM values generates the pure cubic field. | RH for that character, on which complex conjugation acts by inversion. |
| [Deforming the conductor-108 eta product](output/level108_eta_aspect.pdf) | Varying the aspect ratio preserves the functional equation and can produce zeros with real part greater than one. The paper identifies the arithmetic specialization at aspect ratio three. | Global control of the zeros at this specialization. |
| [A two-prime sign in a shrinking interval](output/cubic_prime_covariance.pdf) | An integer sum over pairs of nearby primes is negative infinitely often exactly when the individual cubic factor satisfies RH. Along an unbounded sequence of square cutoffs the sign holds unconditionally when the triangular weight is capped at the square root of the cutoff. | Proving negativity for two primes along an unbounded sequence. |
| [Masullo's prime shells for the two cubic characters](output/cubic_masullo_shells.pdf) | A test meeting the moment restrictions leaves a nonzero local term at 2 and 7, respectively, which the printed cutoff loses. Counting complete norm-one ideal fibers gives an exact signed square-cofactor asymptotic. | Restricting the ideal heights to primes. |
| [A positive defect for a single smooth trace test](output/cubic_masullo_positive_defect.pdf) | A single smooth test makes every omitted high zero contribute in the same direction. For both cubics the difference from the proposed capped trace lies between zero and $2^{-850}$. | Exact equality. With full critical-line multiplicities it is equivalent to the individual RH. |
| [What an exact local trace comparison would prove](output/cubic_local_trace_rigidity.pdf) | For a fixed positive strip width, exact agreement at translates accumulating at one point detects every exterior zero. A finite zero certificate already gives agreement to within $2^{-1020}$ for the two cubics. | Establishing exact agreement from arithmetic. |
| [A log-free prime comparison for seventeen cubic characters](output/cubic_trace_windows.pdf) | A rationally weighted count of primes with zero or three roots tests each cubic factor directly. If RH fails, the count has long intervals of each sign in every sufficiently large fixed-ratio window of suitable width. | A power saving in the number of failures at integer cutoffs, even along one unbounded sequence. |
| [Split-prime centers through ten billion](output/cubic_deficit_center_counts.pdf) | The splitting-field deficit is positive at every real center through ten billion for both cubics. Above center 59 the normalized margins exceed 2.5 and 3.3. A second-moment formula detects zeros attaining the supremum of the real parts. | An upper bound for failures beyond the certified range, including when the supremum is unattained. |
| [The cost of isolating the unit cofactor](output/level23_unit_cofactor_inversion.pdf) | Signed combinations remove every short cofactor through a chosen cutoff and cancel the density exactly. The sharp cost quantifies how much separate error bounds lose. | Controlling the surviving signed sum at the quarter-power scale. |
| [Laguerre positivity at almost every cubic height](output/cubic_laguerre_density.pdf) | For every fixed positive fraction of log height, all orders above that threshold are positive outside a power-saving exceptional set. Small orders have a positive dyadic mean in a growing range. | Pointwise positivity at exceptional heights and control of the remaining orders. |
| [Laguerre tests for the original cubic functions](output/cubic_laguerre_tests.pdf) | At each height RH reduces to a polynomial minimum on the interval from 0 to 1/4. Only logarithmically many orders are needed. An independent argument-principle count certifies all 20,185 and 22,201 positive-height zeros through 8,192 at levels 23 and 108, respectively. Every one is simple and on the line. | Proving the minimum is nonnegative at every real height. |
| [One-sided cofactor sums for two cubic prime deficits](output/cubic_shell_cofactors.pdf) | A weighted sum of deficits has a positive square-root main term in both fields. For the original prime deficit, RH is also equivalent to eventual positivity at just the square-indexed completely split primes, or at the indices given by any fixed positive integer power. | Proving a power saving in the number of failing centers, even along one unbounded sequence. |
| [Short cofactors supported on completely split primes](output/level23_principal_cofactor_masks.pdf) | At level 23 the combined signed conductor count over squarefree cofactors up to the square root has a negative main term, even after removing all completely split primes up to the square of the logarithm. | Controlling the individual conductor count at the quarter-power scale. |
| [Local prime inequalities for two cubic splitting fields](output/local_cubic_prime_deficits.pdf) | A density comparison using only completely split primes in a fixed interval around each split prime is equivalent to RH for each splitting field. It passes at every real center through $10^8$ for $z^3-z-1$ and $10^7$ for $z^3-2$. | Proving the sign in arbitrarily large windows. |
| [Weng and Duursma phase tests on the level-23 theta kernel](output/level23_circle_phase_tests.pdf) | For both cubic characters, all zeros of the derivative of order $k$ of the completion through height $e^{k/100}$ are simple and on the line for all sufficiently large $k$. The phase estimate also applies to the sixteen class-number-three fields. | Passing from increasing derivative order to the original function at unbounded heights. |
| [Crossings of the principal quadratic form](output/level23_prime_product_crossings.pdf) | A normalized product over the primes represented by $u^2+23v^2$ gives an RH test at upward crossings of their weighted log sum. Exactly 14 crossings occur through one billion, and each passes. | Proving the inequality at unbounded scales. Under the stated zero-free inputs, it suffices to find arbitrarily large windows in which every crossing passes. |
| [A Gaussian bound for the prime-ideal product](output/level23_prime_product_heat.pdf) | The verified zeros through height 4,096 imply a negative upper bound for a Gaussian average at all large centers. A broader average has a classical one-sided bound after an explicit correction. | The matching lower bound on even one unbounded sequence of centers would settle the cubic-field case. |
| [Sixteen cubic fields and their sextic closures](output/class_three_prime_products.pdf) | Each cubic field has a strict prime-product sign criterion. Fourteen sextic closures violate that sign arbitrarily far out, even if their cubic factors satisfy RH. | The eventual sign for the individual cubic fields. |
| [One long prime in the cofactor sum](output/level23_one_long_prime.pdf) | The original two-prime sum satisfies a recurrence with one long prime. A second identity with positive cofactor weights confines all negative multipliers to the middle of three specified scales. Its cutoff profile has a positive integral formula. | Bounding the signed recurrence at its original constant scale. |
| [Class-group weighted cofactor estimates](output/level23_torsion_cofactor_moments.pdf) | The root mean square over auxiliary quadratic fields is asymptotic to a positive constant times $X^{1/4}$. Pagano’s results allow the full 3-torsion weight. After removing one shell of prime cofactors the complementary sum has a negative main term on average. | Removing the auxiliary square cofactors from the individual estimate. |
| [Rough conductors in the moving two-prime sum](output/level23_moving_residual_layers.pdf) | The original two-prime sum equals a signed count on conductors with a growing minimum number of distinct large prime factors, up to an error tending to zero. | Cancellation between the positive and negative centered field counts on the same product window. |
| [The hard tail in the norm-square sieve](output/level23_hard_square_tail.pdf) | At the square-root cutoff, divisors with a large product of irreducible prime factors cost at most $O(X^{1/4})$. Every displaced cubic-field zero survives in the Mellin transform of the full tail. | Bounding the remaining divisors at the quarter-power scale. |
| [Quadratic characters and cubic splitting](output/level23_quadratic_observers.pdf) | A growing set of quadratic observations still incurs a sharp loss in one-sided prime estimates. A separate prime-ideal product satisfies the required sign through $10^7$. | Signed cancellation across short cofactors, or an eventual sign for the prime-ideal product. |
| [Squarefree norms and sharp conductor counts](output/level23_norm_square_cutoff.pdf) | In the centered norm sieve, all square divisors through $X^{3/8}$ together have error $O(X^{1/4})$ at large $X$. The sharp field count averaged over square ideal norms has a negative square-root secondary term. | Cancellation among the larger square divisors in the actual conductor count. |
| [One prime square cofactor](output/level23_prime_square_cofactors.pdf) | One completely split prime cofactor gives an eventual negative bias. With a signed cofactor, the growth exponent of either sign equals half the rightmost cubic zero exponent in every class-number-three field. | Bringing the individual growth exponent down to one quarter. |
| [Counting totally real cubic fields](output/level23_ring_class_counts.pdf) | The two-prime trace is a centered count of fields of discriminant $69p^2q^2$. A quarter-power bound holds after averaging over square norms of ideals. Two explicit density terms give a criterion for removing this average. | Controlling the contribution of large square divisors. |
| [Dihedral folding](output/dihedral_folding.pdf) | Uniform bounded-support Weil positivity, exact local folding, and kernel obstructions. | Positivity for arbitrary support; RH for the target family. |
| [ERH transfer addendum](output/erh_transfer.pdf) | One-sided Landau criterion, level-23 entropy identity, arithmetic transfer analysis, and quasi-RH audit. | The required arithmetic determinant and residual decay; an improved zero-free boundary. |
| [Central conjugation and prime traces](output/central_conjugation_descent.pdf) | Conditional Brauer descent for all Artin representations with central conjugation, obstruction for our odd family, and an exact Laguerre prime criterion inspired by the RP comparison. | The global finite-interval prime estimate; RH or an improved quasi-RH bound for our target. |
| [Wider Weil support](output/dihedral_rh.pdf) | Uniform positivity through $L=(\log 5)/2$, with an Arb certificate. | Arbitrary support. |
| [Prime-window lower bound](output/level23_prime_bound.pdf) | Two exact alternatives for the lower limit and localization to short cofactors. | Choosing the finite alternative. |
| [Twists and combined cofactors](output/level23_transfer.pdf) | Averaging away the quadratic twist, cancellation of the even–odd difference, and all quadratic Jensen tests. | A constant lower bound for the full signed cofactor sum. |
| [Global jet index](output/level23_jet_index.pdf) | An ideal index with the exact binomial prime weights, an integer gcd, and an equivalent one-sided bound. | The upper bound at square-root precision for all indices. |
| [Prime ranges and index oscillations](output/level23_index_bound.pdf) | Square-root control through $p \le n^{11/21}$ using Hu, unconditional oscillation of both signs, and a finite certificate through $10^7$. | The remaining large-prime sum at unbounded $n$. |
| [CM jets and a finite zero count](output/level23_cm_jets_and_zeros.pdf) | Elliptic and quadratic Taylor lattices give the exact index away from eight explicit primes. All 4,143 positive zeros through height 2,048 are simple and on the line. | The global one-sided size bound, or a theorem covering every higher ordinate. |
| [High zeros of the cubic class character](output/level23_high_ordinates.pdf) | A critical-line sign change in every sufficiently high interval of radius $T^{2/5+\varepsilon}$, with growing excursions of both signs. Explicit Jensen degree bounds from the finite certificate. | Excluding an off-line pair above the current height certificate. |
| [The binomial index and high zeros](output/level23_gaussian_index.pdf) | Square-root precision for primes through $n^{5/9}$. Gaussian averages of the full index converge as the center tends to infinity for each integer width parameter from 2 through 2,896. | An upper bound for the signed prime sum in (L) for unboundedly many width parameters. |
| [Signed cofactor sums](output/level23_signed_cofactors.pdf) | An explicit limit for a weighted sum of Gaussian prime windows, a relation between dilates of the original compact cofactor sum, and square-root precision in the index through $n^{500/899}$ using Hu. | A bound for the companion terms after isolating the original sum. |
| [Heat derivatives and zero density](output/level23_heat_density.pdf) | Positivity at all sufficiently large orders for growing heat times, and a lower bound on the fraction of integer tests a displaced zero would violate. | Positivity on a sufficient fraction of the full integer boxes. |
| [Which cofactors carry the prime sum?](output/level23_companion_packets.pdf) | Bounds for nonsquarefree cofactors, a parity obstruction at the original cutoff, and a criterion involving only products of two primes. | A one-sided estimate for the combined squarefree terms or for the two-prime sum. |
| [Bounds and sign changes for the companions](output/level23_companion_windows.pdf) | A finite uniform bound for both original compact sums, and localized excursions forced by any off-line pair. | An upper bound at every sufficiently large center. |
| [Two-prime cancellation](output/level23_two_prime.pdf) | A logarithmic saving for the signed prime pair, an equivalent excess count on the principal quadratic form, and a uniform finite certificate. | The subpower upper bound at unbounded centers. |
| [Primitive parity on quadratic norms](output/level23_primitive_parity.pdf) | A one-sided test using one quadratic form, two-sided square-root oscillation, and a zero-free rectangle for every class-number-three example. | An upper bound for the parity sum at all square cutoffs. |
| [Square-root estimates for marked prime factors](output/level23_marked_transfer.pdf) | Square-root errors for squarefree products of completely split primes and for two positive prime-factor weights. | A one-sided error bound for the signed average over the fixed interval $[1,2]$. |
| [Positive excursions of the sharp marked count](output/level23_positive_heat.pdf) | Exact exponential rate of either positive-part Gaussian average at every large center. A certified negative interval gives an upper bound below $4.78\times10^{-519}$ at ten million. | Subexponential growth at one unbounded sequence of centers. |
| [Two cubic twists of an elliptic curve](output/level23_cubic_twist_jets.pdf) | A single pair of curves over the totally real field of discriminant 69 realizes the cubic representation. Its Taylor coefficients give a rational denominator with exact local exponents. | The one-sided upper bound for the primitive denominator. |
| [Bessel averages of the combined short cofactors](output/level23_bessel_positive_kernel.pdf) | The signed averages of both compact cofactor sums decay exponentially at all sufficiently large logarithmic centers for explicit smoothing scales. | A one-sided estimate at scales tending to zero. |
| [Bessel prime windows](output/level23_bessel_prime_windows.pdf) | A verified approximation by the first zero pair on a finite interval. At unbounded centers, a mean over a prescribed grid detects any off-line zero. | A subexponential arithmetic bound on one unbounded sequence of grids. |
| [Large prime factors of the cofactor divisor](output/level23_rough_prime_factors.pdf) | Power-saving estimates isolate an even number of at least two large primes. An abelian comparison forces at least the square root of the logarithm in irreducible primes after reweighting. | Cancellation between the surviving divisors. |
| [A window requiring both splitting types](output/level23_two_class_windows.pdf) | A one-sided test in a fixed ratio of scales requires many completely split and many irreducible primes in the same divisor. | A signed bound for this window at unbounded centers. |
| [Pell orders in the two residue tori](output/level23_pell_ranks.pdf) | One norm-one unit tests every unramified cubic splitting case outside 2 and 3, and bounds parts of the jet index at square-root scale. | The contribution of large, nonsmooth orders. |
| [Partial parity on primitive norm forms](output/level23_partial_parity.pdf) | A square-root bound holds uniformly for all prime masks through a logarithmic cutoff of exponent two. The worst positive exponent is determined above that cutoff. | The omitted prime factors in the complete parity sum. |
| [A dense line in six elliptic curves](output/level23_dense_leaf.pdf) | The line has the exact jet denominator and attains equality in Tang’s density inequality. A fixed rational projection in the additive parameter retains all ordinary primes to square-root precision. | A finite-scale upper bound for the denominator in the geometric parameter. |
| [Two interval indicators and the cubic Weil pairing](output/level23_weil_intervals.pdf) | Exact critical-coefficient minimum through one hundred million and all-cutoff positivity at a subcritical exponent. | Eventual positivity of the centered prime sum at completely split primes. |
| [The irreducible primes as two squared periods](output/level23_harmonic_prime_trace.pdf) | Two weight-three Fourier coefficients have normalized squared length exactly one at irreducible primes and zero at the other good odd primes. | A sharp upper estimate for their Petersson periods. |
| [Standalone proof of Vilela Jato’s Conjecture 3.5](output/level23_mod_four.pdf) | A Sturm certificate proves Vilela Jato’s mod-four conjecture at every relevant prime. | A bound for the cumulative splitting discrepancy. |
| [The 2-adic image and collision factor of the level-23 Jacobian](output/level23_collision_densities.pdf) | The image contains the full rational-determinant kernel modulo four, and Vilela Jato’s exceptional factor is exactly $23/9$. The signed cubic trace has mean tending to $10/23$ within the growing divisibility tests. | Cancellation between those primes and their complement at square-root precision. |
| [A quartic splitting test for inert primes](output/level23_inert_quartic.pdf) | At every inert prime, $4\mid v_p$ exactly when the unique root of $x^3-x-1$ modulo $p$ is a square. The quartic $x^4-8x+4$ gives an integral norm-form test. | Control of the cumulative signed splitting counts. |
| [Oriented theta in every even genus](output/level23_oriented_theta.pdf) | Growing multiplicity in one integral coefficient with odd quotient. | A size bound at the original prime-sum scale. |
| [A squarefree quaternion formula](output/level23_squarefree_quaternion.pdf) and [all integer indices](output/level23_quaternion_prime_powers.pdf) | Strict positivity of a signed rank-four count at every index and explicit local spectral factors. | Cancellation of the parity of the count on primes. |
| [Orientations at the primes two and three](output/level23_prime_three_orientations.pdf) | Every embedding has the same sign in each rank, with exact generating functions for both counts. | Both signs occur in higher rank at other primes of the same splitting type. |
| [Pairings of ideals of equal norm](output/level23_class_seesaw.pdf) | A mixed theta period has the cubic factor squared. A positive coefficient determinant acquires extra zeros. | The sign of the class-projected Weil determinant. |
| [Frobenius graph intersections](output/level23_frobenius_graphs.pdf) | An explicit divisor correspondence gives the signed local cubic trace after restriction to a real quadratic field. | A period comparison across rational primes. |
| [Three CM eigenforms for the cubic family](output/dihedral_cm_eigenpacket.pdf) | One positive operator detects the three-cycle contribution at every rational prime power. The angular factors cancel in its Rankin–Selberg quotient. | A cumulative estimate with the required main term. |
| [Two quadratic angles](output/level23_two_cm_angles.pdf) | Mixed angular moments recover the negative prime-power mass with polynomially small error. Both angular degrees are positive. | An upper bound for their weighted mean square. |
| [A sharp weighted prime inequality](output/level23_weighted_prime_sign.pdf) | Irreducible primes dominate twice the completely split primes at every cutoff with weight $(\log p)/p^{9/10}$. The sharp upper bound for the signed sum comes from $p=2$. | A constant upper bound at exponent $1/2$ for unbounded cutoffs. |
| [Generalized factorials of the cubic field](output/level23_cubic_factorials.pdf) | Exact prime-power valuations in a ratio of factorials, including the correction at 23. Its reduced numerator and denominator both have exponential growth. | A square-root bound, with an arbitrarily small loss in the exponent, on either sign of the log ratio of binomial factorials. |
| [The eta-weighted prime and cofactor sums](output/level23_eta_prime_race.pdf) | A pointwise sign for each short cofactor sum with an exponential weight. The eta-weighted signed prime sum with a logarithm has a negative main term unconditionally. | Proving its eventual negative sign after removing the prime logarithm would give cubic RH. |
| [A prime race with no centering constant](output/level23_sparse_prime_race.pdf) | RH is equivalent to a strict comparison of two products of rational primes at integer cutoffs $n^d$ for any fixed integer $d>1$. The weighted sign holds at every real cutoff from $6/5$ (exclusive) to $10^8$. | Eventual dominance of the irreducible-prime product over the squared split-prime product. |
| [Balanced selections in the two-prime sum](output/level23_balanced_prime_rectangles.pdf) | Both signs persist at the full unsigned scale in selected prime rectangles after any fixed finite list of marginal density moments cancels. | Cancellation when the splitting classes are recombined in the full sum. |
| [A semiprime sign in a factor-nine interval](output/level23_threefold_prime_window.pdf) | A weighted comparison of distinct semiprimes in $[x/3,3x]$ is equivalent to cubic RH. Its sign holds at every real center $2<x\le1000$. | Proving the sign on an unbounded tail. |
| [Sign reversals in a dyadic interval](output/level23_compact_pair_sign.pdf) | Every nonnegative weight of positive mass on $[x,2x]$ gives excursions of both signs for distinct semiprimes, unconditionally. | The minimum width permitting eventual positivity. |
| [Cumulative cofactor primes](output/level23_cumulative_prime_pairs.pdf) | Cubic RH is equivalent to eventual positivity with a smooth cutoff on the smaller prime at a power of $\log X$, using the factor-nine window at every allowed center. | An unconditional lower bound on the signed sum at those cutoffs. |
| [A moving sharp prime cutoff](output/level23_moving_prime_prefix.pdf) | For the narrow box-convolution window and a sharp cofactor cutoff at most logarithmic of the stated form, both signs recur as the center moves, even with the exponent $9/10$. | Control at the original larger cofactor scale. |
| [A finite spectral range for the unlogged eta prime sum](output/level23_eta_spectral_range.pdf) | The sign holds for every real $0<X\le e^{12750}$ using finite zero certificates and the classical critical strip. Any later failure localizes an off-line zero. | Establishing the sign for unbounded $X$. |
| [An integer sign test](output/level23_integer_prime_sign.pdf) | Cubic RH is equivalent to eventual nonpositivity of a fixed integer sequence at powers of degree $d$, for any fixed positive integer $d$. An exact sieve verifies all fourth prefixes through $10^8$. | Proving the integer inequality on a tail. |
| [Counting prime divisors on two quadratic forms](output/level23_additive_norm_counts.pdf) | Counting distinct prime divisors gives an RH criterion for each imaginary quadratic field of class number three. Repeated prime factors have a positive unconditional leading term. | The eventual ordering of the two weighted lattice counts. |
| [A smooth-norm comparison with six cofactors](output/level23_fixed_smooth_norms.pdf) | With prime divisors restricted to $2N/27$, the complementary prime sum has just six nonzero cofactor coefficients. The eventual ordering of the two weighted ellipse counts is equivalent to cubic RH. | Proving the ordering for all sufficiently large $N$. |
| [A fixed positive average of the six-cofactor sum](output/level23_positive_average.pdf) | A probability measure with log-scale standard deviation below 0.046 gives an unconditional upper limit below −0.0176. The same measure bounds averages of the original signed companions. | Bounding the positive part of the centered second difference at every sufficiently large center. |
| [Curvature through one hundred million](output/level23_curvature_range.pdf) | The positive curvature of the six-cofactor sum stays below 0.005077 at every real cutoff through $10^8$. A rational prime-product comparison at infinitely many integer endpoints is equivalent to cubic RH. | Extending the comparison, verified through 262,144, to an unbounded sequence. |
| [Higher Pell powers in the two-prime sum](output/level23_kummer_information.pdf) | Mixed power tests using primes from the cofactor range replace the original cubic trace with total absolute error tending to zero. Pure higher powers leave a positive density of both splitting types indistinguishable. | A one-sided bound on the signed sum of the mixed power tests. |
| [Removing real zeros from the Fricke kernel](output/level23_fricke_deconvolution.pdf) | Removing any one real zero pair preserves a positive strictly decreasing density, and removing any two preserves positivity. A model with off-line zeros retains log-concavity after every initial sequence of real-pair removals. | An arithmetic argument excluding the remaining off-line zeros. |
| [Second differences at sparse integer cutoffs](output/level23_sparse_geometric_mesh.pdf) | For the compact window with $q=2$, one fixed one-sided inequality at consecutive cutoffs $\lfloor\exp(n^{1/3})\rfloor$ is equivalent to cubic RH. There are only $O((\log X)^3)$ such indices up to $X$. | Establishing the bound on the tail of the sequence. |
| [Curvature on power grids](output/level23_sparse_curvature.pdf) | The signed second difference on fourth powers tends to zero unconditionally. For every fixed $d\ge3$, the exponent of each sign on powers of degree $d$ equals the supremal zero displacement minus $2/d$. | A one-sided bound after multiplication by $n^2$. |
| [Zeros of the derivative](output/level23_derivative_caps.pdf) | A displaced zero of the cubic function forces a left-half-strip zero of its derivative within an explicit distance. The closed left half-strip is free of derivative zeros through height 4,095.5. | Excluding derivative zeros in the open left half-strip at all greater heights. |
| [Finite Pick matrices and central Hankel matrices](output/level23_hermite_biehler.pdf) | Pick positivity holds for any 128 distinct points in the upper unit half-disk at −23 and any 112 in each of the sixteen fields. At every fixed moment shift the limiting Hankel negative index counts the distinct zeros left of the line. | Positivity at all ranks for a fixed shift. |
| [Orders of the cubic unit](output/level23_cubic_unit_orders.pdf) | At irreducible primes the roots of the cubic have a common multiplicative order. Removing all primes of this type with order at most a fixed multiple of the cube root of the prime changes the original compact trace sum by a quantity tending to zero. | Cancellation among the remaining primes of large order. |
| [Finite witnesses for a displaced zero](output/level23_finite_prime_witness.pdf) | One hypothetical off-line zero forces both signs of the six-cofactor sum after any specified starting cutoff and before an explicit endpoint, even when neighboring zeros cluster. The two original companion sums have opposite signs at common witness integers. | A one-sided estimate valid throughout every required interval. |
| [Sixteen zero certificates and a common prime inequality](output/class_three_prime_signs.pdf) | All 77,866 positive-ordinate zeros through height 2,048 across the sixteen fields are simple and on the critical line. Both fixed Bessel prime sums are negative throughout the corresponding finite prime range. | Ruling out off-line zeros above the certified heights. |
| [Repulsion of a displaced cubic zero](output/level23_heat_repulsion.pdf) | An explicit bound for the logarithmic derivative improves the unconditional upper bound for the level-23 de Bruijn–Newman constant to 0.120357474. | Showing the constant is zero. |
| [Long runs with six cofactors](output/level23_fixed_smooth_intervals.pdf) | Every sufficiently large interval $[X,X^{1+\epsilon}]$ contains long consecutive runs of the required sign. An equivalent rational prime product has exactly two crossings of one above 2 through one million. | Extending the one-sided estimate to all sufficiently large cutoffs. |
| [A fixed Bessel prime test](output/level23_fixed_bessel_prime.pdf) | The logged and unlogged prime sums with one fixed weight are negative for $1\le X\le\exp(\exp(4096))$. Each eventual sign is equivalent to cubic RH. | Establishing either sign at unbounded scales. |
| [Sparse point tests](output/level23_sparse_eta_samples.pdf) | The original eta sign only needs to hold at the integers $\lfloor e^{h\sqrt j}\rfloor$ for one fixed $h>0$. A single prime sum with the average trace from the 16 class-number-three fields, at centers $u\log u=j$, tests cubic RH for all sixteen. | A proof of the sampled inequality for every sufficiently large index. |
| [Real zeros at shrinking heat times](output/level23_heat_zeros.pdf) | Real, simple high zeros for the deformed completion at heat times down to $a/\log(CT)$ for any $a>3/8$. | Reaching heat time zero. |
| [What induction can detect at conductor 23](output/level23_transfer_orders.pdf) | A compatible assignment of zero orders across fields explains why totally real and CM induction identities leave this character open. | An estimate that uses arithmetic outside the covered field factors. |
| [Iterated eta convolutions](output/level23_eta_convolution.pdf) | Every fixed convolution depth above one has infinitely many sign reversals, with an asymptotic count. A running integral of the unlogged prime sum has a uniform one-sided bound. | Passing from the integral to the value at an individual scale. |

The [verification record](VERIFICATION.md) separates exact certificates,
assistant mathematical reviews, and floating-point consistency checks.

## Square divisors and one prime cofactor

At squarefree conductors $f>1$ coprime to 138, four times the number of cubic fields of discriminant $69f^2$ is the number of representations of $f$ by $x^2+xy+6y^2$. In the resulting signed class discrepancy, every divisor $d$ through $X^{3/8}\exp(b\sqrt{\log X})$ can be removed from the squarefreeness sieve at total cost $O(X^{1/4})$ for some $b>0$. With Liu’s stated strip the admissible exponents are 0.38477372 for a sharp cutoff and 0.39312988 for a smooth cutoff, allowing $X^\varepsilon$ in the error. [Proof](papers/level23_norm_square_cutoff.tex) · [Lattice verifier](scripts/check_level23_norm_square_cutoff.py)

Summing the squarefree trace at $X/p^2$ over completely split primes has an eventual negative main term of order $\sqrt X/(\log X)^2$. The prime-density term of order $\sqrt X/\log X$ vanishes exactly. The sum crosses zero exactly once between 48,227,426 and 48,227,427. For the corresponding signed prime sum with odd-exponent trace weights, the infimum of one-sided growth exponents is exactly half the supremum of the real parts of the cubic zeros, independently of rational RH. This holds separately for each of the sixteen discriminants. [Proof](papers/level23_prime_square_cofactors.tex) · [Crossing verifier](scripts/check_level23_prime_square_cofactors.py)

## A conductor count for the discriminant −23 character

For distinct primes $p,q$ not dividing 138, let $N(pq)$ count cubic fields of discriminant $69p^2q^2$. If both primes split in the quadratic field of discriminant −23, then $a_pa_q=3N(pq)-2$. The field count is 2, 0, or 1 when both, one, or neither of the primes splits completely in the original cubic. A single global unit gives the relation between the two local characters. [Arithmetic proof](papers/level23_ring_class_counts.tex) · [Cohen and Thorne](https://arxiv.org/abs/1301.3563)

For squarefree conductors coprime to 138, the smoothed field count has a positive linear residue and a negative cube-root residue. Given RH for the two abelian factors, an upper bound after subtracting these terms, of order $X^{1/4+\varepsilon}$ for each positive $\varepsilon$, is equivalent to RH for the cubic class character. Averaging the signed discrepancy over square norms of ideals of the cubic field gives a bound for all sufficiently large $X$ below the quarter-power scale, even after excluding small prime cofactors. The square-divisor contribution through $X^{1/8}$ meets this precision classically. With Liu’s stated strip, the covered range extends through $X^{0.17938965}$. [Proof and computations](output/level23_ring_class_counts.pdf) · [Liu’s strip](https://hexagonmath.org/2611.00741v1)

## Prime divisors on two ellipses

For each positive integer $N$, give every nonzero lattice vector of norm $n\le N$ the weight $(N+1-n)\omega(n)$, where $\omega$ counts distinct prime divisors. At discriminant $-23$, compare the total for $u^2+uv+6v^2$ with the total for $2u^2+uv+3v^2$. Cubic RH is equivalent to the principal form having the smaller total at all sufficiently large $N$. Even testing only the squares, or any other fixed positive integer power, suffices. Counting prime factors with multiplicity reverses the predicted ordering. Counting only the extra multiplicities gives a positive leading term unconditionally. There is also a criterion using lattice points whose norms have only small prime factors. At the square cutoff $j^2$, count triples $(u,v,k)$ with $0<Q_i(u,v)\le k\le j^2$ and every prime divisor of $Q_i(u,v)$ at most $j$. The principal form must eventually have at least as many triples. Its count is larger for every $60\le j\le10000$; at $j=59$ it is smaller by 594. [Lattice comparison](papers/level23_additive_norm_counts.tex) · [Integer calculation](scripts/check_level23_eta_prime_sign.py)

A second comparison admits all norms $n\le N$ whose prime divisors are at most $2N/27$. Give each representation weight $\binom{N-n+2}{2}$. The eventual predominance of the principal form is equivalent to cubic RH, even at square cutoffs alone. For $N>(27/2)^2$, each excluded norm has one large prime and only six cofactors have nonzero class coefficient. They are $1,6,8$ with sign $+1$ and $2,3,13$ with sign $-1$. Among all positive integers $N\le10^6$, the principal count is smaller precisely on $2420\le N\le3376$ and larger everywhere else. [Proof](papers/level23_fixed_smooth_norms.tex) · [Exact counts](scripts/check_level23_fixed_smooth_counts.py)

For the unlogged eta prime sum, the verified inequality holds for every positive real $X$ through $e^{12750}$. The arithmetic sieve, prime-power interval calculation and explicit formula cover overlapping ranges. The conductor-23 height certificate is still 4,096. For $U=\log X\ge30$, a sign failure would force a zero with $|\gamma|>4096$ and $(\beta-1/2)U>\pi|\gamma|/2-6\log|\gamma|-5$. Hu’s stated $7/8$ bound extends the sign range through $e^{17000}$. [Proof and dependencies](papers/level23_eta_spectral_range.tex) · [Spectral constants](scripts/check_level23_eta_spectral_range.py) · [Prime powers](scripts/check_level23_eta_power_bridge.py)

## Six cofactors at arbitrarily large scales

Let $D(N)$ be half the difference of the two smooth-norm representation counts with threshold $2N/27$ and weight $\binom{N-n+2}{2}$. For every $\epsilon>0$ and $0<\eta<1$, every sufficiently large $[X,X^{1+\epsilon}]$ contains consecutive integers from $Y$ through $Y+\lfloor Y^{1-\eta}\rfloor$ on which $(\log N)D(N)/N^{5/2}>0.05774$. If a zero is off the critical line, every such interval also contains a long negative run. The associated signed prime product exceeds one precisely for integer cutoffs $2391$ through $3032$ in the first million. [Theorem and prime product](papers/level23_fixed_smooth_intervals.tex) · [Continuous cutoff verifier](scripts/check_level23_six_prime_product.py)

With the fixed density $k(v)=K_{iv/2}(1)^2/(2\pi K_0(2))$, put $U=\log X$ and sum $a_p k(U-\log p)/\sqrt p$ over good primes. This sum and its variant with a factor $\log p$ are strictly negative at every real $0\le U\le e^{4096}$. The zero certificate ends at ordinate 4,096. At unbounded scales it suffices to prove either sign at the explicit centers $u_j\log u_j=j$, one test per positive integer $j$. [Finite range](papers/level23_fixed_bessel_prime.tex) · [Sparse converse](papers/level23_sparse_eta_samples.tex)

The same sparse centers give one test for all sixteen imaginary quadratic fields of class number three. Use the mean of their prime traces and the common density $K_{iv/2}(64)^2/(2\pi K_0(128))$. Its eventual nonpositive prime sum is equivalent to simultaneous RH for the sixteen cubic factors. At a shared zero their multiplicities add in the transformed sum. [Family criterion](papers/level23_sparse_eta_samples.tex)

## A semiprime comparison in a fixed interval

At an unramified prime, call the cubic $z^3-z-1$ split if it has three roots and irreducible if it has none. Count unordered products of distinct primes in $[x/3,3x]$ with the explicit smooth weight in the paper. Cubic RH is equivalent to eventual strict positivity of four times the count of two split primes plus the count of two irreducible primes minus twice the mixed count. The inequality holds unconditionally on $2<x\le1000$ and at the tested centers $10^4$ and $10^5$. On $[x,2x]$, every nonnegative test of positive integral forces both signs for this comparison. [Factor-nine proof](papers/level23_threefold_prime_window.tex) · [Finite arithmetic](scripts/check_level23_semiprime_counts.py) · [Dyadic obstruction](papers/level23_compact_pair_sign.tex)

## A one-sided bound valid at every cutoff

Put $a_p$ equal to the number of roots of $z^3-z-1$ modulo $p$, less one. For every real $x\ge2$ and $s\ge9/10$, we obtain

$$
\sum_{p\le x,\ p\ne23} a_p\frac{\log p}{p^s}\le-\frac{\log2}{2^s}.
$$

Equality holds exactly for $2\le x<3$. At $s=1/2$ interval arithmetic proves the same sharp bound through $10^8$. Even a constant upper bound at $1/2$ for all sufficiently large $x$ would imply cubic RH. The all-cutoff proof at $9/10$ uses Hu’s seven-eighths strip, the certified low zeros, and a bound on the high-zero contribution. Integrating two bounded prime prefixes also gives a lower bound for the signed two-prime sum with a logarithmic weight below the product cutoff. [Proof](papers/level23_weighted_prime_sign.tex) · [Interval verifier](scripts/check_level23_weighted_race.py)

For the product comparison at $X$ and $5X/3$, an off-line zero would force more than $4096/\pi$ sign reversals per unit of $\log X$ in the limiting lower average, even when testing only cutoffs $n^d$ for any fixed integer $d>1$. An arithmetic upper bound on that rate would provide a route combining an all-height theorem with the finite zero certificate. [Sign-reversal theorem](papers/level23_sparse_prime_race.tex)

## Three CM eigenforms and two quadratic angles

For every imaginary quadratic field with a cubic ideal class character, the variance of three weight-three CM eigenforms gives the three-cycle indicator at every prime power. The sum of their three diagonal Rankin–Selberg logarithms minus the three mixed logarithms cancels the angular factors exactly. At discriminant $-23$, a second imaginary quadratic field separates distinct active prime powers up to $X$ at angular distance $\gg X^{-1/2}$. Positive Fourier weights of order $O(\sqrt X\log X)$ in each of the two variables recover the negative mass in the interval test to absolute error $O(X^{-2})$. The inner sums can be taken over rational primes using products of holomorphic CM periods and quadratic congruence conditions. An upper bound at the first completely split prime in each occupied interval $[n^d,(n+1)^d)$, for any fixed $d>1$, would suffice. [Three-form proof](papers/dihedral_cm_eigenpacket.tex) · [Angular reconstruction](papers/level23_two_cm_angles.tex)

For the original two-prime sum, one can choose actual prime intervals for which both marginal cubic density terms cancel. Even after requiring any fixed finite list of Mellin moments to cancel in each variable, these selected contributions can have either sign and magnitude of order $\sqrt x/\log M$. The full sum admits a Fourier approximation with $O(\sqrt M)$ modes and polynomially small absolute error at the prescribed cofactor scale. [Two-prime proof](papers/level23_balanced_prime_rectangles.tex)

## Two-interval tests and oriented theta coefficients

For the standard cubic factor $A$, take $`h_{X,c}=\mathbf{1}_{(0,1]}+c\,\mathbf{1}_{(0,1/X]}`$. At $c=\sqrt X$, its Weil self-pairing has a unique minimum on the full real interval $1\le X\le10^8$. It occurs at $X=23$ and equals $0.39567728982360868255$ to twenty decimal places. For every $X\ge1$, Hu’s strip gives positivity at $c=X^{1/8}$. We prove that eventual nonnegativity of the centered first-power sum $G(p)$ at the completely split primes alone would give positivity at the critical coefficient for every $X$ and prove RH for this factor. The explicit formula determines both the centering of $G$ and its positive bias from prime squares. [Two-interval proof](papers/level23_weil_intervals.tex) · [Arb certificate](scripts/check_level23_weil_intervals.py) · [Alpöge’s two-interval test](https://alpo.ge/remark.pdf)

The negative cubic trace has an exact expression as the sum of two squared weight-three Petersson periods. For an irreducible prime the unique positive odd solution of $u^2+23v^2=8p$ gives the two coefficients $u^2-23v^2$ and $\pm uv$. Their weighted squared sum is exactly $(8p)^2$. At completely split and transposition primes both coefficients vanish. The last one-sided estimate can therefore be stated for a positive operator on a fixed space of cusp forms. [Harmonic prime identity](papers/level23_harmonic_prime_trace.tex) · [Period bound](papers/level23_weil_intervals.tex)

Write $a_n=[q^n]\eta(z)\eta(23z)$ and $v_n=[q^n]\eta(z)^2\eta(23z)^2$. For every odd $n$ coprime to 23 with $(n/23)=1$ we prove $v_n\equiv(n-1)a_n\bmod4$. This settles Conjecture 3.5 of Vilela Jato for primes represented by $2x^2+xy+3y^2$. The finite part of the proof checks all 528 relevant Fourier coefficients through the Sturm bound 2,208. [Mod-four proof](papers/level23_mod_four.tex) · [Exact checker](scripts/check_level23_mod_four.py) · [Original conjecture](https://hexagonmath.org/pdf/2611.00935v1#page=3)

At every rank $2m$, a single integral oriented theta coefficient is divisible by $n^m$ with odd quotient for every squarefree odd product $n$ of irreducible cubic primes. In rank four the signed count $b_2(n)$ is strictly positive for **every positive integer**. At odd good primes its parity detects the three-cycles. The two-sided quaternion-ideal calculation gives its Euler factors and a summatory estimate. Establishing the required bound for the cumulative parity on primes remains open. [Divisibility](papers/level23_oriented_theta.tex) · [Quaternion formulas](papers/level23_quaternion_prime_powers.tex) · [Small-prime orientations](papers/level23_prime_three_orientations.tex)

## How many large primes must carry the cofactor sum?

Take $Y=(\log(2x))^{5/2}$. Count primes that divide the large divisor $d$ to exponent one, exceed $Y$, have nonzero cubic trace, and have Pell order exceeding $p^{1/5}$. Write $T_j$ for the contribution to the original short-cofactor sum with exactly $j$ such primes. Hu’s seven-eighths estimate gives

$$
T_0=O_\varepsilon(x^{-1/40+\varepsilon}),\qquad
T(x)=2\sum_{j\ge2,\ j\text{ even}} T_j+O_\varepsilon(x^{-1/40+\varepsilon}).
$$

The bound permits arbitrarily large prime squares. Using the verified Dirichlet zero theorem, a different reweighting forces at least $\lfloor\sqrt{\log(2x)}\rfloor$ distinct irreducible primes above $\log(2x)$. The positive and negative terms that survive each have total magnitude $x^{1/2+o(1)}$, even after the inner sum at each divisor is performed. A fixed-ratio variant requires both splitting types. [Prime-factor proof](papers/level23_rough_prime_factors.tex) · [Two-class window](papers/level23_two_class_windows.tex) · [Hu’s theorem](https://hexagonmath.org/2610.00216v2)

The norm-one unit $(25+3\sqrt{69})/2$ gives the cubic splitting test in both the split and nonsplit rational tori. Orders through $n^{1/4}$ cost $O(\sqrt n)$ in the relevant log-weighted prime sum. The elliptic construction also gives a Zariski-dense line in six factors with the original common denominator and bad-prime density $5/12$. Tang’s inequality gives its leading density. The error in a dyadic index comparison remains open. [Pell-order analysis](papers/level23_pell_ranks.tex) · [Elliptic line](papers/level23_dense_leaf.tex)

## Signed smoothing of the original short-cofactor sum

Let $U=\log x$. For the compact short-cofactor sum and the combined companion sum, a nonnegative Bessel kernel of variance asymptotic to $2ar^2U$ gives signed averages of size $O(e^{-cU})$. The proof uses the height-4,096 certificate. With $r=1$, it applies to every fixed $a\ge[4(\cos(1/2)\cosh(4096)-1)]^{-1}$. A one-sided subexponential bound for an unbounded sequence of inverse scales would prove RH. [Cofactor theorem](papers/level23_bessel_positive_kernel.tex)

A separate Bessel-weighted sum over prime powers and its first derivative both agree with the first zero pair’s sinusoid to within $1.752\times10^{-277}$ for $1500\le U\le e^{4095}$. The variable $U$ measures the position of the prime window. The established zero-verification height is 4,096. A mean over a prescribed finite grid detects every possible displacement at unbounded centers even when the supremum of the real parts is unattained. [Prime-window theorem](papers/level23_bessel_prime_windows.tex) · [Arb verification](scripts/check_level23_bessel_window.py)

## Positive excursions and the cubic twist

For the centered marked sum $J$ defined in the previous note, take the positive part of $J(x)/\sqrt x$ and average it on the log scale with Gaussian variance $2a\log x$. For every fixed $a>0$ its exponential growth rate at **every** large center is $w+a w^2$, where $w$ is the supremum of the real parts of the cubic zeros minus one half. The same holds for the negative part. Thus any single unbounded sequence of centers with a subexponential upper bound for either sign would prove RH. This includes the case where no zero attains the supremum. [Proof](papers/level23_positive_heat.tex)

At $a=3\times10^{-8}$ and $x=10^7$, the positive-part average is below $4.78\times10^{-519}$. Interval arithmetic proves $J(x)<0$ for every real $x$ from 9,500,000 to 10,500,000 and bounds both infinite Gaussian tails. This supplies one center. [Verifier](scripts/check_level23_positive_heat.py)

A separate arithmetic construction uses the curves $y^2=x^3+1$ and $y^2=x^3+a^2$ for $a=(27+3\sqrt{69})/2$. Their geometric homomorphisms realize the cubic representation over a totally real base. Their formal Taylor coefficients give an explicit integer $d_{2n}/d_n^2$. An upper bound for its logarithm by $\tfrac{5}{12}\log\binom{2n}{n}+O_\varepsilon(n^{1/2+\varepsilon})$ would give RH for both the target and its quadratic twist by $\chi_{-3}$, using the Dirichlet inputs. An eta-product phase calculation proves real nonvanishing of the twist and a zero-free rectangle through height $2/3$ for its completion. Thus either sign of the proposed bound suffices. The archimedean coefficient bounds and the finite prime exponents are proved. The bound for the common denominator remains open. [Local and global calculations](papers/level23_cubic_twist_jets.tex) · [Exact checker](scripts/check_level23_cubic_twist.py)

## Square-root estimates for completely split primes

Let $u(n)=6^{\omega(n)}$ on squarefree products of unramified primes represented by $u^2+uv+6v^2$, including $u(1)=1$, and set $u(n)=0$ otherwise. It counts ideals of squarefree norm coprime to 23 in the splitting field of $X^3-X-1$. The Dirichlet zero theorem and the degree-two mean-value estimate give $\sum_{n\le x}u(n)=\kappa x+O_\varepsilon(x^{1/2+\varepsilon})$. The same error holds after marking each prime factor with $\log p$ or $(\log p)^2$ and subtracting its explicit main term. [Proof and main terms](output/level23_marked_transfer.pdf)

For the positive mark $(1+0.01\cos(\log p))\log p$, the analogous one-sided bound is equivalent to RH for the cubic character. At $x=10^7$ the unmarked count is **1,286,959** and the perturbed count differs from its main term by between $-6.7280\sqrt x$ and $-6.7240\sqrt x$. The mean square of the perturbed error over frequencies $T\le t\le2T$ is $O_\varepsilon(x^{1+\varepsilon})$ for $T\ge x$. A bound of that order over $1\le t\le2$ for every $x$ would prove RH. [Coefficient checks](scripts/check_level23_marked_transfer.py) · [Arb calculation](scripts/check_level23_marked_residue.py)

A signed average already has square-root error around any fixed frequency with a smooth kernel whose Fourier transform is supported on $[-L,L]$, for $L=o(\log x)$. The ordinary signed average over $[1,2]$ would suffice for RH. It adds only $0.01(\sin(2\log p)-\sin(\log p))$ to the known weight $\log p$. A smooth density supported on $[1,2]$ can make this change decay faster than every inverse power of $\log p$ and still detect every off-line zero. [Signed criteria, Sections 6 and 7](papers/level23_marked_transfer.tex)

The splitting field’s functional equation removes the distant primes and cofactors together. For every fixed $N$, a smoothed version of the same criterion uses only primes between $x/(C_N\log(2x))^3$ and $x(C_N\log(2x))^3$, up to error $O_N(x^{-N})$. For the ordinary frequency interval its signed discrepancy gains a factor of $1/\log x$ at the exponent of the rightmost zero. A specific smooth weight saves more than every fixed inverse power of $\log x$ and still detects an off-line zero. An exact frequency projection also gives a family of estimates indexed by $\lambda\ge1$. Hu’s $7/8$ theorem gives the bound for every $\lambda\ge4$; estimates along any sequence decreasing to 1 would settle cubic RH. [Scale removal and frequency projections, Sections 8 and 9](papers/level23_marked_transfer.tex)

The same logarithmic and faster-than-logarithmic savings hold with the original sharp cutoff in $x$. If an off-line zero attains the rightmost real part $\Theta$, the sharp interval excess has excursions of both signs of order $x^\Theta/\log x$. The height-4,096 certificate also proves a signed Gaussian bound for every $x$ at heat time $\eta\log x$ with $\eta\ge 2.984\times10^{-8}$. The same one-sided bound at heat time $\log x/\log(2+\log x)$ would suffice for RH. [Sharp count and heat bounds](output/level23_marked_transfer.pdf)

## Primitive parity on the principal form

For the discriminant $-23$ form $Q(u,v)=u^2+uv+6v^2$, give each primitive lattice point sign $(-1)^{\Omega(Q)}$, counting prime factors with multiplicity. Form $S(x)$ by giving weight $1/2$ to odd norms through $x$ and weight $1/4$ to norms congruent to 2 modulo 4 through $2x$. RH for the cubic character is equivalent to the single upper bound $S(m^2)\ll_\varepsilon m^{1+\varepsilon}$ for every positive integer $m$ and every $\varepsilon>0$. No abelian RH assumption is needed for the equivalence. A variant uses the principal norm form for each member of the family. [Proof and definition](output/level23_primitive_parity.pdf)

The count has excursions beyond both $+0.207\sqrt{x}$ and $-0.207\sqrt{x}$ arbitrarily far out. Through $10^7$ the total positive and negative magnitudes of its coefficients are 724,642 and 723,580. Separately, a comparison of theta series proves real nonvanishing of the completed function and an explicit zero-free rectangle for every imaginary quadratic field of class number three. [Exact count](scripts/check_level23_primitive_parity.py) · [Interval verifier](scripts/check_level23_parity_residue.py)

## The signed two-prime sum

For the trace $a_p$ of $X^3-X-1$, summing both prime variables with their signs gives $|B_M(x)|\ll x^w/\log M$, where $w$ is the supremum of the real parts of the nontrivial zeros of the level-23 character minus $1/2$. At $M=D(\log(2X))^k$ this saves a factor of order $\log\log X$. Even after summing the cofactor primes, the separate completely split and three-cycle contributions from the large prime each have excursions of both signs of size $X^{1/2-o(1)}$ along sequences. The signed estimate still allows $w>0$. [Double explicit formula (A) and class decomposition](papers/level23_two_prime.tex)

With RH for $\zeta$ and the quadratic Dirichlet character modulo 23 as inputs, it suffices to bound the excess count of pairs in which **both primes are represented by $u^2+uv+6v^2$**. The main term uses the actual cofactor primes represented by that form. A one-sided $O_\delta(X^\delta)$ bound for this centered count for every $\delta>0$ would prove RH for the cubic class character. [Positive counting criterion (I)](output/level23_two_prime.pdf)

For the smooth cofactor weights in (F), $k=5/2$ and $D=1$, interval arithmetic gives **$|B_M(x)|<5.963$** for every $64\le\log(2X)\le96$ and $X\le x\le X\log X$. At $M=32768$ the narrower smoothings give $B_M(e^{64.540})<-1.18$ and $B_M(e^{64.795})>1.13$. [Finite proof](output/level23_two_prime.pdf) · [Verifier](scripts/check_level23_two_prime.py)

## The signed companions in the compact window

Write $U(x)$ for the sum over $m\ge2$ in (C). At the original logarithmic cutoff, cofactors divisible by a prime square save a power of $\log x$ relative to the bound from the rightmost zeros. At cutoff $x^{7/8}$ their whole contribution is $O(x^{-1/160})$ using rational RH and Hu’s strip. Assuming RH for the target and rational RH, the even and odd squarefree cofactors each have positive and negative excursions at least of order $\log\log x$, while their sum stays bounded. [Arithmetic proof, (NS) and (P)](papers/level23_companion_packets.tex)

For $\varepsilon=1/2$ and cutoff constant $D=10^{17}$, both $|U(x)|$ and $|T(x;P(x))|$ are below **33.898** throughout $52\le\log x\le95$. The error bound covers every real center in the interval. For all $x\ge e^{52}$, both absolute values are below $33.690336+4.879\cdot10^{-22}x^w$, where $w$ is the supremum of the real parts of the nontrivial zeros of $A$, minus $1/2$. The bound $U(x)\le33.690336$ throughout this whole half-line is equivalent to RH for $A$. Using Liu’s stated strip gives **33.968** through $\log x=128$ with the same lower endpoint. [Proof and parameters](output/level23_companion_windows.pdf) · [Arb verifier](scripts/check_level23_companion_upper.py)

A test on just two primes also suffices. Restrict the cofactor prime to a smooth interval at $M=D(\log(2X))^{2+\varepsilon}$ and the second prime to the compact window for their product near $x$. A one-sided $O_\delta(X^\delta)$ bound, for every $\delta>0$ and all $X\le x\le X\log X$ with $M$ held fixed, would prove RH for this character. [Two-prime criterion (B)](papers/level23_companion_packets.tex)

## Cancellation across cofactors at discriminant −23

For the original compact short-cofactor sum $T(x;P)$, the cubic character gives a weighted relation between its value at $x$ and its values at $x/m$. Only $m$ up to a constant times $(\log x)^{2+\varepsilon}$ are needed. For the Gaussian binomial carry, adjoining explicit cofactors up to $O((\log X)^2)$ gives the limit **−0.061668279489764736…**, uniformly for $3\le j\le\sqrt{\log X}$. A hypothetical off-line zero would also disappear from this weighted sum. The remaining step in the compact relation is an upper bound for the signed contribution from $m\ge2$. [Compact relation (C) and Gaussian proof](papers/level23_signed_cofactors.tex) · [Interval calculation](scripts/check_level23_cofactors.py)

A second criterion uses the original Gaussian prime weights at one fixed width, for example $j=3$. A one-sided $O_\varepsilon(X^\varepsilon)$ bound for all prime subintervals of $[X,2X]$ and every $\varepsilon>0$ is equivalent to RH for this character. The supremum over subintervals matters. The proof gives the exact growth exponent for each sign. [Signed block theorem (S)](output/level23_signed_cofactors.pdf)

## An arithmetic test for a single off-line pair

For the discriminant −23 binomial index, a two-dimensional exponential-sum estimate extends the prime range from $n^{11/21}$ to $n^{5/9}$ at square-root precision. It uses Hu’s ordinary prime-sum estimate to restore the mean of the carry. The centered estimate is unconditional. [Index proof, Section 4](papers/level23_gaussian_index.tex) · [Hu, Theorem 1.2](https://hexagonmath.org/2610.00216v2)

Section 3 gives a second route using averages of the difference of index logarithms at $2n$ and $n$. For any fixed integer $j\ge3$, primes below $X^{1-2/j}$ and above $X^{1+2/j}$ contribute a vanishing error. The note gives sharper endpoints and proves that every open subinterval of exponents between them requires signed cancellation. Given rational RH, an upper bound for the signed sum in (L) for each $j$ in any unbounded sequence would prove RH for the level-23 character. The existing height certificate gives convergence for all $3\le j\le2896$ as $X$ tends to infinity. Liu’s stated strip extends that range through 3,351. [Proof and numerical inequalities](output/level23_gaussian_index.pdf) · [Verifier](scripts/check_level23_gaussian_index.py) · [Liu, Theorem 7.33](https://hexagonmath.org/2611.00741v1)

## Zeros above height 4,096

The cubic splitting law and the short-polynomial estimate of Baier, Kotyada and Sangale force the real Hardy function to take both signs, with absolute size at least a constant times $(\log\log T)^{1/4}$, somewhere in every interval $|t-T|\le T^{2/5+\varepsilon}$ for sufficiently large $T$. The threshold depends on $\varepsilon$ and has no numerical value in this argument. Rezvyakova’s density estimate allows a sparse set of exceptions off the critical line. The full high-zero theorem remains open. [Research note](papers/level23_high_ordinates.tex) · [Short-polynomial estimate, Corollary 6.6 and §9](https://arxiv.org/html/2611.32154v1) · [Density estimate, Lemma 2](https://doi.org/10.4213/im9664e)

The sector theorem in the same note, evaluated with the height-4,096 certificate, gives only real negative roots for every Jensen polynomial of the normalized completion through degree **16,777,216** at every derivative shift. With the earlier height of 2,048 the corresponding bounds were 4,194,304 using the classical strip and 7,523,293 using Liu’s stated strip. An unbounded sequence of degrees at shift zero would suffice for RH. [Sector-bound verification](scripts/check_level23_tail_sectors.py)

## Zeros through height 4,096 and the three-prime calculation

For the discriminant −23 cubic class character, the argument-principle count finds **9,188 zeros with positive ordinate at most 4,096**, counting multiplicity. There are 9,188 disjoint sign-change brackets on the critical line, so every zero in this range is simple and lies on the line. Including conjugates gives 18,376 zeros. The first 4,143 brackets match the earlier certificate through 2,048, which also reproduces Ng’s count of 1,736 through height 972.2. [Brackets through 4,096](output/level23_zeros_4096.json) · [Method](output/level23_cm_jets_and_zeros.pdf) · [Verifier](scripts/check_level23_zero_height.py) · [Ng’s earlier calculation](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=77)

At index 36 the determinant built from derivatives of orders 2, 36, and 72 on the three CM curves has valuations **0, 1, 0** at primes 41, 43, and 59. Using all entries in the Taylor substitution matrix of a class-dependent elliptic formal map, together with a quadratic binomial lattice, gives **3, 2, 0**. The note proves the resulting local index formula for every index away from eight explicit primes. The one-sided global size estimate remains open. [Formal-group calculation](scripts/check_level23_formal_jets.gp) · [Proof and theta comparisons](papers/level23_cm_jets_and_zeros.tex)

## The one-sided bound at discriminant −23

Let $N_p$ count the roots of $X^3-X-1$ modulo $p$, set $C_n=\binom{2n}{n}$, and define

$$
 I_n=\prod_{p\ne23}p^{(3-N_p)v_p(C_n)}, \qquad F(n)=\log I_n-2\log C_n .
$$

The open target is $F(n)\le C_\varepsilon n^{1/2+\varepsilon}$ for every $n$ and every $\varepsilon>0$. Given rational RH, this is equivalent to RH for the odd dihedral Hecke factor. [Index criterion and proof](papers/level23_jet_index.tex)

* For $p\le n^{11/21}$, the signed contribution to $F(n)$ is $O_\varepsilon(n^{1/2+\varepsilon})$. For $p\le n^{0.51}$ it is $O(n^{0.49})$. The classical part controls fluctuations of the binomial carry about its mean. The signed estimate also uses the ordinary prime-sum bound supplied by Hu’s Theorem 1.2. [Proof](papers/level23_index_bound.tex) · [Hu](https://hexagonmath.org/2610.00216v2)
* Two certified critical-line zeros and the Frobenius-square term give $\limsup F(n)/\sqrt n>2.29171613440$ and $\liminf F(n)/\sqrt n<-0.58080440362$. This result uses the prime number theorem in progressions and interval arithmetic. [Proof](output/level23_index_bound.pdf) · [Arb certificate](scripts/check_critical_zero.py)
* Every $1\le n\le10^7$ satisfies $F(n)<6.32\sqrt n$. The bound for this finite range uses exact integer comparisons and directed rounding for logarithms. [Certificate](scripts/check_level23_index_bound.cpp)

The new note also gives a formula for the cubic class character modulo 5, a Jacobi-sum realization, and a lower bound for each sign of the error in a comparison based on fixed auxiliary CM fields. Run `make level23-check` to reproduce the computational certificates and `make level23-pdfs` to rebuild the five notes. [Dependencies and verification record](VERIFICATION.md)

## Langlands–Tunnell preprint and Ramanujan–Petersson connection

The [third note](output/central_conjugation_descent.pdf), dated 30 November
2026, examines [Allahyar's preprint](https://github.com/sahibzada-allahyar/math/blob/1933d006559ec58fed13389b03536855779f7768/preprint/langlands-tunnell-grh/grh_langlands_tunnell_maass_forms.pdf)
and incorporates our trace-comparison discussion.

- **Conditional strengthening:** assuming ERH for all totally real and CM
  fields, integer Brauer induction makes every Artin L-function with central
  complex conjugation holomorphic and nonzero on `Re s > 1/2`, except for
  the expected pole at 1 from invariant vectors. No advance Artin-holomorphy
  or automorphy hypothesis is required there. Possible poles on the critical
  line remain; this does not prove the Artin holomorphy conjecture.
- **Our family is still excluded:** its complex conjugation is a
  transposition. Any finite representation retaining the odd irreducible
  target also retains this obstruction. Taking an adjoint, symmetric power,
  or Dirichlet twist cannot supply the preprint's centrality hypothesis.
- **Exact analytic target:** a specified Laguerre-weighted prime sum has
  subexponential ordinary `L²(I)` norm on one fixed interval of positive
  length if and only if the target L-function is zero-free to the right of
  the chosen boundary `1/2 <= theta < 1`. Higher prime powers contribute a holomorphic error
  in the Cayley disk. The required prime estimate is unproved.
- **Why RP and self-convolution do not finish it:** our local eigenvalues
  are already roots of unity. Squared-coefficient estimates leave
  off-diagonal prime correlations in the finite-interval norm. The
  uncentered Rankin–Selberg pole also produces an explicit exponential
  coefficient sequence, so its exact removal is essential.

The note includes a static audit of the preprint's partial Lean
formalization and two repairable printed algebraic prescriptions. We did
not rebuild the external Lean package. The Brauer deduction is recorded
without a priority claim. Source: [LaTeX](papers/central_conjugation_descent.tex).

## Transfer of the ERH mechanism and quasi-RH audit

The [second research note](output/erh_transfer.pdf) studies the actual
arithmetic determinant construction and attempts to transfer it to this family.
It adds the following fully stated reductions and identities:

- A direct Landau criterion: for $1/2\le\theta<1$, the exactly centered one-sided bound
  $R_\rho(y)\le C_\varepsilon y^{\theta-1+\varepsilon}$ implies
  zero-freeness for $\Re s>\theta$, provided it holds for every
  $\varepsilon>0$ and all sufficiently large $y$. No auxiliary twist, zero-density
  estimate, or advance exclusion of real zeros is needed for this direct target.
- An exact Rankin–Selberg finite-part formula at level 23 and its
  Fricke/Kronecker-limit simplification to a relative entropy identity.
- The permutation augmentation
  $\mathrm{End}(\rho)\oplus1=P_3\oplus P_2$, with character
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
$H(z)=y|f(z)|^2$, $`\kappa=\int H\,d\mu=3\log\alpha`$,
$`d\nu=H\,d\mu/\kappa`$, and $d\mu_0=d\mu/(8\pi)$. The resulting identity is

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
\rho=\mathrm{Ind}_{G_K}^{G_{\mathbb Q}}\chi,
\qquad F_D(s)=L(s,\mathrm{End}(\rho))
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

## Original bounded-support estimate

For the **complete centered Weil form** of $F_D$, including the conductor,
gamma, finite-prime, and signed endpoint-pole terms, the note proves

$$
Q_{D,L}(G)\geq\kappa\Vert G\Vert_2^2,\qquad\kappa>0.635,
\qquad 0\lt L\leq\frac{\log3}{2},\quad G\in C_c^\infty(-L,L),
$$

uniformly for the whole family above. The precise constant is certified by
exact rational intervals:

$$
0.6352426850078<\kappa<0.6352426850079.
$$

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
| Target-preserving self-fold | $\mathrm{End}(\rho)=1\oplus\epsilon_K\oplus\rho$ for order three. Ordinary self-convolution need not preserve a general anticyclotomic target. |
| Ramified complete positivity | The exact local coefficient is an inertia average of squared traces. Invariants are taken after forming $\mathrm{End}(\rho)$. |
| Actual finite theta insertion | Retaining the three class labels realizes the $S_3$ action in an integral theta block away from $3$; an unfolded Rankin–Selberg period contains $F_{23}$. This does not give the required growing determinant estimate. |
| Exact eta convolution | With $\phi(t)=e^{t/4}\eta(ie^t)$, its transform is $\Lambda(1/2+2iz,\chi_{12})$. The target transform is that of $\phi(t-a)\phi(t+a)$ at $a=\frac12\log23$. |
| Failure of general closure | Even the same eta kernel gives nonreal zeros at $a=\frac12\log(19/5)$, using $\eta(5\tau)\eta(19\tau)$ and Booker–Thorne. This form is not a Hecke eigenform; it is not a counterexample to automorphic GRH. |
| Multiplicity ceiling | For any pointwise nonnegative finite-group character, the multiplicity of an irreducible target of degree $d$ is at most $d$ times the trivial multiplicity. In the $S_3$ setting the target-to-pole ratio cannot exceed two. |
| CM comparison obstruction | The difference between the folded Weil form and that of $\zeta_K^2$ takes both signs, even after both pole moments vanish. |
| Global base obstruction | The form before restoring the pole term has a negative even direction at large support. Under RH, the odd Schur estimate must approach its threshold exponentially closely. |

The eta route also identifies an exact **unproved** target: total nonnegativity
of all Toeplitz minors formed from factorially normalized even kernel moments.
Positive moment Hankel matrices, which follow immediately from a positive
kernel, do not imply those Toeplitz inequalities.

## Original note and supporting files

- [Complete research note (PDF)](output/dihedral_folding.pdf)
- [Main LaTeX source](papers/dihedral_folding.tex)
- [Bounded-support theorem and proof](papers/sections/support.tex)
- [Eta convolution and counterexamples](papers/sections/eta_convolution.tex)
- [Global positivity obstructions](papers/sections/global_obstructions.tex)
- [Exact constant and discriminant certificate](scripts/s3_support_certificate.py)
- [Finite algebraic checks](scripts/check_finite_identities.py)
- [Verification record](VERIFICATION.md)

## Reproduce

The [verification record](VERIFICATION.md) lists the checks and dependencies for each paper. For the December cubic papers, install Python 3.10 or later, Make, `uv`, PARI/GP with its number-field data, and the LaTeX tools below. Run the following from the repository root.

```sh
make cubic-centered-check level108-check
make two-cubic-zero-check
make cubic-centered-pdfs level108-pdfs
```

The first line checks the finite arithmetic and the conductor-108 zeros through height 512. It reads the published height-8,192 certificate for the strip calculation. The second line regenerates that certificate for both conductors and compares it byte for byte.

The original folding certificates need only Python 3 and its standard library.

```sh
make check
```

To rebuild the PDF, install a standard LaTeX distribution with `latexmk`,
`pdflatex`, `amsmath`, `amsthm`, `mathtools`, `lmodern`, `microtype`, and
`hyperref`, then run:

```sh
make pdf
```

The second note is built with `make transfer-pdf`, and the third with
`make descent-pdf`. The optional
`make entropy-check` uses `uv` to supply NumPy and mpmath, checks the floating-point tolerance and writes to `build/`.

Alternatively, with Tectonic and its bundle available:

```sh
make pdf PDF_ENGINE=tectonic
```

Intermediate TeX output goes in the ignored `build/` directory; the PDF is
copied to `output/dihedral_folding.pdf`.

## Remaining targets

The original Weil-form route requires $Q_{D,L}(G)\geq0$ for **all** $L>0$.
The addendum supplies another sufficient route: a one-sided decay bound for
either of the exactly centered remainders $R_\rho$ and $R_F$, defined in the
[analytic endpoint section](papers/transfer_sections/landau.tex).
The implication from such a bound is proved; the bound itself remains open.

### A concrete weaker target

The [quasi-RH audit](papers/transfer_sections/quasi_rh.tex) shows that an
unspecified fixed zero-free half-plane is already covered by broader results.
An unproved target that would improve the strongest claim located in the
29 November 2026 audit is

$$
R_\rho(y)\le C_\varepsilon y^{-0.13+\varepsilon}
\quad\text{or the analogous bound for }R_F,
\qquad\text{for every }\varepsilon>0
$$

for all sufficiently large $y$. Either bound implies zero-freeness for
$\Re s>0.87$. The corresponding exponent for full RH is $-1/2+\varepsilon$.

In the addendum's determinant criterion, a chain of length $m\ge y^\delta$
and normalized errors at most $y^{\kappa+o(1)}$ give net saving
$\delta-\kappa$, hence boundary $\theta=1-\delta+\kappa$ when
$0<\delta-\kappa\le1/2$. Improving the strongest located boundary requires
net saving greater than approximately $0.126667362554095$.
An uncontrolled fixed positive error in the leading term survives division
by the chain length and prevents this criterion from yielding any fixed saving.

### Arithmetic comparison still required

The [finite arithmetic analysis](papers/transfer_sections/arithmetic.tex)
identifies three missing ingredients: class-sensitive jet divisibility,
an arithmetic metric agreeing with the analytic finite part, and a lower
covolume estimate with a power-saving error.

The absence of an auxiliary twist in the direct Landau criterion does not
remove twists from the proposed arithmetic construction. At good primes,
the latter naturally produces weights
$\mathrm{tr}(P(\mathrm{Frob}_p^r))(1-\eta(p)^r)$, corresponding to
$L(s,P)/L(s,P\otimes\eta)$. Applying that construction therefore still needs
twist separation or denominator control, together with ramified corrections
and exact centering. None of these transfer estimates is asserted as proved.

A successful eta approach must use the level-23 Hecke eigenform structure.
The original level-95 counterexample and the addendum's
[unbounded sequence of shifted-eta counterexamples](papers/transfer_sections/alternative_kernel.tex)
exclude closure arguments based only on positivity or large separation.

The classical identities and explicit reductions here are not claimed as
original discoveries. The purpose is to preserve a fully normalized attempt,
proved bounds, and the precise places where attractive shortcuts fail.

[November trace comparisons, polarized periods and Gaussian-model proof notes](research/november/). Each draft states its consistency inputs and the unresolved arithmetic comparisons.

## Research cited in October 2026

The [July folding manuscript](research/2026-07/rankin-selberg-folding/) gives the tempered archimedean kernels and restricted base-form argument. The [October trace note](research/2026-10/positive-trace/) reduces a zero-free region for a finite family of cusp forms to a continuation hypothesis and includes an exact Hecke-trace check.
