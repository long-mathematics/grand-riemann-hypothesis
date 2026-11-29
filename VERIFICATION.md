# Verification record

Date: 29 November 2026.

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

## PDF

The delivered PDF has 18 pages. It was compiled with pdfLaTeX/latexmk with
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
