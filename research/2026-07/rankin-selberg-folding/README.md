# Completely positive Archimedean folding

The October discussion “Cuspidal GL2 Enlargement” identified this July 2026 manuscript. Both TeX entries in the source library displayed the same complete text. The [source](completely_positive_folding_rankin_selberg.tex) has SHA-256 `c28a5aed27e6c527fee617ea887e7abc5af4900052d9a869a4c82038a99fb4ac`. The [16-page PDF](completely_positive_folding_rankin_selberg.pdf) was rebuilt from that text.

The draft proves the local folding identities under temperedness and gives the scalar base-form argument under the stated global hypotheses. Its final sections identify the extensions left open. The [October positive-trace argument](../../2026-10/positive-trace/) addresses a separate zero-detection question.

Build with `latexmk -pdf completely_positive_folding_rankin_selberg.tex`. Run `python3 check_poisson_folding.py` to compare the explicit complex-place sum with an independent quadrature of the Poisson integral on 15 sample cases. This finite check was written during recovery.
