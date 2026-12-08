.PHONY: check pdf transfer-pdf descent-pdf entropy-check clean
PDF_ENGINE ?= latexmk

check:
	python3 scripts/s3_support_certificate.py
	python3 scripts/check_finite_identities.py

pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs dihedral_folding.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build dihedral_folding.tex
endif
	cp build/dihedral_folding.pdf output/dihedral_folding.pdf

transfer-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs erh_transfer.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build erh_transfer.tex
endif
	cp build/erh_transfer.pdf output/erh_transfer.pdf

descent-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs central_conjugation_descent.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build central_conjugation_descent.tex
endif
	cp build/central_conjugation_descent.pdf output/central_conjugation_descent.pdf

# Optional floating-point normalization check; needs numpy and mpmath.
entropy-check:
	uv run --with numpy --with mpmath scripts/eta23_entropy_check.py --output build/eta23_entropy_check.json --check

clean:
	cd papers && latexmk -C -outdir=../build dihedral_folding.tex
	cd papers && latexmk -C -outdir=../build erh_transfer.tex
	cd papers && latexmk -C -outdir=../build central_conjugation_descent.tex

LEVEL23_NOTES := dihedral_rh level23_prime_bound level23_transfer level23_jet_index level23_index_bound
.PHONY: level23-pdfs level23-check

level23-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(LEVEL23_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(LEVEL23_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(LEVEL23_NOTES))) output/

level23-check:
	mkdir -p build
	python3 scripts/check_level23_jet_index.py
	uv run scripts/verify_support.py
	uv run scripts/check_level23_floor.py
	uv run scripts/check_critical_zero.py
	$(CXX) -O2 -std=c++17 scripts/check_level23_index_bound.cpp -lmpfr -lgmp -o build/check_level23_index_bound
	build/check_level23_index_bound

.PHONY: cm-jets-pdf cm-jets-check zero-height-check

cm-jets-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs level23_cm_jets_and_zeros.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build level23_cm_jets_and_zeros.tex
endif
	cp build/level23_cm_jets_and_zeros.pdf output/

cm-jets-check:
	python3 scripts/check_level23_cm_theta.py
	uv run scripts/check_level23_cm_sigma.py
	gp -fq scripts/check_level23_formal_jets.gp

zero-height-check:
	mkdir -p build
	uv run scripts/check_level23_zero_height.py --height 2048 --grid 64 --json build/level23_zeros_2048.json
	cmp build/level23_zeros_2048.json output/level23_zeros_2048.json

.PHONY: high-ordinate-pdf high-ordinate-check

high-ordinate-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs level23_high_ordinates.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build level23_high_ordinates.tex
endif
	cp build/level23_high_ordinates.pdf output/

high-ordinate-check:
	uv run scripts/check_level23_tail_sectors.py

.PHONY: gaussian-index-pdf gaussian-index-check

gaussian-index-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs level23_gaussian_index.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build level23_gaussian_index.tex
endif
	cp build/level23_gaussian_index.pdf output/

gaussian-index-check:
	uv run scripts/check_level23_gaussian_index.py

SIGNED_NOTES := level23_signed_cofactors level23_heat_density
.PHONY: signed-cofactor-pdfs signed-cofactor-check

signed-cofactor-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(SIGNED_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(SIGNED_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(SIGNED_NOTES))) output/

signed-cofactor-check:
	uv run scripts/check_level23_cofactors.py

COMPANION_NOTES := level23_companion_packets level23_companion_windows
.PHONY: companion-pdfs companion-check

companion-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(COMPANION_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(COMPANION_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(COMPANION_NOTES))) output/

companion-check:
	uv run scripts/check_level23_companion_upper.py

.PHONY: two-prime-pdf two-prime-check

two-prime-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs level23_two_prime.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build level23_two_prime.tex
endif
	cp build/level23_two_prime.pdf output/

two-prime-check:
	uv run scripts/check_level23_two_prime.py

.PHONY: primitive-parity-pdf primitive-parity-check

primitive-parity-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs level23_primitive_parity.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build level23_primitive_parity.tex
endif
	cp build/level23_primitive_parity.pdf output/

primitive-parity-check:
	python3 scripts/check_level23_primitive_parity.py --lower 10000 --limit 10000000
	uv run scripts/check_level23_parity_residue.py

.PHONY: marked-transfer-pdf marked-transfer-check zero-height-4096-check

marked-transfer-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs level23_marked_transfer.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build level23_marked_transfer.tex
endif
	cp build/level23_marked_transfer.pdf output/

marked-transfer-check:
	python3 scripts/check_level23_marked_transfer.py
	uv run scripts/check_level23_marked_residue.py

zero-height-4096-check:
	mkdir -p build
	uv run scripts/check_level23_zero_height.py --height 4096 --grid 64 --json build/level23_zeros_4096.json
	cmp build/level23_zeros_4096.json output/level23_zeros_4096.json

POSITIVE_NOTES := level23_positive_heat level23_cubic_twist_jets
.PHONY: positive-heat-pdfs positive-heat-check cubic-twist-check

positive-heat-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(POSITIVE_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(POSITIVE_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(POSITIVE_NOTES))) output/

positive-heat-check:
	uv run scripts/check_level23_positive_heat.py

cubic-twist-check:
	python3 scripts/check_level23_cubic_twist.py
	uv run scripts/check_level23_twist_center.py

BESSEL_NOTES := level23_bessel_positive_kernel level23_bessel_prime_windows
.PHONY: bessel-window-pdfs bessel-window-check

bessel-window-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(BESSEL_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(BESSEL_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(BESSEL_NOTES))) output/

bessel-window-check:
	uv run scripts/check_level23_bessel_window.py

ROUGH_NOTES := level23_rough_prime_factors level23_two_class_windows level23_pell_ranks level23_partial_parity level23_dense_leaf
.PHONY: rough-prime-pdfs rough-prime-check

rough-prime-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(ROUGH_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(ROUGH_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(ROUGH_NOTES))) output/

rough-prime-check:
	python3 scripts/check_level23_rough_prime_factors.py
	python3 scripts/check_level23_partial_parity.py
	python3 scripts/check_level23_pell_ranks.py

THETA_NOTES := level23_weil_intervals level23_harmonic_prime_trace level23_mod_four level23_oriented_theta level23_class_seesaw level23_frobenius_graphs level23_squarefree_quaternion level23_quaternion_prime_powers level23_prime_three_orientations
.PHONY: theta-determinant-pdfs theta-determinant-check

theta-determinant-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(THETA_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(THETA_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(THETA_NOTES))) output/

theta-determinant-check:
	python3 scripts/check_level23_harmonic_prime_trace.py
	python3 scripts/check_level23_mod_four.py
	python3 scripts/check_level23_class_seesaw.py
	python3 scripts/check_level23_oriented_theta.py
	python3 scripts/check_level23_squarefree_quaternion.py
	python3 scripts/check_level23_quaternion_prime_powers.py
	python3 scripts/check_level23_prime_three_orientations.py
	uv run scripts/check_level23_weil_intervals.py --limit 100000000

PACKET_NOTES := dihedral_cm_eigenpacket level23_two_cm_angles level23_balanced_prime_rectangles level23_sparse_prime_race
.PHONY: dihedral-packet-pdfs dihedral-packet-check

dihedral-packet-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(PACKET_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(PACKET_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(PACKET_NOTES))) output/

dihedral-packet-check:
	python3 scripts/check_dihedral_cm_eigenpacket.py
	python3 scripts/check_level23_two_cm_angles.py
	python3 scripts/check_level23_balanced_prime_rectangles.py

.PHONY: level23-prime-race-check
level23-prime-race-check:
	uv run scripts/check_level23_centered_primes.py --limit 100000000
	uv run scripts/check_level23_sparse_prime_race.py --limit 100000000


PRIME_SIGN_NOTES := level23_weighted_prime_sign level23_cubic_factorials level23_eta_prime_race
.PHONY: prime-sign-pdfs prime-sign-check
prime-sign-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(PRIME_SIGN_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(PRIME_SIGN_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(PRIME_SIGN_NOTES))) output/

prime-sign-check:
	uv run scripts/check_level23_weighted_race.py
	python3 scripts/check_level23_cubic_factorials.py

COMPACT_PAIR_NOTES := level23_threefold_prime_window level23_compact_pair_sign level23_cumulative_prime_pairs level23_moving_prime_prefix
.PHONY: compact-pair-pdfs compact-pair-check
compact-pair-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(COMPACT_PAIR_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(COMPACT_PAIR_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(COMPACT_PAIR_NOTES))) output/

compact-pair-check:
	uv run scripts/check_level23_threefold_prime_window.py
	uv run scripts/check_level23_compact_pair.py
	uv run scripts/check_level23_semiprime_counts.py

ETA_PRIME_RESEARCH := level23_integer_prime_sign level23_additive_norm_counts level23_eta_spectral_range level23_eta_convolution level23_fixed_smooth_norms
.PHONY: eta-prime-research-pdfs eta-prime-research-check
eta-prime-research-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(ETA_PRIME_RESEARCH); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(ETA_PRIME_RESEARCH))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(ETA_PRIME_RESEARCH))) output/

eta-prime-research-check:
	uv run scripts/check_level23_eta_prime_sign.py
	uv run scripts/check_level23_eta_prime_sign.py --omega-only
	uv run scripts/check_level23_smooth_norms.py
	uv run scripts/check_level23_fixed_smooth_counts.py
	uv run scripts/check_level23_fixed_smooth_spectrum.py
	uv run scripts/check_level23_eta_power_bridge.py
	uv run scripts/check_level23_eta_spectral_range.py
	uv run scripts/check_level23_midpoint_mark.py
	uv run scripts/check_level23_eta_convolution.py

SPARSE_CUBIC_NOTES := level23_fixed_smooth_intervals level23_sparse_eta_samples level23_fixed_bessel_prime level23_heat_zeros level23_transfer_orders

.PHONY: sparse-cubic-pdfs sparse-cubic-check
sparse-cubic-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(SPARSE_CUBIC_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(SPARSE_CUBIC_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(SPARSE_CUBIC_NOTES))) output/

sparse-cubic-check:
	uv run scripts/check_level23_six_prime_product.py
	uv run scripts/check_level23_fixed_smooth_counts.py
	uv run scripts/check_level23_sparse_samples.py
	uv run scripts/check_level23_midpoint_mark.py
	uv run scripts/check_level23_fixed_smooth_spectrum.py
	uv run scripts/check_level23_fixed_bessel_prime.py
	uv run scripts/check_level23_bessel_initial.py

CUBIC_WITNESS_NOTES := level23_finite_prime_witness level23_cubic_unit_orders class_three_prime_signs level23_heat_repulsion
CUBIC_WORKERS ?= 2
.PHONY: cubic-witness-pdfs cubic-witness-check
cubic-witness-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(CUBIC_WITNESS_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(CUBIC_WITNESS_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(CUBIC_WITNESS_NOTES))) output/

cubic-witness-check:
	mkdir -p build
	python3 scripts/check_level23_cubic_unit_orders.py
	uv run scripts/check_level23_heat_repulsion.py
	uv run scripts/check_class_three_zero_height.py --workers $(CUBIC_WORKERS) --json build/class_three_zeros.json
	cmp build/class_three_zeros.json output/class_three_zeros.json
	uv run scripts/check_class_three_prime_signs.py --workers $(CUBIC_WORKERS)

CUBIC_LOCAL_NOTES := level23_derivative_caps level23_hermite_biehler level23_positive_average level23_sparse_curvature level23_sparse_geometric_mesh
.PHONY: cubic-local-pdfs cubic-local-check
cubic-local-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(CUBIC_LOCAL_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(CUBIC_LOCAL_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(CUBIC_LOCAL_NOTES))) output/

cubic-local-check:
	uv run scripts/check_level23_derivative_caps.py
	uv run scripts/check_level23_hermite_biehler.py
	uv run scripts/check_level23_positive_average.py
	uv run scripts/check_level23_sparse_curvature.py

CUBIC_ARITHMETIC_NOTES := level23_collision_densities level23_inert_quartic level23_curvature_range level23_kummer_information level23_fricke_deconvolution
.PHONY: cubic-arithmetic-pdfs cubic-arithmetic-check
cubic-arithmetic-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(CUBIC_ARITHMETIC_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(CUBIC_ARITHMETIC_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(CUBIC_ARITHMETIC_NOTES))) output/

cubic-arithmetic-check:
	python3 scripts/check_level23_collision_densities.py
	python3 scripts/check_level23_inert_quartic.py
	uv run scripts/check_level23_curvature_range.py
	python3 scripts/check_level23_kummer_information.py
	uv run scripts/check_level23_fricke_deconvolution.py

.PHONY: ring-class-counts-pdf ring-class-counts-check
ring-class-counts-pdf:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	cd papers && tectonic --outdir ../build --keep-logs level23_ring_class_counts.tex
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build level23_ring_class_counts.tex
endif
	cp build/level23_ring_class_counts.pdf output/

ring-class-counts-check:
	python3 scripts/check_level23_ring_class.py
	uv run scripts/check_level23_conductor_constants.py
	uv run scripts/check_level23_conductor_sums.py

SQUARE_COFACTOR_NOTES := level23_norm_square_cutoff level23_prime_square_cofactors
.PHONY: square-cofactor-pdfs square-cofactor-check
square-cofactor-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(SQUARE_COFACTOR_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(SQUARE_COFACTOR_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(SQUARE_COFACTOR_NOTES))) output/

square-cofactor-check:
	python3 scripts/check_level23_norm_square_cutoff.py
	uv run scripts/check_level23_ideal_cutoff_profile.py
	uv run scripts/check_level23_prime_square_cofactors.py

COFACTOR_MOMENT_NOTES := level23_torsion_cofactor_moments level23_moving_residual_layers level23_hard_square_tail level23_quadratic_observers
.PHONY: cofactor-moment-pdfs cofactor-moment-check
cofactor-moment-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(COFACTOR_MOMENT_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(COFACTOR_MOMENT_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(COFACTOR_MOMENT_NOTES))) output/

cofactor-moment-check:
	uv run scripts/check_level23_torsion_cofactor_moments.py
	python3 scripts/check_level23_residual_layers.py
	python3 scripts/check_level23_hard_square_tail.py
	uv run scripts/check_level23_prime_product.py

PRIME_PRODUCT_NOTES := level23_prime_product_crossings level23_prime_product_heat class_three_prime_products level23_one_long_prime
.PHONY: prime-product-pdfs prime-product-check
prime-product-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(PRIME_PRODUCT_NOTES); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(PRIME_PRODUCT_NOTES))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(PRIME_PRODUCT_NOTES))) output/

prime-product-check:
	uv run scripts/check_level23_principal_crossings.py
	uv run scripts/check_class_three_prime_products.py
	uv run scripts/check_level23_one_long_prime.py

LOCAL_CUBIC_PAPERS := local_cubic_prime_deficits level23_circle_phase_tests level23_torsion_cofactor_moments
.PHONY: local-cubic-pdfs local-cubic-check
local-cubic-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(LOCAL_CUBIC_PAPERS); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(LOCAL_CUBIC_PAPERS))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(LOCAL_CUBIC_PAPERS))) output/

local-cubic-check:
	uv run scripts/check_level23_local_deficit.py
	uv run scripts/check_pure_cubic_local_deficit.py
	uv run scripts/check_level23_fricke_derivative.py
	uv run scripts/check_level23_torsion_cofactor_moments.py

LEVEL108_PAPERS := level108_even_prime_products level108_semiprime_windows level108_far_cofactor_blocks level108_strip_defect level108_cofactor_sign_classes level108_masullo_trace level108_gamma_cofactor_window level108_cofactor_energy level108_short_weil_form level108_signed_cofactor_range level108_prime_cofactors level108_positive_cofactor_average level108_fixed_prime_windows level108_hilbert_class_reduction level108_eta_aspect
.PHONY: level108-pdfs level108-check
level108-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(LEVEL108_PAPERS); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(LEVEL108_PAPERS))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(LEVEL108_PAPERS))) output/

level108-check:
	mkdir -p build
	python3 scripts/verify_level108_cofactors.py
	python3 scripts/verify_level108_riesz.py
	uv run scripts/verify_level108_short_weil.py
	uv run scripts/verify_level108_strip_defect.py
	uv run scripts/verify_level108.py --json build/level108_zeros.json
	cmp build/level108_zeros.json output/level108_zeros.json
	uv run scripts/verify_level108_cm.py

CUBIC_DESCENT_PAPERS := cubic_laguerre_tests cubic_shell_cofactors level23_principal_cofactor_masks level23_one_long_prime
.PHONY: cubic-descent-pdfs cubic-descent-check
cubic-descent-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(CUBIC_DESCENT_PAPERS); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(CUBIC_DESCENT_PAPERS))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(CUBIC_DESCENT_PAPERS))) output/

cubic-descent-check:
	uv run scripts/check_cubic_laguerre_orders.py
	uv run scripts/check_cubic_shell_cofactors.py
	uv run scripts/check_level23_principal_cofactor_masks.py
	uv run scripts/check_level23_one_long_prime.py

.PHONY: two-cubic-zero-check
two-cubic-zero-check:
	mkdir -p build
	uv run scripts/check_two_cubic_zero_height.py --height 8192 --grid 64 --json build/two_cubic_zeros_8192.json
	cmp build/two_cubic_zeros_8192.json output/two_cubic_zeros_8192.json
	python3 scripts/check_zero_overlaps.py

CUBIC_WINDOW_PAPERS := cubic_trace_windows cubic_deficit_center_counts level23_unit_cofactor_inversion cubic_laguerre_density
.PHONY: cubic-window-pdfs cubic-window-check
cubic-window-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(CUBIC_WINDOW_PAPERS); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(CUBIC_WINDOW_PAPERS))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(CUBIC_WINDOW_PAPERS))) output/

cubic-window-check:
	mkdir -p build
	uv run scripts/check_cubic_trace_windows.py
	python3 scripts/check_level23_unit_cofactor_inversion.py
	$(CXX) -O3 -std=c++20 scripts/check_cubic_deficit_centers.cpp -lmpfr -lgmp -o build/check_cubic_deficit_centers
	build/check_cubic_deficit_centers 4 10000000000
	build/check_cubic_deficit_centers 5 10000000000

MASULLO_PAPERS := cubic_masullo_shells cubic_local_trace_rigidity cubic_masullo_positive_defect cubic_prime_covariance
.PHONY: masullo-pdfs masullo-check
masullo-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(MASULLO_PAPERS); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(MASULLO_PAPERS))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(MASULLO_PAPERS))) output/

masullo-check:
	uv run scripts/check_cubic_masullo_shells.py
	python3 scripts/check_cubic_masullo_trace.py
	uv run scripts/check_cubic_prime_covariance.py

CUBIC_CENTERED_PAPERS := cubic_centered_prime_pairs cubic_semiprime_companions cubic_regularized_cap cubic_log_cap cubic_many_factor_companions cubic_repeated_prime_companions cubic_positive_divisor_counts cubic_balanced_prime_packets cubic_heavy_prime_masks cubic_sparse_translated_pairs
.PHONY: cubic-centered-pdfs cubic-centered-check
cubic-centered-pdfs:
	mkdir -p build output
ifeq ($(PDF_ENGINE),tectonic)
	set -e; cd papers; for note in $(CUBIC_CENTERED_PAPERS); do tectonic --outdir ../build --keep-logs "$$note.tex"; done
else
	cd papers && latexmk -pdf -pdflatex='pdflatex -no-shell-escape %O %S' -interaction=nonstopmode -halt-on-error -outdir=../build $(addsuffix .tex,$(CUBIC_CENTERED_PAPERS))
endif
	cp $(addprefix build/,$(addsuffix .pdf,$(CUBIC_CENTERED_PAPERS))) output/

cubic-centered-check:
	uv run scripts/check_cubic_centered_pairs.py
	uv run scripts/check_cubic_semiprime_companions.py
	python3 scripts/check_cubic_heavy_prime_masks.py
	python3 scripts/check_cubic_window_identities.py
