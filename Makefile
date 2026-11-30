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
	python3 scripts/eta23_entropy_check.py --output output/eta23_entropy_check.json

clean:
	cd papers && latexmk -C -outdir=../build dihedral_folding.tex
	cd papers && latexmk -C -outdir=../build erh_transfer.tex
	cd papers && latexmk -C -outdir=../build central_conjugation_descent.tex
