.PHONY: check pdf clean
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

clean:
	cd papers && latexmk -C -outdir=../build dihedral_folding.tex
