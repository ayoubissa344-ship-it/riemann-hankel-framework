PY ?= python
.PHONY: test all figures tables paper verify lean clean zip
test:
	$(PY) tests/run_tests.py
all:
	$(PY) scripts/reproduce.py all
	$(PY) scripts/make_figures.py
	$(PY) scripts/make_tables.py
	cd results && sha256sum *.json legacy/*.json > SHA256SUMS
figures:
	$(PY) scripts/make_figures.py
tables:
	$(PY) scripts/make_tables.py
paper: figures
	cd paper && latexmk -pdf -interaction=nonstopmode main.tex
verify:
	$(PY) scripts/verify_results.py
lean:
	cd lean && lake update && lake build
clean:
	rm -f paper/*.aux paper/*.log paper/*.out paper/*.toc paper/*.fls paper/*.fdb_latexmk
