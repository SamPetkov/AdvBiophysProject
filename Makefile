.PHONY: audit paper clean

audit:
	python analysis/nap_binding_checked/run_part6_audit.py
	python analysis/nap_binding_checked/check_newer_modules.py

paper:
	cd paper && latexmk -pdf -interaction=nonstopmode main.tex

clean:
	cd paper && latexmk -C || true
