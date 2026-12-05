PY ?= python3
.PHONY: all test results tables bom drawings 3d pdf xlsx install clean
all: ; $(PY) model/chuveiro_cli.py all && $(PY) model/viz3d.py && $(MAKE) pdf
test: ; $(PY) -m pytest -q
results: ; $(PY) model/chuveiro_cli.py results
tables: ; $(PY) model/chuveiro_cli.py tables
bom: ; $(PY) model/chuveiro_cli.py bom
drawings: ; $(PY) model/chuveiro_cli.py drawings
3d: ; $(PY) model/viz3d.py
pdf: xlsx
	$(PY) model/build_pranchas.py
	$(PY) model/build_memoria.py
xlsx: ; $(PY) model/build_bom_xlsx.py
install: ; $(PY) -m pip install -e .
clean: ; find . -name __pycache__ -prune -exec rm -rf {} + ; rm -rf .pytest_cache model/.pytest_cache *.egg-info model/*.egg-info
