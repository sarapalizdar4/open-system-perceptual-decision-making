PYTHON ?= python
export OPENBLAS_NUM_THREADS := 1
export MKL_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
export PYTHONDONTWRITEBYTECODE := 1
.PHONY: check replay full
check:
	$(PYTHON) scripts/verify_archive.py
	$(PYTHON) -m unittest discover -s tests -p 'test_*.py' -v

replay: check
	$(PYTHON) scripts/replay.py

full: check
	$(PYTHON) scripts/replay.py --full
