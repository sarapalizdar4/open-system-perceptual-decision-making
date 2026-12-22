set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python distinguish.py
python analyze.py
python quality.py
python figures.py
python report.py
