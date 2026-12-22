# The single-pulse fit and double-pulse order effects

Open Kiani_Tradeoff.pdf for the visual summary. Read methods.md for the model, scientific interpretation, units, sampling assumptions, comparison rules and limitations. The complete results are in candidates.csv. See comparisons.csv for the 15 audited examples. The original independent baseline is BASE. Every alternative singled out using double-pulse outcomes is exploratory.

## Reproduce the comparisons

Use the extracted directory as the working directory. The tested environment used Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, Matplotlib 3.10.8 and g++ 14. The comparisons and figure can be regenerated using the archived predictions without fitting or propagation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python compare.py
python examples.py
python plot.py
python explorer.py
```

For independent sparse propagation of the highlighted rows, run the following command.

```sh
python audit.py $(cut -d, -f1 comparisons.csv | tail -n +2)
```

For all six double-pulse predictions at every archived parameter vector, use the commands below in a working copy. These require no optimizer. The full frozen list is checked against its hash before and after the predictions.

```sh
python make_sequence.py
python predict_frozen.py
python compare.py
python examples.py
```

## Repeat single-only estimation separately

Create a fresh working directory and copy the Python and C++ source files, build.sh, rules.json, summary.json, single_points.csv, kiani_fig3.csv, pair_comparison.csv and explorer_template.html into it. Leave the existing frozen list, manifest and outputs in the archive untouched. Use the same thread settings as above. Running the following commands starts a new single-only search and freezes its list of distinct effective rates.

```sh
sh build.sh
python refit.py
python polish_refits.py
python survey.py
python neighborhoods.py
python freeze.py
```

The two figure datasets and the historical prediction table are only needed after prediction for compare.py. The optional markers.py and observations.py scripts take the original 2013 project PDF path as their argument to verify digitization. They require PyMuPDF and Pillow. No copyrighted paper is included. Hardware and library differences can move a representative vector along the non-identifiable family and change the numbered IDs. Use frozen.json for exact replication of the reported candidates. To reproduce the browser table checks use Node.js 24 and run node check_explorer.cjs after building the HTML from the archived data.
