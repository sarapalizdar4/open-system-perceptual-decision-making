# Reproduction and verification

## Environment

The import was verified on Linux x86-64, CPython 3.12.16, g++ 14, GNU Make, GNU coreutils and Node.js 24.24.0. Install DejaVu Sans regular and bold at the Linux default location or set `DEJAVU_DIR` to the directory containing both TTF files. The [pinned packages](../requirements.txt) include the optimization, plotting and PDF dependencies. The archived build scripts select native SIMD instructions with a vector-width preference. For a different architecture, adapt compiler flags only in an isolated work directory and record the changed toolchain alongside any new results.

From the checkout root, activate an isolated environment.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make check
```

The test suite can also run with NumPy alone. Normal Python assertions must be enabled. The native solvers are compiled from the archived C++ during replay. No binary, third-party paper, personal data or network access is needed for the numerical checks once dependencies are installed.

## What each command verifies

| Command | Scope |
|---|---|
| `make check` | Validate the 169-file snapshot, inspect tracked paths and credential patterns, independently propagate the main conditions in NumPy, verify seeds and recovery summaries, exercise the private destination checks with mocked replies. |
| `make replay` | Run the checks and rebuild the study figures, tables and recovery report from the saved optimizer results, including the independent BASE calculation and H = 0 propagation. Validate the explorer and audit BASE and C00327 with the sparse solver. |
| `make full` | In addition, propagate all 36,394 frozen candidates, audit all 15 highlighted examples, independently refit the classical ablation, re-extract recovery generators, regenerate all 2,873 recovery transfer rows and run the 12 sparse transfer checks. |
| `python scripts/replay.py --full --output ../replay-001` | Keep all regenerated files in a new directory outside the checkout. The command refuses an existing output path. |

The default replay uses a disposable temporary directory. The working directory of each archived script is its own study folder. Worker processes run with one BLAS thread each. The replay reconstructs the ZIP member names needed by the original extraction utilities without committing duplicate ZIPs.

### Import verification on 22 December 2026

A full replay produced zero numerical differences in all 20 compared CSV tables. These covered the five single observations, 241 curve evaluations, six independent orders, all frozen candidates, the ablation, recovery transfers and diagnostics including 648 likelihood-profile rows. The independent H = 0 optimization reproduced both effective coefficients. The study's own checks passed for all 512 recovery estimates. The script compares numerical values with absolute tolerances of 1e−8 for tables, 1e−10 for the full exploratory transfer and 1e−6 for the classical refit. Independent numerical checks have their own tolerances in the archived scripts. PDF metadata, timestamps and rendering can vary.

### Repeating the optimizations

A numerical replay uses the archived optimizer records. It does not rerun the entire stochastic search. To start fresh, copy the requested stage to a new directory **outside** this repository and use the fresh-run instructions linked below. Keep the saved optima, primary freezes and audit results intact. Some scripts deliberately refuse to overwrite existing estimates.

- [Single](../analyses/single/README.md) describes the 64 initial runs, 2,048-point screen, additional 24 starts and refinements.
- [Exploration](../analyses/exploration/README.md) lists the exact inputs required for a new single-only search and the subsequent freeze. Complete prediction before accessing empirical order means.
- [Ablation](../analyses/ablation/README.md) describes the two-coefficient classical search and the independent density-matrix verification.
- [Recovery](../analyses/recovery/README.md) lists the fresh simulation and fitting commands, followed by the post-freeze diagnostics. Keep the published bank and generator files as inputs. Use new identifiers for a rerun.

The estimator's global optimum is not guaranteed. Floating-point changes can affect selection on flat likelihood surfaces, and α can move along the known equivalent family. Compare effective products and predicted probabilities. Report optimizer failures and empirical uncertainty. Preserve the exploratory designation of any result selected by comparison with the observed order effects.

## Private GitHub synchronization

Only the repository owner should authorize this operation. Use GitHub CLI authentication on github.com. Credentials stay outside the checkout. The helper is hard-coded to `sarapalizdar4/open-system-perceptual-decision-making`. It checks account identity, private visibility, the remote URL and remote branch state. It refuses to overwrite an existing repository during creation. It only uses a normal, non-forced push and confirms remote visibility and the main-branch commit afterwards.

```sh
# Initial creation on an authenticated machine, only if the remote does not yet exist
python scripts/private_sync.py --create

# Read-only verification of the signed-in account and destination
python scripts/private_sync.py --check

# Subsequent completed and tested commits on main
python scripts/private_sync.py --update
```

Run new analyses in separate study folders following [AGENTS.md](../AGENTS.md). The path and credential checks supplement manual review. They cannot detect all confidential content. No background job or public deployment is configured.
