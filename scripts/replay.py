"""Recompute published study outputs on disposable copies of the five snapshots."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
SNAPSHOTS = ROOT / 'analyses'
ENV = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
           OMP_NUM_THREADS='1', MPLBACKEND='Agg', PYTHONDONTWRITEBYTECODE='1')
PY = sys.executable


def run(folder, *args):
    print(f'[{folder.name}]', *args, flush=True)
    subprocess.run(args, cwd=folder, env=ENV, check=True)


def script(folder, name, *args):
    run(folder, PY, name + '.py', *args)


def compare_table(folder, filename, atol=1e-8):
    source = SNAPSHOTS / folder.name / filename
    count, largest = 0, 0.0
    with source.open(newline='') as a, (folder / filename).open(newline='') as b:
        for index, (old, new) in enumerate(zip(csv.reader(a), csv.reader(b), strict=True)):
            for col, (x, y) in enumerate(zip(old, new, strict=True)):
                if x == y:
                    continue
                try:
                    v, w = float(x), float(y)
                except ValueError:
                    raise ValueError(f'{filename}:{index+1}:{col+1} {x} != {y}') from None
                if not math.isclose(v, w, rel_tol=0, abs_tol=atol):
                    raise ValueError(f'{filename}:{index+1}:{col+1} {x} != {y}')
                largest = max(largest, abs(v - w))
            count += 1
    assert count > 1
    print(f'{filename}: {count-1} rows, max absolute change {largest:.3g}', flush=True)


def source_archive(folder, destination):
    # Reconstruct the relative names expected by the two original extraction utilities.
    with zipfile.ZipFile(destination, 'x') as out:
        for p in sorted(folder.iterdir()):
            if p.is_file() and p.name != 'Kiani_Explorer.html':
                out.write(p, 'Kiani_Frozen_Analysis/' + p.name)


def replay(work, full):
    single, double, exploration, ablation, recovery = [
        shutil.copytree(SNAPSHOTS / name, work / name)
        for name in ('single','double','exploration','ablation','recovery')]
    archive = work / 'Kiani_Frozen_Analysis.zip'
    source_archive(exploration, archive)
    run(single, 'sh', 'build.sh')
    script(single,'summarize')
    script(single,'plot')
    for f in ('single_points.csv','parameters.csv','curve.csv'):
        compare_table(single, f)
    script(double,'compare')
    script(double,'plot')
    for f in ('ordered_accuracy.csv','pair_comparison.csv'):
        compare_table(double, f)

    if full:
        script(exploration,'make_sequence')
        script(exploration,'predict_frozen')
        compare_table(exploration,'double.csv',1e-10)
    for op in ('compare','examples','plot','explorer'):
        script(exploration,op)
    run(exploration,'node','check_explorer.cjs')
    for f in ('candidates.csv','comparisons.csv','bands.csv'):
        compare_table(exploration,f)
    with (exploration / 'comparisons.csv').open() as fp:
        ids = [row['id'] for row in csv.DictReader(fp)]
    assert len(ids) == 15
    script(exploration,'audit',*(ids if full else ['BASE','C00327']))

    script(ablation,'read_archive',str(archive))
    assert json.loads((ablation/'archived_full_models.json').read_text()) == json.loads(
        (SNAPSHOTS/'ablation'/'archived_full_models.json').read_text())
    run(ablation,'sh','build.sh')
    run(ablation,'sha256sum','-c','frozen_H0.sha256')
    for op in ('predict','compare','plot'):
        script(ablation,op)
    for f in ('singles.csv','orders.csv','recency.csv','scores.csv'):
        compare_table(ablation,f)
    if full:
        fit = work / 'independent-classical-refit'
        fit.mkdir()
        for name in ('fit_singles.py','model.py','propagator.so','reference.py'):
            shutil.copyfile(ablation/name, fit/name)
        script(fit,'fit_singles')
        observed, expected = [json.loads((p/'frozen_H0.json').read_text()) for p in (fit,ablation)]
        for field in ('effective_mu_M','effective_D_M','RMSE_pp','scaled_KL'):
            assert math.isclose(observed[field],expected[field],abs_tol=1e-6),field
        run(recovery,'sh','build.sh')
        # Verify the original generator sources before using the frozen observations.
        setup = work / 'generators'
        setup.mkdir()
        for name in ('setup_study.py','model.py','reference.py','propagator.so','single.cpp','build.sh'):
            shutil.copyfile(recovery/name, setup/name)
        script(setup,'setup_study',str(archive))
        stored = json.loads((recovery / 'generators.json').read_text())
        rebuilt = json.loads((setup / 'generators.json').read_text())
        for name in stored:
            assert stored[name]['theta'] == rebuilt[name]['theta']
        script(recovery,'make_sequence')
        script(recovery,'transfer')
        compare_table(recovery,'predictions.csv',1e-8)
        script(recovery,'validate')
    run(recovery,'sha256sum','-c','frozen.sha256')
    run(recovery,'sh','build_report.sh')
    script(recovery,'preview')
    for f in ('replicates.csv','rates.csv','uncertainty.csv','diagnostics.csv','correlations.csv','likelihood_profiles.csv'):
        compare_table(recovery,f)
    print('All requested numerical checks passed. Original snapshots were read only.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full', action='store_true',
        help='also repeat all frozen transfers, independent sparse audits, H=0 fit and generator extraction')
    parser.add_argument('--output', type=Path, help='keep regenerated analyses in a NEW directory outside the checkout')
    args = parser.parse_args()
    if not __debug__:
        parser.error('Enable assertions. Do not use Python -O or PYTHONOPTIMIZE.')
    if args.output:
        path = args.output.resolve()
        if path.is_relative_to(ROOT):
            parser.error('Choose an output path outside the checkout.')
        path.mkdir(parents=True, exist_ok=False)
        replay(path,args.full)
    else:
        with tempfile.TemporaryDirectory(prefix='open-system-replay-') as tmp:
            replay(Path(tmp),args.full)
