"""Offline regression tests for the five archived analyses. Run with Python + NumPy.

Independent full-matrix propagation checks the archived numerical results without
executing the original scripts, loading a binary, fitting or writing to the archive.
"""
import csv
import hashlib
import json
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / 'analyses'
S, D, E, A, R = [ROOT / key for key in ('single', 'double', 'exploration', 'ablation', 'recovery')]
COHERENCES = [3.2, 6.4, 12.8, 25.6, 51.2]
ORDERS = [(3.2, 6.4), (6.4, 3.2), (3.2, 12.8), (12.8, 3.2), (6.4, 12.8), (12.8, 6.4)]
ORDER_KEYS = ['ws1', 'sw1', 'ws2', 'sw2', 'ws3', 'sw3']
PRODUCTS = ['Qmu', 'QD', 'Mmu', 'MD']
THETA = {
    'BASE': [533.3059584602619, 537.0182402652702, 14.604443011826564,
             60.212203978450475, 0.5183796422476019],
    'C00327': [150.34669657076523, 847.8462926038992, 9.27912023217772,
               41.78194301529944, 0.7901912588998676],
}


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def rows(path):
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def values(record, keys):
    return np.array([float(record[k]) for k in keys])


def col(records, key):
    return np.array([float(row[key]) for row in records])


def check(actual, target, atol=1e-9):
    np.testing.assert_allclose(actual, target, rtol=0, atol=atol, equal_nan=False)


def effective(theta):
    a = theta[4]
    return np.array(theta[:4]) * [1 - a, 1 - a, a, a]


def recency(accuracy_pct):
    return accuracy_pct[::2] - accuracy_pct[1::2]


def pulse(rho, products, c):
    """Apply the full 41 × 41 density-matrix dynamics over 120 ms.

    Only allowed nearest-neighbor jumps contribute to the exit rates. Diagonal
    populations receive the jump inflow. Every matrix element carries the
    anticommutator loss and Hamiltonian commutator, including the endpoints.
    """
    slope, hopping, drift, diffusion = .120 * np.asarray(products)
    up, down = c * (diffusion + drift) / 2, c * (diffusion - drift) / 2
    exits = np.full(41, up + down)
    exits[0], exits[-1] = up, down
    potential = slope * c * np.arange(1, 42) / 41
    coeff = -.5 * np.add.outer(exits, exits) - 1j * np.subtract.outer(potential, potential)

    # Exponential action via scaled Taylor series without generator shifting.
    steps = max(1, int(np.ceil((np.abs(coeff).max() + up + down + 4 * abs(hopping)) / 3)))
    for _ in range(steps):
        term = rho
        result = rho.copy()
        for k in range(1, 50):
            comm = np.zeros_like(term)
            comm[:-1] += term[1:]
            comm[1:] += term[:-1]
            comm[:, :-1] -= term[:, 1:]
            comm[:, 1:] -= term[:, :-1]
            inc = coeff * term - 1j * hopping * comm
            inc.flat[42::42] += up * term.diagonal()[:-1]
            inc.flat[0:-1:42] += down * term.diagonal()[1:]
            term = inc / (steps * k)
            result += term
            if np.max(np.abs(term)) < 1e-17:
                break
        else:
            raise AssertionError("Exponential action failed to converge")
        rho = result
    check(rho.trace(), 1, 1e-11)
    check(rho, rho.conj().T, 1e-11)
    if np.linalg.eigvalsh(rho).min() < -1e-11:
        raise AssertionError("Density matrix has a negative eigenvalue")
    return rho


def replay(products):
    amp = np.exp(-.25 * np.linspace(-1, 1, 41) ** 2)
    rho = np.outer(amp, amp).astype(complex) / (amp @ amp)

    def accuracy(state):
        p = state.diagonal().real
        return p[21:].sum() + p[20] / 2

    check(accuracy(rho), .5, 1e-14)
    single = {c: pulse(rho, products, c) for c in COHERENCES}
    double = [accuracy(pulse(single[first], products, second)) for first, second in ORDERS]
    return np.array([accuracy(s) for s in single.values()]), np.array(double)


class VerifiedResults(unittest.TestCase):
    def test_freezes_and_shared_sources(self):
        manifest = read(E / 'manifest.json')
        self.assertEqual(digest(E / 'frozen.json'), manifest['sha256'])
        self.assertEqual(digest(E / 'rules.json'), manifest['rules_sha256'])
        for folder, filename, count in [(A, 'frozen_H0.sha256', 1), (R, 'frozen.sha256', 6)]:
            lines = (folder / filename).read_text().splitlines()
            self.assertEqual(len(lines), count)
            for line in lines:
                checksum, name = line.split()
                self.assertEqual(name, Path(name).name)
                self.assertEqual(digest(folder / name), checksum, name)
        for file, folders in [('reference.py', [S, D, E, A, R]), ('single.cpp', [S, E, A, R]),
                              ('single_points.csv', [S, E, A]), ('kiani_fig3.csv', [D, E, A]),
                              ('summary.json', [S, D, E])]:
            self.assertEqual(len({digest(f / file) for f in folders}), 1, file)

    def test_single_and_independent_transfer(self):
        s = read(S / 'summary.json')
        self.assertEqual([s[k] for k in ('states', 'physical_duration_s', 'initial_normal_scale',
                                         'neutral_weight')], [41, .12, 1., .5])
        self.assertEqual(s['selected_run']['theta'], THETA['BASE'])
        singles = rows(S / 'single_points.csv')
        check(col(singles, 'coherence_pct'), COHERENCES)
        y = col(singles, 'digitized_Kiani_2A_accuracy_pct') / 100
        p = np.array(s['selected_run']['p'])
        check(p * 100, col(singles, 'fitted_accuracy_pct'))
        check(np.sqrt(np.mean((p - y) ** 2)) * 100, 2.9116962630101053)
        check(1000 * (y @ np.log(y / p) + (1 - y) @ np.log((1 - y) / (1 - p))),
              s['selected_run']['score'])
        for ex in s['identifiability']['alpha_examples']:
            check(effective(ex['theta']), effective(THETA['BASE']))
            self.assertLess(ex['probability_error'], 1e-12)
        diag = read(D / 'numerical_checks.json')
        self.assertEqual(diag['theta'], THETA['BASE'])
        self.assertEqual((diag['pulse_seconds'], diag['gap_seconds']), (.12, 0))
        self.assertLess(diag['independent_integration_max_probability_difference'], 1e-10)
        orders = rows(D / 'ordered_accuracy.csv')
        check([values(row, ['first_coherence_pct', 'second_coherence_pct']) for row in orders], ORDERS)
        yhat = col(orders, 'model_0ms_pct')
        check(yhat, [67.05844360581985, 61.54224103651556, 79.54083843534568,
                     67.21163485571847, 83.2030841455977, 78.86694280180716])
        check(recency(yhat), col(rows(D / 'pair_comparison.csv'), 'model_delta_pp'))
        pooled = col(orders, 'observed_pooled_gaps_pct')
        check(recency(pooled), [-2.6632522407170285, 5.070422535211264, 2.7912932138284248])
        check(pooled, col(rows(A / 'orders.csv'), 'Kiani_pooled_pct'))

    def test_frozen_exploration_and_full_dynamics(self):
        frozen = read(E / 'frozen.json')
        predictions = rows(E / 'double.csv')
        self.assertEqual(len(frozen), 36394)
        self.assertEqual(len(frozen), read(E / 'manifest.json')['count'])
        self.assertEqual([f['id'] for f in frozen], [f['id'] for f in predictions])
        self.assertEqual(len(set(f['id'] for f in frozen)), len(frozen))
        self.assertLess(col(predictions, 'first_max_discrepancy').max(), 1e-10)
        self.assertEqual(read(E / 'picks.json')['primary'], 'C31194')
        self.assertEqual(read(E / 'examples.json')['middle'], 'C00327')
        archived = read(A / 'archived_full_models.json')
        for index, name in [(0, 'BASE'), (327, 'C00327')]:
            with self.subTest(model=name):
                f = frozen[index]
                self.assertEqual(f['id'], name)
                self.assertEqual(f['theta'], THETA[name])
                self.assertEqual(archived[name]['theta'], THETA[name])
                check(effective(f['theta']), f['effective'])
                p, acc = replay(f['effective'])
                check(p, f['p'])
                check(acc, values(predictions[index], ORDER_KEYS))
                check(acc, archived[name]['double'])
                check(acc * 100, col(rows(A / 'orders.csv'), name + '_0ms_pct'))
                check(recency(acc * 100), col(rows(A / 'recency.csv'), name + '_0ms_pp'))
                if name == 'BASE':
                    check(acc * 100, col(rows(D / 'ordered_accuracy.csv'), 'model_0ms_pct'))
                else:
                    check(recency(acc * 100), [2.3047819234737643, 5.0664054027182885,
                                                  1.455988220739235])

    def test_hamiltonian_ablation(self):
        f = read(A / 'frozen_H0.json')
        self.assertEqual((f['H'], f['states'], f['T_seconds']), (0, 41, .12))
        check(f['RMSE_pp'], 2.939347983522988)
        p, acc = replay([0, 0, f['effective_mu_M'], f['effective_D_M']])
        check(p, f['fitted_fraction'])
        check(acc * 100, col(rows(A / 'orders.csv'), 'H0_0ms_pct'))
        check(recency(acc * 100), np.zeros(3))
        check(col(rows(A / 'recency.csv'), 'H0_0ms_pp'), np.zeros(3))
        for pair in read(A / 'numerical_checks.json')['pairs']:
            check([pair['k_commutator_fro'], pair['L_commutator_fro'], pair['dense_vs_full']], 0.)

    def test_recovery_samples_and_parameters(self):
        generators = read(R / 'generators.json')
        labels = ['BASE', 'C00327', 'LOW', 'HIGH']
        self.assertEqual(list(generators), labels)
        for name, g in generators.items():
            check(g['effective'], effective(g['theta']))
            if name in THETA:
                self.assertEqual(g['theta'], THETA[name])
            self.assertLess(max(g['alpha_invariance_abs_differences'].values()), 1e-12)
            for key in ('jac_log_4_svd', 'jac_log_5_svd'):
                self.assertEqual(np.count_nonzero(np.array(g[key]) > 1e-8), 4)
        datasets = read(R / 'datasets.json')
        fits = read(R / 'frozen.json')
        results = rows(R / 'replicates.csv')
        self.assertEqual([len(x) for x in (datasets, fits, results)], [512] * 3)
        self.assertEqual(Counter((z['generator'], z['n']) for z in datasets),
                         {(g, n): 64 for g in labels for n in (350, 3500)})
        for i, (z, f, r) in enumerate(zip(datasets, fits, results)):
            self.assertEqual([z['id'], f['id'], int(r['id'])], [i] * 3)
            g, n = z['generator'], z['n']
            self.assertEqual((r['generator'], int(r['n']), int(r['rep'])), (g, n, z['rep']))
            rng = np.random.default_rng([954082, n, labels.index(g), z['rep']])
            self.assertEqual(rng.binomial(n, generators[g]['p']).tolist(), z['hits'])
            check(values(r, PRODUCTS), effective(f['theta']))
            check(values(r, ['true_' + k for k in PRODUCTS]), generators[g]['effective'])
            check(values(r, ['p_' + str(c) for c in COHERENCES]), f['p'])
            check(float(r['dfit']), f['D'])
        self.assertEqual(sum(r['demonstrable_miss'] == 'True' for r in results), 4)
        self.assertEqual(sum(r['screened'] == 'True' for r in results), 439)
        rates = rows(R / 'rates.csv')
        for n in (350, 3500):
            group = [r for r in results if int(r['n']) == n]
            for k in PRODUCTS:
                rate, = [r for r in rates if r['subset'] == 'all' and r['generator'] == 'pooled'
                         and int(r['n']) == n and r['rate'] == k]
                errors = col(group, k) - col(group, 'true_' + k)
                coverage = np.mean([r[k + '_cover'] == 'True' for r in group])
                check(values(rate, ['bias', 'rmse', 'coverage']),
                      [errors.mean(), np.sqrt(np.mean(errors ** 2)), coverage])
                self.assertEqual(int(rate['unresolved_exclusions']), 0)

    def test_recovery_predictions(self):
        records = rows(R / 'replicates.csv')
        predictions = {r['id']: r for r in rows(R / 'predictions.csv')}
        for r in records:
            acc = values(r, ORDER_KEYS)
            check(acc, values(predictions[r['id']], ORDER_KEYS) * 100)
            check(recency(acc), values(r, ['R1', 'R2', 'R3']))
        for rec in read(R / 'sparse_checks.json'):
            self.assertLess(max(rec['max_single_error'], rec['max_double_error']), 1e-10)
        summaries = [r for r in rows(R / 'uncertainty.csv')
                     if r['generator'] != 'pooled' and r['subset'] == 'all']
        self.assertEqual(len(summaries), 72)
        for s in summaries:
            g, n, k = s['generator'], s['n'], s['outcome']
            sample = [r for r in records if r['generator'] == g and r['n'] == n]
            check(values(s, ['q025', 'median', 'q975']), np.quantile(col(sample, k), [.025, .5, .975]))
            check(float(s['truth']), float(predictions[g][k]) * (100 if k in ORDER_KEYS else 1))
            if g == 'C00327' and k == 'R2':
                check(float(s['within_2pp']), (10 if n == '350' else 9) / 64)


if __name__ == '__main__':
    unittest.main(verbosity=2)
