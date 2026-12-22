"""Independent direct integration check for the six zero-gap sequences.

Run with OPENBLAS_NUM_THREADS=1 for fast small matrix operations. The
five physical coefficients are supplied by the archived single-pulse fit.
"""
from itertools import permutations

import numpy as np
from scipy.integrate import solve_ivp


def _evolve(state, c, theta):
    mu_q, dq, mu_m, dm, alpha = theta
    k_up, k_down = c * (dm + mu_m) / 2, c * (dm - mu_m) / 2
    n = 41
    j = np.arange(1, n + 1)
    potential = mu_q * c * j / n
    outgoing = k_up * (j < n) + k_down * (j > 1)
    diag = np.diag_indices(n)
    local = (-1j * (1 - alpha) * (potential[:, None] - potential[None, :])
             - 0.5 * alpha * (outgoing[:, None] + outgoing[None, :]))

    def derivative(_, y):
        rho = y.reshape((n, n))
        # Nearest-neighbor hopping part of the commutator.
        neighbors = np.zeros_like(rho)
        neighbors[1:, :] += rho[:-1, :]
        neighbors[:-1, :] += rho[1:, :]
        neighbors[:, 1:] -= rho[:, :-1]
        neighbors[:, :-1] -= rho[:, 1:]
        drho = local * rho - 1j * (1 - alpha) * dq * neighbors
        # The jump gains reach only diagonal populations. The losses
        # for all elements, including the endpoints, enter through local.
        drho[diag[0][1:], diag[1][1:]] += alpha * k_up * rho.diagonal()[:-1]
        drho[diag[0][:-1], diag[1][:-1]] += alpha * k_down * rho.diagonal()[1:]
        return drho.ravel()

    out = solve_ivp(derivative, (0.0, 0.120), state.ravel(), method="DOP853",
                    t_eval=[0.120], rtol=2e-11, atol=2e-14)
    if not out.success:
        raise ArithmeticError(out.message)
    result = out.y[:, -1].reshape((n, n))
    assert abs(result.trace() - 1) < 1e-10
    assert np.abs(result - result.conj().T).max() < 1e-10
    assert np.linalg.eigvalsh(result).min() >= -1e-10
    return result


def predict(theta):
    """Return accuracies as fractions keyed by (first %, second %)."""
    strengths = (3.2, 6.4, 12.8)
    x = np.linspace(-1, 1, 41)
    weight = np.exp(-x**2 / 2)
    amplitude = np.sqrt(weight / weight.sum())
    rho0 = np.outer(amplitude, amplitude).astype(complex)
    intermediates = {c: _evolve(rho0, c, theta) for c in strengths}
    results = {}
    for c1, c2 in permutations(strengths, 2):
        final = _evolve(intermediates[c1], c2, theta)
        pop = final.diagonal().real
        results[c1, c2] = float(pop[21:].sum() + pop[20] / 2)
    return results
