"""Independent full-space check for the 41-state, 120 ms single-pulse fit.

The time variable is measured in seconds and coherence in percentage points.
This module uses only NumPy and SciPy. It never imports the fitting solver.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply


N = 41
MID = 20  # zero-based index of state 21
SECONDS = 0.120
TOL = 1e-8


def _initial():
    x = (np.arange(1, N + 1) - 21) / 20
    mass = np.exp(-0.5 * x**2)
    psi = np.sqrt(mass / mass.sum())
    return np.outer(psi, psi.conj()).ravel(order="F")


def _jump_channel(step, identity):
    """Sum the 40 allowed unit-rate dissipators in one direction."""
    channel = sparse.csr_matrix((N * N, N * N))
    for source in range(N):
        destination = source + step
        if not 0 <= destination < N:
            continue
        jump = sparse.csr_matrix(([1.0], ([destination], [source])), shape=(N, N))
        loss = jump.getH() @ jump
        channel += sparse.kron(jump.conjugate(), jump, format="csr")
        channel -= 0.5 * sparse.kron(identity, loss, format="csr")
        channel -= 0.5 * sparse.kron(loss.T, identity, format="csr")
    return channel


def check(theta, coherences, expected):
    """Validate single-pulse probabilities using column-stacked density matrices.

    theta is (mu_Q, sigma_Q_squared, mu_M, sigma_M_squared, alpha).
    Both diffusion entries are already the rate coefficients. Alpha weights
    the Markov term. The expected probabilities must be unrounded fractions.
    """
    mu_q, d_q, mu_m, d_m, alpha = np.asarray(theta, dtype=float)
    levels = np.asarray(coherences, dtype=float)
    target = np.asarray(expected, dtype=float)
    if levels.ndim != 1 or levels.size == 0 or levels.shape != target.shape:
        raise ValueError("Provide equal-length nonempty vectors of levels and probabilities.")
    if not all(np.isfinite(v).all() for v in (theta, levels, target)):
        raise ValueError("Inputs must be finite.")
    if np.any(levels < 0) or d_m < abs(mu_m) or d_q < 0 or not 0 <= alpha <= 1:
        raise ValueError("Invalid coherence, jump rates, diffusion or mixing weight.")

    identity = sparse.eye(N, format="csr")
    up = _jump_channel(+1, identity)
    down = _jump_channel(-1, identity)
    initial = _initial()
    measure = np.zeros(N)
    measure[MID] = 0.5
    measure[MID + 1:] = 1.0
    diagonal = np.arange(N) * (N + 1)
    initial_p = float(measure @ initial[diagonal])
    assert abs(initial_p - 0.5) < 1e-14
    probabilities = []
    trace_error = []
    hermiticity_error = []
    eigen_min = []
    off_diag = np.full(N - 1, d_q)
    for c in levels:
        potential = mu_q * c * np.arange(1, N + 1) / N
        hamiltonian = sparse.diags([off_diag, potential, off_diag], [-1, 0, 1], format="csr")
        commutator = sparse.kron(identity, hamiltonian, format="csr")
        commutator -= sparse.kron(hamiltonian.T, identity, format="csr")
        dissipator = (c / 2) * ((d_m + mu_m) * up + (d_m - mu_m) * down)
        generator = -1j * (1 - alpha) * commutator + alpha * dissipator
        action = SECONDS * generator
        state = expm_multiply(action, initial, traceA=action.diagonal().sum())
        rho = state.reshape((N, N), order="F")
        probabilities.append(float(measure @ rho.diagonal().real))
        trace_error.append(float(abs(rho.trace() - 1)))
        hermiticity_error.append(float(np.max(np.abs(rho - rho.conj().T))))
        eigen_min.append(float(np.linalg.eigvalsh(rho)[0]))

    delta = np.abs(np.asarray(probabilities) - target)
    result = {
        "seconds": SECONDS,
        "initial_half_neutral_probability": initial_p,
        "probabilities": probabilities,
        "absolute_discrepancies": delta.tolist(),
        "max_delta": float(delta.max()),
        "max_trace_error": max(trace_error),
        "max_hermiticity_error": max(hermiticity_error),
        "minimum_eigenvalue": min(eigen_min),
    }
    assert result["max_delta"] < TOL, result
    assert result["max_trace_error"] < TOL, result
    assert result["max_hermiticity_error"] < TOL, result
    assert result["minimum_eigenvalue"] >= -TOL, result
    return result
