"""Independent full-space propagation for frozen candidates. Run: python audit.py ID [ID ...]"""
import argparse
import csv
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

if __package__:
    from .reference import MID, N, SECONDS, _initial, _jump_channel
else:
    from reference import MID, N, SECONDS, _initial, _jump_channel

BASE = Path(__file__).resolve().parent
LEVELS = (3.2, 6.4, 12.8, 25.6, 51.2)
PAIRS = ((3.2, 6.4), (3.2, 12.8), (6.4, 12.8))
COLUMNS = ("ws1", "sw1", "ws2", "sw2", "ws3", "sw3")
TOL = 1e-8


@lru_cache(maxsize=1)
def _channels():
    eye = sparse.eye(N, format="csr")
    return eye, _jump_channel(+1, eye), _jump_channel(-1, eye)


def _propagate(theta, verify_singles=False):
    if (N, MID, SECONDS) != (41, 20, 0.120):
        raise ValueError("Unexpected configuration of reference.py")
    theta = np.asarray(theta, dtype=float)
    if theta.shape != (5,) or not np.isfinite(theta).all():
        raise ValueError("Expected five finite raw parameters")
    mu_q, d_q, mu_m, d_m, alpha = theta
    if d_q < 0 or d_m < abs(mu_m) or not 0 <= alpha <= 1:
        raise ValueError("Invalid diffusion coefficient, jump rates or mixing weight")
    eye, up, down = _channels()
    diagnostics = dict(max_trace_error=0., max_hermiticity_error=0., min_eigenvalue=1.)

    def validate(state):
        rho = state.reshape((N, N), order="F")
        if not np.isfinite(rho).all():
            raise ArithmeticError("Non-finite density matrix")
        tr = float(abs(rho.trace() - 1))
        herm = float(np.max(np.abs(rho - rho.conj().T)))
        eig = float(np.linalg.eigvalsh(rho)[0])
        diagnostics["max_trace_error"] = max(diagnostics["max_trace_error"], tr)
        diagnostics["max_hermiticity_error"] = max(diagnostics["max_hermiticity_error"], herm)
        diagnostics["min_eigenvalue"] = min(diagnostics["min_eigenvalue"], eig)
        if max(tr, herm, -eig) > TOL:
            raise ArithmeticError(f"Unphysical density matrix: {diagnostics}")
        state.setflags(write=False)
        return state

    def pulse(c, state):
        action = actions[c]
        return validate(expm_multiply(action, state, traceA=action.diagonal().sum()))

    def readout(state):
        p = state.reshape((N, N), order="F").diagonal().real
        return float(p[MID + 1:].sum() + 0.5 * p[MID])

    initial = validate(_initial())
    if abs(readout(initial) - 0.5) > 1e-14:
        raise ArithmeticError("Unexpected initial readout")
    actions = {}
    edges = np.full(N - 1, d_q)
    for c in (LEVELS if verify_singles else LEVELS[:3]):
        v = mu_q * c * np.arange(1, N + 1) / N
        h = sparse.diags((edges, v, edges), (-1, 0, 1), format="csr")
        comm = sparse.kron(eye, h, format="csr") - sparse.kron(h.T, eye, format="csr")
        diss = (c / 2) * ((d_m + mu_m) * up + (d_m - mu_m) * down)
        actions[c] = SECONDS * (-1j * (1 - alpha) * comm + alpha * diss)

    first = {c: pulse(c, initial) for c in actions}
    out = []
    for weak, strong in PAIRS:
        for c1, c2 in ((weak, strong), (strong, weak)):
            # Pass the entire unprojected first state directly into pulse 2.
            out.append(readout(pulse(c2, first[c1])))
    single = np.array([readout(first[c]) for c in actions])
    return np.array(out), single, diagnostics


def check(theta):
    """Return six zero-gap accuracy fractions, WS then SW for each pair in PAIRS."""
    return _propagate(theta)[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ids", nargs="+", help="Frozen IDs to verify")
    args = parser.parse_args()
    frozen = json.loads((BASE / "frozen.json").read_text())
    with (BASE / "double.csv").open(newline="") as fp:
        rows = list(csv.DictReader(fp))
    candidates = {str(r["id"]): r for r in frozen}
    predictions = {r["id"]: r for r in rows}
    if len(candidates) != len(frozen) or len(predictions) != len(rows):
        parser.error("Duplicate ID in the inputs")
    for key in args.ids:
        if key not in candidates or key not in predictions:
            parser.error(f"Missing ID {key} in frozen.json or double.csv")
        item = candidates[key]
        six, five, diag = _propagate(item["theta"], verify_singles=True)
        for name, actual, stored in (
            ("single", five, item["p"]),
            ("double", six, [predictions[key][k] for k in COLUMNS]),
        ):
            target = np.asarray(stored, dtype=float)
            if target.shape != actual.shape or not np.isfinite(target).all():
                raise ValueError(f"{key}: malformed {name} probabilities")
            delta = float(np.max(np.abs(actual - target)))
            diag[f"max_{name}_abs_error"] = delta
            if delta > TOL:
                raise ArithmeticError(f"{key}: {name} probability discrepancy {delta}")
        print(json.dumps({"id": key, **diag}), flush=True)


if __name__ == "__main__":
    main()
