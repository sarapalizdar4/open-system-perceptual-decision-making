"""Frozen 41-state single-pulse fit. Six predictions at exactly zero gap."""
import csv, json
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from reference import _initial, _jump_channel, N, SECONDS, MID

BASE = Path(__file__).resolve().parent
SOURCES = (3.2,6.4,12.8)
PAIRS = ((3.2,6.4),(3.2,12.8),(6.4,12.8))
def load_fit():
    fit=json.loads((BASE/'summary.json').read_text())
    theta=fit['selected_run']['theta']
    assert [fit['parameters'][q] for q in ['mu_Q','sigma_Q_squared','mu_M','sigma_M_squared','alpha']]==theta
    assert [float(row['one_optimizer_solution']) for row in csv.DictReader(open(BASE/'parameters.csv'))]==theta
    assert fit['physical_duration_s']==SECONDS==.120 and N==fit['states']==41
    assert fit['neutral_weight']==.5 and fit['initial_normal_scale']==1 and MID==20
    return fit,theta

def make_actions(theta):
    # Same column-stacked matrices as in the frozen archive's reference.py.
    mu_q,d_q,mu_m,d_m,alpha=theta
    identity=sparse.eye(N,format="csr")
    up=_jump_channel(+1,identity)
    down=_jump_channel(-1,identity)
    off_diag=np.full(N-1,d_q)
    actions={}
    for c in SOURCES:
        potential=mu_q*c*np.arange(1,N+1)/N
        hamiltonian=sparse.diags([off_diag,potential,off_diag],[-1,0,1],format="csr")
        commutator=sparse.kron(identity,hamiltonian,format="csr")
        commutator-=sparse.kron(hamiltonian.T,identity,format="csr")
        dissipator=(c/2)*((d_m+mu_m)*up+(d_m-mu_m)*down)
        generator=-1j*(1-alpha)*commutator+alpha*dissipator
        actions[c]=SECONDS*generator
    return actions

def pulse(action,state):
    return expm_multiply(action,state,traceA=action.diagonal().sum())

def validate(state):
    rho=state.reshape((N,N),order='F')
    assert abs(rho.trace()-1)<1e-10
    assert np.max(abs(rho-rho.conj().T))<1e-10
    assert np.linalg.eigvalsh(rho)[0]>-1e-10
    return dict(trace_error=float(abs(rho.trace()-1)),hermiticity_error=float(np.max(abs(rho-rho.conj().T))),
                min_eigenvalue=float(np.linalg.eigvalsh(rho)[0]))
def readout(state):
    p=state.reshape((N,N),order='F').diagonal().real
    return float(p[MID+1:].sum()+.5*p[MID])

def predict():
    fit,theta=load_fit()
    actions=make_actions(theta)
    initial=_initial()
    initial.setflags(write=False)
    first={c:pulse(actions[c],initial) for c in SOURCES}
    checks={}
    for c in SOURCES:
        first[c].setflags(write=False)
        checks[str(c)]=validate(first[c])
    pred={}
    for w,s in PAIRS:
        for i,j in [(w,s),(s,w)]:
            # Pulse 2 begins in the full, unprojected density matrix output of pulse 1.
            final=pulse(actions[j],first[i])
            checks[f'{i},{j}']=validate(final)
            pred[i,j]=readout(final)
    # Verify the original first-pulse predictions after computing all six sequences.
    err=max(abs(readout(first[c])-p) for c,p in zip(SOURCES,fit['selected_run']['p']))
    assert err<1.e-10
    diagnostics=dict(theta=theta,pulse_seconds=SECONDS,gap_seconds=0,total_seconds=2*SECONDS,
                     max_single_probability_discrepancy=err,states=checks)
    return pred,diagnostics
if __name__=='__main__':
    pred,diag=predict()
    for w,s in PAIRS:
        print(w,s,100*pred[w,s],100*pred[s,w],100*(pred[w,s]-pred[s,w]))
    print('single check',diag['max_single_probability_discrepancy'])
