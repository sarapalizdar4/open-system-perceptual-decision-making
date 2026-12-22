"""Frozen H=0. Propagate both pulse orders independently with full density matrices."""
import numpy as np, json, hashlib, csv
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
from pathlib import Path
from reference import _initial, _jump_channel, N, MID, SECONDS
def verified():
    data=Path('frozen_H0.json').read_bytes()
    assert hashlib.sha256(data).hexdigest()==Path('frozen_H0.sha256').read_text().split()[0]
    f=json.loads(data)
    assert f['H']==0 and f['states']==N==41 and f['T_seconds']==SECONDS==.12 and MID==20
    return f
def prop():
    f=verified()
    m,d=f['effective_mu_M'],f['effective_D_M']
    cset=f['coherence_percent']
    pairs=[(3.2,6.4),(3.2,12.8),(6.4,12.8)]
    I=sparse.eye(N,format='csr')
    U=_jump_channel(1,I); V=_jump_channel(-1,I)
    # Construct every generator from the rates at its own coherence.
    def gen(c):
        return ((d+m)*c/2)*U+((d-m)*c/2)*V
    def popgen(c):
        M=np.zeros((N,N))
        for source in range(N):
            if source<N-1:M[source+1,source]=c*(d+m)/2
            if source>0:M[source-1,source]=c*(d-m)/2
            M[source,source]=-M[:,source].sum()
        return M
    G={c:gen(c) for c in cset};K={c:popgen(c) for c in cset}
    xi=_initial().astype(complex);xi.setflags(write=False)
    initial_pop=xi.reshape((N,N),order='F').diagonal().real
    read=np.zeros(N);read[MID]=.5;read[MID+1:]=1
    trace_errors=[];herm=[];eigs=[]
    def pulse(c,x):
        A=SECONDS*G[c]
        y=expm_multiply(A,x,traceA=A.diagonal().sum())
        rho=y.reshape((N,N),order='F')
        trace_errors.append(float(abs(rho.trace()-1)))
        herm.append(float(np.max(abs(rho-rho.conj().T))))
        eigs.append(float(np.linalg.eigvalsh(rho)[0]))
        y.setflags(write=False)
        return y
    def choice(x):return float(read@x.reshape((N,N),order='F').diagonal().real)
    single=[choice(pulse(c,xi)) for c in cset]
    diagnostics={'single_check_max_abs':float(np.max(abs(np.array(single)-f['fitted_fraction']))),'pairs':[]}
    results=[]
    for a,b in pairs:
        orders=[]
        for c1,c2 in [(a,b),(b,a)]:
            # Fresh initial state for each trial, no readout or reset at the pulse boundary.
            state_1=pulse(c1,xi)
            state_2=pulse(c2,state_1)
            p=choice(state_2)
            dense=read@expm(SECONDS*K[c2])@expm(SECONDS*K[c1])@initial_pop
            orders.append(dict(first=c1,second=c2,accuracy=p,dense_check=float(dense)))
        delta_pp=100*(orders[0]['accuracy']-orders[1]['accuracy'])
        # Only after direct ordered prediction, test the commutation identity.
        kk=K[a]@K[b]-K[b]@K[a];gg=G[a]@G[b]-G[b]@G[a]
        single_sum=read@expm(SECONDS*popgen(a+b))@initial_pop
        diagnostics['pairs'].append(dict(orders=orders,delta_pp=delta_pp,
            k_commutator_fro=float(np.linalg.norm(kk)),L_commutator_fro=float(sparse.linalg.norm(gg)),
            dense_delta_pp=float(100*(orders[0]['dense_check']-orders[1]['dense_check'])),
            dense_vs_full=max(abs(r['dense_check']-r['accuracy']) for r in orders),
            sum_vs_full=max(abs(single_sum-r['accuracy']) for r in orders)))
        results.append([a,b,100*orders[0]['accuracy'],100*orders[1]['accuracy'],delta_pp])
    diagnostics.update(max_trace_error=max(trace_errors),max_hermiticity_error=max(herm),
                        min_eigenvalue=min(eigs),max_abs_delta_pp=max(abs(r[-1]) for r in results))
    assert max(trace_errors+herm+[-min(eigs),diagnostics['single_check_max_abs']])<1e-10
    assert max(r['dense_vs_full'] for r in diagnostics['pairs'])<1e-10
    assert verified()==f
    Path('numerical_checks.json').write_text(json.dumps(diagnostics,indent=2))
    with open('ablated_pairs.csv','w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['weak_pct','strong_pct','H0_WS_pct','H0_SW_pct','H0_delta_pp'])
        writer.writerows(results)
    print(json.dumps(diagnostics,indent=2))
if __name__=='__main__':prop()
