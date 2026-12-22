"""Validation of the trial counts, all stored likelihoods, transfer and aggregate outputs."""
from analyze import *
def verify():
    verified()
    ds=read('datasets');fr=read('frozen');pri=byid('multistart');post=byid('polished')
    assert len(ds)==len(fr)==512
    g=read('generators')
    for r in ds:
        id=r['id'];f=fr[id];n=r['n'];i=names.index(r['generator'])
        rng=np.random.default_rng([954082,n,i,r['rep']]);p=rng.binomial(n,g[r['generator']]['p'])
        assert p.tolist()==r['hits']
        fitobjects=pri[id]['fits']+post[id]['fits']
        assert min(z['D'] for z in fitobjects)>=f['D']-1.00001e-8
        assert abs(D(p/n,n,np.array(f['p']))-f['D'])<1e-8
        assert all(abs(D(p/n,n,np.array(z['p']))-z['D'])<1e-8 for z in fitobjects)
    A=pd.read_csv('replicates.csv',float_precision='round_trip')
    assert sorted(A.groupby(['generator','n']).size())==[64]*8
    for i in [1,2,3]:
        assert np.max(abs(A[f'ws{i}']-A[f'sw{i}']-A[f'R{i}']))<1e-10
    for k in products:
        assert all(~A[k+'_abs_cert'] | A[k+'_cover'])
    assert len(pd.read_csv('likelihood_profiles.csv'))==648
    assert len(pd.read_csv('uncertainty.csv'))==180
    assert len(pd.read_csv('rates.csv'))==80
    assert len(pd.read_csv('correlations.csv'))==120
    assert len(pd.read_csv('diagnostics.csv'))==20
    print('All checks passed for',len(A),'retained simulated estimates.')
if __name__=='__main__':verify()
