"""Read single-pulse records only. Verify symmetry before simulating any observations."""
import numpy as np,json,hashlib,zipfile,sys
from pathlib import Path
from model import C,Y,fitp,integrated,products,start_from_scales
from reference import check
def read_archive(path):
    with zipfile.ZipFile(path) as z:
        def file(n):return z.read('Kiani_Frozen_Analysis/'+n)
        for f in ['model.py','single.cpp','reference.py','build.sh']:
            assert file(f)==Path(f).read_bytes()
        src=file('frozen.json')
        assert hashlib.sha256(src).hexdigest()==json.loads(file('manifest.json'))['sha256']
        g={r['id']:r for r in json.loads(src) if r['id'] in ['BASE','C00327']}
        sr=list(map(json.loads,file('survey.jsonl').splitlines()))
        a=np.array([r['integrated'] for r in sr]);b,h,v,u=a.T
        e=np.array([r['rmse'] for r in sr]);loss=np.array([r['score'] for r in sr])
        f=(e<=3.35)&(loss<=22)
        for name,mask in zip(['LOW','HIGH'],[f&(h<5)&(u<1.1)&(b>1)&(b<20),f&(b>52)&(h>32)&(u>2.65)]):
            ii=np.where(mask)[0];g[name]=sr[ii[np.argmin(loss[ii])]]
        assert [g[k]['key'] for k in ['LOW','HIGH']]==['S1-13006','S1-05483']
        # One pre-existing, broad Sobol design. Do not select points on their
        # quality of fit to experimental data. Withhold the generator records.
        sr=sorted([r for r in sr if r['key'] not in [g[k]['key'] for k in g]],key=lambda r:r['key'])
        np.savez_compressed('bank.npz',x=np.array([r['integrated'] for r in sr]),p=np.array([r['p'] for r in sr]))
        return g
def check_g(g):
    out={}
    for name in ['BASE','C00327','LOW','HIGH']:
        row=g[name];t=np.array(row['theta']);x=integrated(t);p=fitp(t)
        assert np.max(abs(p-row['p']))<1e-10
        # Change alpha without changing the four generator products.
        tests={str(a):float(np.max(abs(fitp(start_from_scales(*x,a))-p))) for a in [.05,.25,.5,.75,.95]}
        assert max(tests.values())<1.e-10
        def jac(b,eps):
            n=len(b)
            return np.array([(fitp(b*np.exp(q))-fitp(b*np.exp(-q)))/(2*eps) for q in eps*np.eye(n)]).T
        jj=jac(t,1e-5);r=np.linalg.svd(jj,compute_uv=False)
        jj4=jj[:,:4];s=np.linalg.svd(jj4,compute_uv=False)
        rhs=np.array([t[4]/(1-t[4])]*2+[-1.,-1.,1.])
        diag=check(t,C,p)
        out[name]=dict(key=row['key'],theta=list(t),effective=list(products(t)),integrated=list(x),p=list(p),
            alpha_invariance_abs_differences=tests,jac_log_5_svd=r.tolist(),jac_log_4_svd=s.tolist(),
            log_null_residual=float(np.linalg.norm(jj@rhs)),sparse_check=diag['max_delta'])
        print(name,products(t),r,s,max(tests.values()),flush=True)
    Path('generators.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':check_g(read_archive(sys.argv[1]))
