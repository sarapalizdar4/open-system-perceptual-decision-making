"""Noise-free controls, independent starts under the same fit procedure."""
from polish import *
if __name__=='__main__':
    G=json.load(open('generators.json'))
    with open('controls.jsonl','x') as out:
        for i,k in enumerate(['BASE','C00327','LOW','HIGH']):
            p=np.array(G[k]['p']);n=3500
            row=dict(id=2000+i,n=n,hits=(p*n).tolist())
            starts=solve(row)['fits']
            full=starts+improve((row,starts))['fits']
            best=get_best(full)
            print(json.dumps(dict(name=k,fits=full,best=best)),file=out,flush=True)
            print(k,best['D'],np.array(best['x'])/fac,flush=True)
