"""Post-freeze check using a larger budget for the independent single-only solver."""
from solver import *
from transfer import verified
from fit import execute
def extension(args):
    case, start, y, n, truth = args
    assert start['alg']=='NM'
    fit=local(y,n,start['initial'],start['theta'][-1],alg='NM',cap=900)
    assert fit['D'] <= start['D']+1e-7
    return dict(id=case,truth=truth,n=n,fit=fit,original_NM=start['D'])
if __name__=='__main__':
    verified()
    ds=json.load(open('datasets.json'));g=json.load(open('generators.json'))
    starts={r['id']:r['fits'][2] for r in map(json.loads,open('multistart.jsonl'))}
    args=[(q['name'],q['fits'][2],np.array(g[q['name']]['p']),3500,q['name']) for q in map(json.loads,open('controls.jsonl'))]
    args.extend([(z['id'],starts[z['id']],np.array(z['hits'])/z['n'],z['n'],z['generator']) for z in sorted(ds,key=lambda r:(r['rep'],r['id'])) if z['rep']<8])
    assert len(args)==68
    execute(extension,args,'extended_nm')
    verified()
