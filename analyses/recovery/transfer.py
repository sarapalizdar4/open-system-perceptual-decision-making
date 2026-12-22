"""Predict two-pulse choices only after checking the freeze. No empirical double data."""
import ctypes as ct, numpy as np, json,subprocess,csv,os,hashlib
from pathlib import Path
from multiprocessing import Pool
def verified():
    for line in Path('frozen.sha256').read_text().splitlines():
        h,f=line.split()
        assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==h
def init():
    global seq
    seq=ct.CDLL(str(Path('sequence.so').resolve())).sequence
    seq.argtypes=[ct.c_double]*5+[np.ctypeslib.ndpointer(np.float64,1,flags='C_CONTIGUOUS')]
    seq.restype=None
def propagate(r):
    y=np.zeros(9)
    seq(*r['theta'],y)
    assert np.all((y>=0)&(y<=1))
    err=np.max(abs(np.array(r['p'][:3])-y[:3]))
    assert err<1.e-10
    p=y[3:]
    return (r['id'],*p,*(100*(p[::2]-p[1::2])),err)
if __name__=='__main__':
    verified()
    fr=json.load(open('frozen.json'));gg=json.load(open('generators.json'))
    rows=[dict(v,id=k) for k,v in gg.items()]+fr
    # Retain all preselected solver endpoints for diagnostic comparisons only.
    for name in ['multistart','polished']:
        for row in map(json.loads,open(name+'.jsonl')):
            rows.extend([dict(v,id=f"{name}-{row['id']}-{i}") for i,v in enumerate(row['fits'])])
    rows.extend([dict(r['best'],id='expected-'+r['name']) for r in map(json.loads,open('controls.jsonl'))])
    with Pool(8,initializer=init) as pool, open('predictions.tmp','w') as f:
        writer=csv.writer(f)
        writer.writerow(['id','ws1','sw1','ws2','sw2','ws3','sw3','R1','R2','R3','first_max_discrepancy'])
        for i,row in enumerate(pool.imap(propagate,rows,chunksize=4)):
            writer.writerow(row)
    verified()
    assert len(rows)==i+1
    os.replace('predictions.tmp','predictions.csv')
    print('prediction rows',len(rows),flush=True)
