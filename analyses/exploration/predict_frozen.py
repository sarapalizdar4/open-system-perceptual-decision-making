"""Open only the signed-off single candidate file. No access to observed double accuracies."""
import hashlib,ctypes as ct, csv,json,os
from pathlib import Path
import numpy as np
from multiprocessing import Pool
def verified():
    data=Path('frozen.json').read_bytes()
    assert hashlib.sha256(data).hexdigest()==json.load(open('manifest.json'))['sha256']
    return json.loads(data)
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
    return (r['id'],*y[3:],err)
if __name__=='__main__':
    frozen=verified()
    with Pool(8,initializer=init) as pool, open('double.tmp','w') as f:
        writer=csv.writer(f)
        writer.writerow(['id','ws1','sw1','ws2','sw2','ws3','sw3','first_max_discrepancy'])
        for i,row in enumerate(pool.imap(propagate,frozen,chunksize=8)):
            writer.writerow(row)
            if (i+1)%1000==0:print(i+1,flush=True)
    assert len(verified())==i+1
    os.replace('double.tmp','double.csv')
