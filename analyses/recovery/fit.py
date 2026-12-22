from solver import *
from multiprocessing import Pool
import time,sys
def execute(fn,rows,name):
    t=time.monotonic()
    with Pool(8) as pool,open(name+'.jsonl','x') as out:
        for i,r in enumerate(pool.imap_unordered(fn,rows)):
            print(json.dumps(r,allow_nan=False),file=out,flush=True)
            if (i+1)%16==0:print(i+1,round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':execute(solve,json.load(open('datasets.json')),'multistart')
