"""Screen for additional minima, including very weak dissipation and strongly coherent evolution."""
import numpy as np
from scipy.stats import qmc
from multiprocessing import Pool
from model import start_from_scales,fitp,integrated,loss
import json

def make_samples():
    for i,x in enumerate(qmc.Sobol(5,scramble=True,seed=12041).random_base2(11)):
        b=.01*7800**x[0]
        h=.07*2000**x[1]
        a=.03+.94*x[4]
        if i<1024:
            v=.0001*(8500**x[2])
            u=v/(.075+.925*x[3])
        else:
            v=.22+.48*x[2]
            u=v/(.08+.92*x[3])
        yield (i,start_from_scales(b,h,v,u,a))

def trial(args):
    i,t=args
    p=fitp(t,tol=5.e-15)
    return dict(i=i,theta=t.tolist(),integrated=integrated(t).tolist(),score=loss(p),p=p.tolist())
if __name__=='__main__':
    with Pool(3) as pool,open('screen.jsonl','w') as f:
        for record in pool.imap_unordered(trial,make_samples(),chunksize=4):
            print(json.dumps(record),file=f,flush=True)
