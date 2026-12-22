"""Five-dimensional, single-only exploration. Domains are in integrated coordinates.
The 5th coordinate changes alpha and rescales the physical rates; none are held fixed.
All screening uses only the five pre-existing single-pulse targets."""
from scipy.stats import qmc
import numpy as np
from model import fitp,loss,integrated,Y,start_from_scales
from multiprocessing import Pool
import json
def sample():
    for k,m in enumerate([13,14,13,13,13,13]):
        for i,(x,y,z,w,a) in enumerate(qmc.Sobol(5,scramble=True,seed=15473+k).random_base2(m)):
            if k==0: # broad, including small coherent contribution or high diffusion
                b=.015*(79/.015)**x; h=.07*(160/.07)**y
                v=.18+.69*z; u=v/(.05+.95*w)
            if k==1: # near the range of classical products in prior single-pulse runs
                b=.05+79.9*x; h=.05+58*y
                u=.91*3.85**w; v=.423+.05*(u-1.6)+.19*(z-.5)
            if k==2: # low and intermediate scale
                b=.02*2000**x; h=.08*275**y
                u=.285*5.9**w; v=min(u,.63)*(.52+.48*z)
            if k==3: # high-diffusion, small-drift, and intermediate solutions
                b=.01*7800**x; h=.25+97*y
                v=.28+.64*z; u=v/(.05+.94*w)
            if k==4: # small positive classical rates, full open-system model
                h=8*18**y; b=(9+42*x)/h
                u=.00001*4500**w; v=u*(.02+.98*z)
            if k==5: # general low-dissipation domain
                h=3*60**y; b=.055*115**x
                u=.00003*11000**w; v=u*(.02+.98*z)
            yield (f'S{k}-{i:05d}',start_from_scales(b,h,v,u,.04+.92*a))
def ev(task):
    key,t=task
    p=fitp(t)
    return dict(key=key,theta=list(t),integrated=list(integrated(t)),score=loss(p),p=list(p),rmse=float(100*np.mean((p-Y)**2)**.5))
def evaluate(tasks,name):
    with Pool(8) as pool, open(name+'.jsonl','w') as f:
        for i,r in enumerate(pool.imap_unordered(ev,tasks,chunksize=10)):
            print(json.dumps(r),file=f)
            if (i+1)%1024==0: f.flush();print(i+1,flush=True)
if __name__=='__main__':evaluate(sample(),'survey')
