"""Fresh five-variable optimization using only the archived five single-pulse points."""
from optimize import execute,qmc,start_from_scales
import numpy as np, json
if __name__=='__main__':
    s=qmc.Sobol(5,scramble=True,seed=40937).random_base2(5)
    ts=[]
    for x in s:
        b=.05*1200**x[0]; h=.2*300**x[1]
        v=.29+.35*x[2]; u=v/(.13+.83*x[3]); a=.07+.85*x[4]
        ts.append(start_from_scales(b,h,v,u,a))
    ts.append(np.array(json.load(open('summary.json'))['selected_run']['theta']))
    execute([(i,t,925,1.) for i,t in enumerate(ts)],'refits',8)
