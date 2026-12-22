"""Column convention for the three-rate classical comparator."""
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm, expm_frechet
from scipy.special import rel_entr

HERE = Path(__file__).resolve().parent
T = .120
X = np.arange(-20,21)
PSI = np.exp(-.25*(X/20.)**2)
PSI /= np.linalg.norm(PSI)
P0 = PSI**2
W = (X>0).astype(float)+.5*(X==0)

def transitions(delta, rates):
    q = np.zeros((41,41))
    for j,k in enumerate(np.arange(41)+delta):
        if 0<=k<41 and k!=j:
            q[k,j]=rates[j]
            q[j,j]=-rates[j]
    return q

U = transitions(np.ones_like(X),np.ones(41))
D = transitions(-np.ones_like(X),np.ones(41))
R = transitions(-np.sign(X),abs(X))
BM, BD = (U-D)/2, (U+D)/2

def generator(c,m,d,lam):
    if not (c>=0 and 0<=m<=d and lam>=0):
        raise ValueError('invalid generator parameters')
    return (c*(d+m)/2)*U+(c*(d-m)/2)*D+lam*R

def singles(c,params):
    return np.array([W@expm(T*generator(v,*params))@P0 for v in c])

def score(y,p):
    if not np.all((0<p)&(p<1)):
        return 1e6
    return float(1000*np.sum(rel_entr(y,p)+rel_entr(1-y,1-p)))

def jacobian(c,params):
    out=[]
    for v in c:
        a=T*generator(v,*params)
        out.append([W@expm_frechet(a,T*b,compute_expm=False)@P0 for b in (v*BM,v*BD,R)])
    return np.array(out)

def digest(p):
    return sha256(Path(p).read_bytes()).hexdigest()

def write(path,record):
    with Path(path).open('x') as stream:
        json.dump(record,stream,indent=2,allow_nan=False)
        stream.write('\n')
