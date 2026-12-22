"""One 120 ms pulse from the same pure initial state for every stimulus."""
import ctypes as ct
from pathlib import Path
import numpy as np
from scipy.special import rel_entr
T=0.120
C=np.array([3.2,6.4,12.8,25.6,51.2])
# Observed marker centers only, figure 2A in the copy of Kiani et al. (2013).
Y=0.5+0.5*(453-np.array([388.5,387.,240.5,166.5,113.]))/(453-111.5)
NAMES=['mu_Q','sigma_Q_squared','mu_M','sigma_M_squared','alpha']
vec=np.ctypeslib.ndpointer(np.float64,1,flags='C_CONTIGUOUS')
_run=ct.CDLL(str(Path(__file__).resolve().with_name('propagator.so'))).evaluate
_run.argtypes=[ct.c_double]*5+[vec,ct.c_int,vec,ct.c_double]
_run.restype=None
def fitp(theta,c=C,tol=2e-16):
    c=np.ascontiguousarray(c,dtype=float)
    out=np.empty(len(c))
    _run(*theta,c,len(c),out,tol)
    return out
def products(theta):
    q,h,v,u,a=theta
    return np.array([(1-a)*q,(1-a)*h,a*v,a*u])
def integrated(theta):
    return products(theta)*[T,T,T/2,T/2]
def start_from_scales(b,h,v,u,a):
    # Used only for designing starts spanning similar dynamical scales at different alpha.
    return np.array([b/(T*(1-a)),h/(T*(1-a)),2*v/(T*a),2*u/(T*a),a])
def loss(p):
    if not np.all((0<p)&(p<1)):return 1e6
    return float(1000*np.sum(rel_entr(Y,p)+rel_entr(1-Y,1-p)))
