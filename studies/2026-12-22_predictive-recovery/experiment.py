"""Common definitions. No simulation or optimization on import."""
from pathlib import Path
import json, hashlib, csv, os, sys, shutil, tempfile, subprocess
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
FULL=ROOT/'analyses/recovery'
MARK=HERE.parent/'2026-12-22_central-relaxation'
C=[3.2,6.4,12.8,25.6,51.2]
ORDERS=[[3.2,6.4],[6.4,3.2],[3.2,12.8],[12.8,3.2],[6.4,12.8],[12.8,6.4]]
MODELS=['BASE','Markov']
N=350
TIE=1e-8
TRAIN_SOURCES={'BASE':['model.py','single.cpp','build.sh','fast_build.py','bank.npz','solver.py','fit.py','polish.py'],
               'Markov':['model.py','fit.py','single_inputs.json']}
TRANSFER_SOURCES={'BASE':['single.cpp','build.sh','make_sequence.py','transfer.py'],'Markov':['model.py']}
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
def check(ok,why):
    if not ok: raise ValueError(why)
def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):
    return json.loads(Path(p).read_text())
def save(p, data):
    with Path(p).open('x') as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write('\n')
    Path(p).chmod(0o444)
def rows(p):
    return [json.loads(v) for v in Path(p).read_text().splitlines()]
def source(model):
    return FULL if model=='BASE' else MARK
def manifest(paths):
    return {str(p.relative_to(ROOT)):digest(p) for p in paths}
def verify_hashes(d,base=ROOT):
    for name,value in d.items():
        check(digest(base/name)==value,'Hash mismatch: '+name)
def stage_inputs(model,sites,tmp):
    for name in sites[model]:
        shutil.copyfile(source(model)/name,tmp/name)
def call(args,wd):
    subprocess.run(args,cwd=wd,env=ENV,check=True)
