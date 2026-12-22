"""Audit the archived single-only selection rules and lock both estimates before transfer."""
from experiment import *
from scipy.special import rel_entr

def audit(s,row,model):
    a=row['attempts']
    w=row['winner']
    if w is None:
        check(bool(row['error']),'undocumented fit failure')
        return
    check(row['error'] is None,'error despite winner')
    if model=='BASE':
        check([v['alg'] for v in a[:4]]==['B','B','NM','TRF'],'BASE start schedule')
        low=min(r['D'] for r in a)
        chosen=min((r for r in a if r['D']<=low+1e-8),key=lambda r:(not r['ok'],r['D']))
        theta,ok,method=chosen['theta'],chosen['ok'],chosen['alg']
        check(chosen['p']==w['p'],'BASE single-pulse predictions')
        check(w['loss']==chosen['D']*500/N,'BASE loss')
    else:
        check(sum(v['stage'] in ('NM','error') for v in a)==88,'Markov start schedule')
        valid=[r for r in a if 'score' in r and np.isfinite(r['score'])]
        low=min(r['score'] for r in valid)
        chosen=min((r for r in valid if r['success'] and r['score']-low<=1e-7),
                   key=lambda r:(r['stage']=='refine',r['i']))
        theta,ok,method=chosen['params'],chosen['success'],chosen['stage']
        check(w['loss']==chosen['score'],'Markov loss')
    check(w['index']==a.index(chosen) and theta==w['theta'] and ok==w['converged'] and
          method==w['method'],'selection mismatch')
    y=np.array(s['hits'])/s['n']
    p=np.array(w['p'])
    check(p.shape==(5,) and np.all((0<p)&(p<1)),'invalid probability')
    loss=1000*np.sum(rel_entr(y,p)+rel_entr(1-y,1-p))
    check(abs(loss-w['loss'])<1e-8,'single-only likelihood')

def audit_logs(out,require_closed=False):
    singles=load(out/'singles.json')
    check(digest(out/'singles.json')==load(out/'generation.json')['singles.json'],'single hash')
    ids=list(range(64))
    check([x['id'] for x in singles]==ids and all(set(x)=={'id','n','hits'} and x['n']==N
          and len(x['hits'])==5 and all(0<=v<=N for v in x['hits']) for x in singles),'singles')
    locked=[dict(id=j) for j in ids]
    for m in MODELS:
        log=out/(m+'_search.jsonl')
        if require_closed:check(log.stat().st_mode & 0o222 == 0,'wait for completed search file '+m)
        recs=sorted(rows(log),key=lambda v:v['id'])
        check([v['id'] for v in recs]==ids,'incomplete search '+m)
        for j,r in enumerate(recs):
            audit(singles[j],r,m)
            locked[j][m]=r['winner']
    return locked

def freeze(out):
    locked=audit_logs(out,require_closed=True)
    sources=[HERE/n for n in ('experiment.py','PROTOCOL.md','generate.py','worker.py','train.py','freeze.py')]
    sources+=[source(m)/k for m in MODELS for k in TRAIN_SOURCES[m]]
    paths=['generation.json','singles.json','BASE_search.jsonl','Markov_search.jsonl']
    save(out/'freeze.json',dict(training_sources=manifest(sources),files={k:digest(out/k) for k in paths},
                               estimates=locked))
    save(out/'freeze_hash.json',{'freeze.json':digest(out/'freeze.json')})
    for m in MODELS:
        print(m,'missing',[r['id'] for r in locked if not r[m]],
              'finite without convergence',[r['id'] for r in locked if r[m] and not r[m]['converged']])
    print('freeze',digest(out/'freeze.json'))

def read_freeze(out):
    verify_hashes(load(out/'freeze_hash.json'),out)
    lock=load(out/'freeze.json')
    verify_hashes(lock['training_sources'])
    verify_hashes(lock['files'],out)
    return lock['estimates']
if __name__=='__main__':freeze(Path(sys.argv[1]).resolve())
