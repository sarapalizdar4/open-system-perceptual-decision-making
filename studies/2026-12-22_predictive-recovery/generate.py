"""Single fixed 2 x 32 simulation. Training and test counts are stored separately."""
from experiment import *

def get_truths():
    a=load(FULL/'generators.json')['BASE']
    original=load(ROOT/'analyses/single/summary.json')
    check(a['theta']==original['selected_run']['theta'],'BASE vector')
    with (FULL/'predictions.csv').open() as f:
        z=next(r for r in csv.DictReader(f) if r['id']=='BASE')
    b=[float(z[k]) for k in ('ws1','sw1','ws2','sw2','ws3','sw3')]
    mk=load(MARK/'results/frozen.json')
    md=load(MARK/'results/markov_prediction.json')
    check(md['orders']==ORDERS and mk['coherence_pct']==C,'order')
    check(md['fit_sha256']==digest(MARK/'results/frozen.json'),'Markov freeze')
    check(original['physical_duration_s']==.12,'duration')
    check(len(a['p'])==len(mk['fitted'])==5,'singles')
    return {'BASE':dict(theta=a['theta'],singles=a['p'],doubles=b),
            'Markov':dict(theta=mk['params'],singles=mk['fitted'],doubles=[v/100 for v in md['accuracy_pct']])}

def generate(out):
    out.mkdir(parents=True,exist_ok=False)
    truths=get_truths()
    a=[];b=[];keys=[]
    for i in range(32):
        for g,model in enumerate(MODELS):
            j=2*i+g
            seed=[20261222,g,i]
            keys.append(dict(id=j,generator=model,rep=i,seed_single=seed+[0],seed_double=seed+[1]))
            for k,(dest,block) in enumerate([(a,'singles'),(b,'doubles')]):
                rng=np.random.Generator(np.random.PCG64(seed+[k]))
                dest.append(dict(id=j,n=N,hits=rng.binomial(N,truths[model][block]).tolist()))
    check(len(keys)==len(a)==len(b)==64,'sample size')
    save(out/'singles.json',a)
    save(out/'heldout.json',b)
    save(out/'design.json',dict(truths=truths,coherence_pct=C,orders=ORDERS,n=N,pulse_ms=120,
        gap_ms=0,simulation_assumption=True,seeds=keys))
    save(out/'generation.json',{k:digest(out/k) for k in ['singles.json','heldout.json','design.json']})
    print('Generated 64 datasets, 5 + 6 conditions, 350 synthetic choices per condition',flush=True)
if __name__=='__main__':generate(Path(sys.argv[1]).resolve())
