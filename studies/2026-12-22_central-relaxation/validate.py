"""Independent uniformization check of the same frozen Markov generator."""
import csv, json, math
from pathlib import Path
import numpy as np
from model import HERE, digest
from test_freeze import verify

def independent_step(p, c, params):
    # Build jump probabilities from individual source states, using a row convention.
    m,d,lam=params
    rates=np.zeros((41,41))
    for j in range(41):
        if j<40:
            rates[j,j+1]=c*(d+m)/2+lam*max(0,20-j)
        if j>0:
            rates[j,j-1]=c*(d-m)/2+lam*max(0,j-20)
    exit_rate=rates.sum(1)
    nu=float(exit_rate.max())
    P=rates/nu+np.diag(1-exit_rate/nu)
    assert np.min(P)>=0
    np.testing.assert_allclose(P.sum(1),1,rtol=0,atol=1e-14)
    # e^(TQ) as a Poisson mixture of stochastic matrix powers.
    mu=.120*nu
    weight=math.exp(-mu)
    result=weight*p
    for k in range(1,1000):
        weight*=mu/k
        p=p@P
        result+=weight*p
        if k>mu and weight<1e-18:
            break
    else:
        raise ArithmeticError('Poisson series did not converge')
    assert abs(result.sum()-1)<1e-12 and min(result)>=0
    return result

def validate():
    out=HERE/'results'
    fit=verify()
    saved=json.loads((out/'markov_prediction.json').read_text())
    assert digest(out/'frozen.json')==saved['fit_sha256']
    def predict(levels):
        p=np.exp(-.5*np.linspace(-1,1,41)**2)
        p/=p.sum()
        for v in levels:
            p=independent_step(p,v,fit['params'])
        return p[21:].sum()+p[20]/2
    s=max(abs(predict([c])-v) for c,v in zip(fit['coherence_pct'],fit['fitted'],strict=True))
    d=max(abs(predict(pair)-v/100) for pair,v in zip(saved['orders'],saved['accuracy_pct'],strict=True))
    assert max(s,d)<1e-12
    def rows(name):
        with (out/(name+'.csv')).open() as fp:return list(csv.DictReader(fp))
    acc,contrasts,metrics=map(rows,('orders','recency','metrics'))
    assert len(acc)==6 and len(contrasts)==3 and len(metrics)==3
    for model in ['Kiani_pooled','Markov','BASE','C00327_exploratory']:
        for k,r in enumerate(contrasts):
            value=float(acc[2*k][model])-float(acc[2*k+1][model])
            assert abs(float(r[model])-value)<1e-11
    for r in metrics:
        k=r['model']
        rmse=math.sqrt(sum((float(x[k])-float(x['Kiani_pooled']))**2 for x in acc)/6)
        assert abs(float(r['double_RMSE_pp'])-rmse)<1e-11
    return dict(max_single_abs_fraction=s,max_double_abs_fraction=d,
                method='Independent row-stochastic Poisson uniformization on the frozen coefficients')

if __name__=='__main__':print(json.dumps(validate(),indent=2))
