"""Cross-check prespecified transfers in the independent 1681 x 1681 sparse system."""
import json, csv,numpy as np
from audit import _propagate
from transfer import verified
from pathlib import Path
if __name__=='__main__':
    verified()
    rows=json.load(open('frozen.json'));gg=json.load(open('generators.json'))
    results={r['id']:r for r in csv.DictReader(open('predictions.csv'))}
    audit=[]
    for r in [dict(t,id=k) for k,t in gg.items()]+rows[:8]:
        six,five,diag=_propagate(r['theta'],True)
        values=results[str(r['id'])]
        diag.update(id=r['id'],max_single_error=float(max(abs(five-r['p']))),
                   max_double_error=float(max(abs(six-np.array([float(values[k]) for k in ['ws1','sw1','ws2','sw2','ws3','sw3']])))))
        assert diag['max_single_error']<1e-8 and diag['max_double_error']<1e-8
        audit.append(diag)
    Path('sparse_checks.json').write_text(json.dumps(audit,indent=2))
