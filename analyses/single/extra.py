"""Prespecified subsets from a broader Sobol screen. Every local fit varies all five parameters."""
import json
from optimize import execute
def tasks():
    ranked=sorted(map(json.loads,open('screen.jsonl')),key=lambda r:r['score'])
    subsets=[(lambda b,h,v,u:u<.25,12),(lambda b,h,v,u:b>34,4),
             (lambda b,h,v,u:h>40,4),(lambda b,h,v,u:True,4)]
    seen=set()
    for where,count in subsets:
        for r in ranked:
            if r['i'] not in seen and where(*r['integrated']):
                seen.add(r['i'])
                yield (64+r['i'],r['theta'],720,.65)
                count-=1
                if count==0:break
if __name__=='__main__':
    execute(list(tasks()),'extra',workers=5)
