from refine import polish,Pool,json
if __name__=='__main__':
    base=list(map(json.loads,open('refits.jsonl')))
    assert len(base)==33
    todo=sorted((r for r in base if not r['success']),key=lambda r:r['i'])
    with Pool(4) as pool,open('polished.jsonl','w') as f:
        for record in pool.imap_unordered(polish,todo):
            print(json.dumps(record),file=f,flush=True)
