"""Extract already frozen comparator rows. No fit or model selection."""
from pathlib import Path
import csv, io, json, hashlib, zipfile, sys
def extract(src):
    chosen=['BASE','C00327']
    with zipfile.ZipFile(src) as z:
        def read(name):return z.read('Kiani_Frozen_Analysis/'+name)
        def rows(name):return csv.DictReader(io.StringIO(read(name).decode()))
        for name in ['reference.py','single.cpp','build.sh','model.py','single_points.csv']:
            assert read(name)==Path(name).read_bytes()
        manifest=json.loads(read('manifest.json'))
        frozen=read('frozen.json')
        assert hashlib.sha256(frozen).hexdigest()==manifest['sha256']
        archived={r['id']:r for r in json.loads(frozen) if r['id'] in chosen}
        assert archived['BASE']['theta']==json.loads(read('summary.json'))['selected_run']['theta']
        assert json.loads(read('examples.json'))['middle']=='C00327'
        for r in rows('double.csv'):
            if r['id'] in chosen:
                archived[r['id']]['double']=[float(r[k]) for k in ['ws1','sw1','ws2','sw2','ws3','sw3']]
        Path('kiani_fig3.csv').write_bytes(read('kiani_fig3.csv'))
        Path('archived_full_models.json').write_text(json.dumps(archived,indent=2))
if __name__=='__main__':extract(sys.argv[1])
