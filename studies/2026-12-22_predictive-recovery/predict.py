"""All predictions are saved and hashed before any test counts are read."""
from experiment import *
from freeze import read_freeze

def predict(out):
    fits=read_freeze(out)
    check([r['id'] for r in fits]==list(range(64)),'fit IDs')
    preds=[dict(id=i) for i in range(64)]
    for m in MODELS:
        with tempfile.TemporaryDirectory() as td:
            tmp=Path(td)
            stage_inputs(m,TRANSFER_SOURCES,tmp)
            shutil.copyfile(HERE/'predict_worker.py',tmp/'predict_worker.py')
            if m=='BASE':call([sys.executable,'make_sequence.py'],tmp)
            save(tmp/'estimates.json',dict(m=m,orders=ORDERS,records=[r[m] for r in fits]))
            call([sys.executable,'predict_worker.py'],tmp)
            for record,r in zip(preds,load(tmp/'outputs.json'),strict=True):record[m]=r
        print(m,'failed predictions',[r['id'] for r in preds if r[m]['error']])
    check(read_freeze(out)==fits,'freeze changed')
    sources=[source(m)/k for m in MODELS for k in TRANSFER_SOURCES[m]]
    sources+=[HERE/'predict.py',HERE/'predict_worker.py']
    save(out/'predictions.json',dict(fit_hash=digest(out/'freeze.json'),orders=ORDERS,
                                   transfer_sources=manifest(sources),predictions=preds))
    save(out/'prediction_hash.json',{'predictions.json':digest(out/'predictions.json')})
    print('predictions',digest(out/'predictions.json'))
if __name__=='__main__':predict(Path(sys.argv[1]).resolve())
