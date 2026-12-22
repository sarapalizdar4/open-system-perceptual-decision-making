"""Run each archived procedure in a disposable, single-only working directory."""
from experiment import *
def train(out,model):
    check(model in MODELS,'model')
    check(not (out/'freeze.json').exists(),'frozen')
    log=out/(model+'_search.jsonl')
    check(not log.exists(),'search already run')
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        stage_inputs(model,TRAIN_SOURCES,tmp)
        shutil.copyfile(HERE/'worker.py',tmp/'worker.py')
        shutil.copyfile(out/'singles.json',tmp/'singles.json')
        if model=='BASE':
            call(['sh','build.sh'],tmp)
            call([sys.executable,'fast_build.py'],tmp)
        call([sys.executable,'worker.py',model,str(log)],tmp)
    log.chmod(0o444)
if __name__=='__main__':train(Path(sys.argv[1]).resolve(),sys.argv[2])
