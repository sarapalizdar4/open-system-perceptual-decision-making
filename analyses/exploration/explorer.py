"""Build the standalone browser for recorded predictions. No simulation or selection."""
import csv, json, os, struct, gzip, base64
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
def read(file):
    with open(file,newline='') as f: yield from csv.DictReader(f)
levels=['3.2','6.4','12.8','25.6','51.2']
orders=['3.2_6.4','6.4_3.2','3.2_12.8','12.8_3.2','6.4_12.8','12.8_6.4']
fields=['rmse','loss','double_RMSE','double_max','effect_RMSE']+['delta_'+q for q in orders[::2]]+['single_'+q for q in levels]+orders+['mu_Q','D_Q','mu_M','D_M','alpha','single_MAE','single_R2']
flags=['peak','rank','signs_peak','match']
data=bytearray()
for i,r in enumerate(read('candidates.csv')):
    assert r['id']==(f'C{i:05d}' if i else 'BASE')
    mask=sum(2**j for j,k in enumerate(flags) if r[k]=='True')
    data.extend(struct.pack('<27d',*[float(r[k]) for k in fields],mask))
single=[float(q['digitized_Kiani_2A_accuracy_pct']) for q in read('single_points.csv')]
double=[float(q['correct_pct']) for q in read('kiani_fig3.csv')]
obs=[a-b for a,b in zip(double[::2],double[1::2])]+single+double
picks={**json.load(open('picks.json')),**json.load(open('examples.json'))}
# Group bytes of equal significance to improve compression without rounding.
packed=b''.join(data[j::8] for j in range(8))
b64=base64.b64encode(gzip.compress(packed,compresslevel=5,mtime=0)).decode()
template=Path('explorer_template.html').read_text()
result=template.replace('@@OBS@@',json.dumps(obs)).replace('@@PICKS@@',json.dumps(picks)).replace('@@SIZE@@',str(i+1)).replace('@@DATA@@',b64)
Path('Kiani_Explorer.html').write_text(result)
print(i+1,len(result))
