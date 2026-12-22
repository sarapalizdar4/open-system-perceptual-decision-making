"""Export single-only inputs from immutable project files. No sequences or comparators."""
from pathlib import Path
import csv, json
from hashlib import sha256
import numpy as np

HERE = Path(__file__).resolve().parent
S = HERE.parents[1] / 'analyses' / 'single'

def inputs():
    files = ['single_points.csv', 'starts.jsonl', 'extra.jsonl']
    with (S/files[0]).open() as stream:
        points = list(csv.DictReader(stream))
    levels = [float(r['coherence_pct']) for r in points]
    y = .5+.5*(453-np.array([388.5,387.,240.5,166.5,113.]))/(453-111.5)
    assert np.array_equal(100*y,[float(r['digitized_Kiani_2A_accuracy_pct']) for r in points])
    starts = []
    for file in files[1:]:
        for row in sorted(map(json.loads,(S/file).read_text().splitlines()),key=lambda row:row['i']):
            _,_,drift,diffusion,a = row['start']
            starts.append([row['i'],a*drift,a*diffusion])
    assert len(starts)==88
    return dict(c=levels,y=list(y),starts=starts,
                original_single_sha256={k:sha256((S/k).read_bytes()).hexdigest() for k in files})

if __name__ == '__main__':
    with (HERE/'single_inputs.json').open('x') as out:
        json.dump(inputs(),out,indent=2)
