"""Recompute a sequence-level fallback policy on the saved M2-47 observations."""
import json
from pathlib import Path
import numpy as np

def compare(rows, method):
    keys=lambda x:(x['model'],x['focal'],x['seed'],x['weak'],x['fault'])
    full={keys(x):x for x in rows if x['method']=='full'}
    tile={keys(x):x for x in rows if x['method']==method}
    assert len(full)==len(tile)==16 and full.keys()==tile.keys()
    pairs=[(tile[k],full[k]) for k in full]
    selected=[a if a['status']=='feedback' else b for a,b in pairs]
    times=[t if a['status']=='feedback' else t+u for a,b in pairs for t,u in zip(a['frame_time_s'],b['frame_time_s'])]
    return dict(method=method,full_fallback_sequences=sum(a['status']!='feedback' for a,b in pairs),
                adopted=sum(x['status']=='feedback' for x in selected),
                selected_error_median=float(np.median([x['selected_error'] for x in selected])),
                estimated_frame_detection_median_s=float(np.median(times)),
                worse_vs_full=sum(x['selected_error']>b['selected_error']+.001 for x,(_,b) in zip(selected,pairs)),
                max_delta_vs_full=float(max(x['selected_error']-b['selected_error'] for x,(_,b) in zip(selected,pairs))))

if __name__=='__main__':
    r=json.loads(Path('results/M2-47-native-tiles.json').read_text())
    assert len(r['rows'])==48 and len(r['raw'])==3
    assert all(x['checks_ok'] for x in r['raw'])
    assert sum(x['ordinary_24mp_candidate'] for x in r['raw'])==2
    print(json.dumps([compare(r['rows'],m) for m in ('tile5','tile10')],indent=2))
