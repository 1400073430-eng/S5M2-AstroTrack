import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from astrotrack.stack_planner import optimize
def load(f,d,roi):
    if f==500:
        p=pathlib.Path('results/M2-26-500-detail.json')
        raw=json.loads(p.read_text());rows=[dict(zip(raw['columns'],r)) for r in raw['rows']]
        # M2-26 omitted population SNR metrics; retain strict gate only.
        return [r for r in rows if r['dec']==d and r['roi']==roi and r['method']=='midpoint_minimax']
    raw=json.loads(pathlib.Path(f'results/M2-29-{f}.json').read_text())
    rows=[dict(zip(raw['columns'],r)) for r in raw['rows']]
    return [r for r in rows if r['dec']==d and r['roi']==roi]
def main():
    rows=[];cases=[(f,d,r) for f,d,r in itertools.product((24,50,100,200),(0,45,90),(.5,1.))]+[(500,d,r) for d,r in itertools.product((0,30,75,90),(.5,1.))]
    for f,d,roi in cases:
        cs=load(f,d,roi);assert cs,(f,d,roi)
        for wall,sky,p,(mode,tr,ratio) in itertools.product((600,1800,3600),(2.,20.),(.95,.7),
          (('efc','timelapse',0.),('efc','timelapse',1.),('efc','bulb_candidate',0.),('electronic','timelapse',0.))):
            out=optimize(cs,wall_s=wall,shutter=mode,trigger=tr,nr_ratio=ratio,accept_probability=p,sky_rate=sky,roi_fraction=roi)
            rows.append(dict(focal=f,dec=d,**out))
    summary=[]
    for r in rows:
        a=r['longest_sharp_candidate'];b=r['best_lower_snr_candidate']
        z=dict(focal=r['focal'],dec=r['dec'],roi=r['roi_fraction'],wall=r['wall_s'],shutter=r['shutter'],trigger=r['trigger'],
               nr_ratio=r['assumptions']['nr_ratio'],sky=r['assumptions']['sky_rate'],acceptance=r['assumptions']['acceptance'],
               longest_s=a['seconds'] if a else None,best_s=b['seconds'] if b else None,
               best_lower_integration_s=b['total_integration_lower_s'] if b else None,best_lower_snr=b['lower_snr'] if b else None,
               best_attempted=b['attempted'] if b else None,best_accepted_lower=b['accepted_lower'] if b else None,
               longest_lower_snr=a['lower_snr'] if a else None)
        summary.append(z)
    print('plans',len(rows),'admissible',sum(r['best_s'] is not None for r in summary),'differ',sum(r['best_s']!=r['longest_s'] for r in summary))
    # Compact per-focal data and representative detailed schedules.
    for f in (24,50,100,200,500):
        s=[r for r in summary if r['focal']==f];cols=list(s[0])
        pathlib.Path(f'results/M2-31-{f}.json').write_text(json.dumps(dict(columns=cols,rows=[[r[k] for k in cols] for r in s]),separators=(',',':'),allow_nan=False)+'\n')
    chosen=[r for r in rows if r['focal']==24 and r['dec']==0 and r['roi_fraction']==.5 and r['wall_s']==1800 and r['assumptions']['sky_rate']==20 and r['assumptions']['acceptance']==.95]
    pathlib.Path('results/M2-31.json').write_text(json.dumps(dict(plans=len(rows),admissible=sum(r['best_s'] is not None for r in summary),different_longest_best=sum(r['best_s']!=r['longest_s'] for r in summary),representative=chosen),separators=(',',':'),allow_nan=False)+'\n')
    pathlib.Path('evidence/M2-31-example.json').write_text(json.dumps(load(24,0,.5),separators=(',',':'),allow_nan=False)+'\n')
if __name__=='__main__':main()
