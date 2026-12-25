import itertools,json,pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.stats import binom
from astrotrack.stack_planner import snr
def main():
    rng=np.random.default_rng(231)
    counts=[]
    for n,p,conf,burst in itertools.product((10,30,100),(.7,.95),(.9,.95),(0,3)):
        k=max(0,int(binom.ppf(1-conf,n,p))-burst)
        x=np.maximum(0,rng.binomial(n,p,20000)-burst)
        coverage=float(np.mean(x>=k))
        counts.append(dict(n=n,p=p,confidence=conf,burst=burst,lower=k,empirical_coverage=coverage))
    assert all(r['empirical_coverage']>=r['confidence']-.012 for r in counts)
    noise=[]
    source,sky,dark,read=2.,20.,.2,8.
    for n,t,nr in itertools.product((5,30),(5.,60.,140.),(0.,1.)):
        variance=read**2*n
        samples=rng.poisson(n*t*(source+sky+dark),30000).astype(float)+rng.normal(0,np.sqrt(variance),30000)
        if nr:samples-=rng.poisson(n*t*dark*nr,30000)/nr+rng.normal(0,np.sqrt(variance)/nr,30000)
        empirical=float(n*t*source/np.std(samples,ddof=1));expected=snr(n,t,source,sky,dark,read,nr)
        noise.append(dict(n=n,t=t,nr_ratio=nr,empirical_snr=empirical,model_snr=expected,relative_error=abs(empirical/expected-1)))
    assert max(r['relative_error'] for r in noise)<.025
    # Highly correlated all-good/all-bad case has same marginal p, but
    # conditional binomial bound is invalid; record explicit counterexample.
    p=.9;n=100;conf=.95;k=int(binom.ppf(1-conf,n,p))
    correlated=np.where(rng.random(20000)<p,n,0)
    counter=dict(p=p,n=n,confidence=conf,iid_lower=k,correlated_coverage=float(np.mean(correlated>=k)))
    pathlib.Path('results/M2-31-count-check.json').write_text(json.dumps(dict(counts=counts,noise=noise,correlated_counterexample=counter),separators=(',',':'),allow_nan=False)+'\n')
    print('count cases',len(counts),'min coverage minus confidence',min(r['empirical_coverage']-r['confidence'] for r in counts),'noise cases',len(noise),'max error',max(r['relative_error'] for r in noise),'correlated counterexample',counter)
if __name__=='__main__':main()
