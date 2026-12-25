"""Render the actual synthetic inputs/outputs from M2-30 seed17 mixed run."""
import pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scripts.run_stacking_matrix import catalog,render
from astrotrack.stacking import process
def main():
    seed=17;rng=np.random.default_rng(seed+10);p,flux=catalog(seed)
    kinds=['good']*16;kinds[4]='trail';kinds[7]='defocus';kinds[10]='cloud';kinds[13]='cosmic'
    data=[]
    for i,k in enumerate(kinds):
        a=0 if i==0 else np.radians(rng.uniform(-2.2,2.2))
        shift=np.zeros(2) if i==0 else rng.uniform(-18,18,2)
        data.append(render(p,flux,seed*100+i,a,shift,k))
    stack,n,rows=process(data)
    valid=[i for i,r in enumerate(rows) if r['status']=='registered']
    ref=data[0]-np.median(data[0]);naive=np.mean([data[i]-np.median(data[i]) for i in valid],axis=0)
    images=[ref,naive,stack];titles=['A   Single frame',f'B   {len(valid)} frames, no alignment',f'C   {len(valid)} frames, aligned + clipped mean']
    # Same linear intensity transformation for all panes. No generative image
    # model, no synthetic features added during presentation.
    def display(a):return np.arcsinh(np.maximum(a+8,0)/12)/np.arcsinh(220/12)
    fig,axes=plt.subplots(2,3,figsize=(14.4,8.5),facecolor='#101722',gridspec_kw={'height_ratios':[1,1]})
    for i,(im,title) in enumerate(zip(images,titles)):
        for j,region in enumerate((im,im[125:245,180:340])):
            ax=axes[j,i];ax.imshow(display(region),cmap='gray',vmin=0,vmax=1,interpolation='nearest');ax.set_xticks([]);ax.set_yticks([])
            for sp in ax.spines.values():sp.set_edgecolor('#7c8b9d')
            if j==0:ax.set_title(title,color='white',fontsize=12,fontweight='bold',pad=8)
            else:ax.set_title('Same region • enlarged',color='#cad6e9',fontsize=10,pad=5)
    fig.suptitle('AstroTrack M2-30 | Synthetic star-field simulation',fontsize=18,color='white',fontweight='bold',y=.984)
    fig.text(.5,.935,'Identical display stretch • identical accepted frames in B and C • not a camera photograph',ha='center',color='#c5d4e8',fontsize=12)
    fig.text(.5,.025,'A: one noisy subframe   |   B: star drift smears unregistered mean   |   C: aligned and quality-screened result',ha='center',color='#e4eaf4',fontsize=12)
    fig.subplots_adjust(left=.035,right=.965,top=.89,bottom=.075,hspace=.14,wspace=.035)
    fig.savefig('M2-30-stack-comparison.png',dpi=145,facecolor=fig.get_facecolor());plt.close(fig)
    print('accepted',len(valid))
if __name__=='__main__':main()
