"""Render reproducible generated arrays from run_offline_chain --preview."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def main():
    p=argparse.ArgumentParser();p.add_argument('--preview-dir',type=Path,default=Path('/tmp'));a=p.parse_args()
    fig,axs=plt.subplots(3,3,figsize=(12,10),facecolor='#121a26')
    for j,f in enumerate((24,200,500)):
        z=np.load(a.preview_dir/f'm233-preview-{f}.npz');sec=float(z['seconds'])
        ref=z['single']/sec;ref-=np.median(ref);stack=z['stack'];cov=z['coverage']
        def stretch(a):return np.arcsinh(np.maximum(a+.8,0)/1.0)/np.arcsinh(40)
        for k,x in enumerate((ref,stack)):
            axs[j,k].imshow(stretch(x),cmap='gray',vmin=0,vmax=1)
        axs[j,2].imshow(cov,cmap='viridis',vmin=0,vmax=6*sec)
        axs[j,0].set_ylabel(f'{f} mm | {sec:g}s x 6',color='white',fontsize=13)
        for ax in axs[j]:ax.set_xticks([]);ax.set_yticks([])
    for ax,title in zip(axs[0],('Single synthetic exposure','Registered 6-frame stack','Integration map (yellow = 6x exposure)')):
        ax.set_title(title,color='white',fontsize=12)
    fig.suptitle('M2-33 | Offline end-to-end star tracking and stacking',color='white',fontsize=17,fontweight='bold',y=.975)
    fig.text(.5,.025,'Same catalog, estimated pose, planned exposure, simulated tracking, quality-gated stack. Not camera photographs.',ha='center',color='#b6c8df',fontsize=10)
    fig.subplots_adjust(left=.08,right=.97,top=.91,bottom=.06,hspace=.08,wspace=.08)
    fig.savefig('M2-33-offline-chain.png',dpi=145,facecolor=fig.get_facecolor());plt.close(fig)
if __name__=='__main__':main()
