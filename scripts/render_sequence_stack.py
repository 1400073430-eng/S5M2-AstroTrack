"""Actual synthetic clear-sky sequence render, not a photograph."""
import pathlib,sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scripts.run_sequence_stack import run
def main():
    r,m,stack,ref=run(17,'clear_tracking_errors')
    fig,axes=plt.subplots(1,3,figsize=(14,4.8),facecolor='#121922')
    def stretch(x):return np.arcsinh(np.maximum(x+.5,0)/.8)/np.arcsinh(15/.8)
    for ax,x,title in zip(axes[:2],(ref,stack),('A  Single 15s simulated frame','B  Aligned mixed-exposure stack')):
        ax.imshow(stretch(x),cmap='gray',vmin=0,vmax=1);ax.set_title(title,color='white');ax.set_xticks([]);ax.set_yticks([])
    m0=axes[2].imshow(m['integration_s'],cmap='viridis',vmin=0,vmax=r['accepted_seconds']);axes[2].set_title('C  Effective integration per pixel',color='white');axes[2].set_xticks([]);axes[2].set_yticks([])
    bar=fig.colorbar(m0,ax=axes[2],fraction=.046,pad=.04);bar.set_label('seconds',color='white');bar.ax.tick_params(colors='white')
    fig.suptitle('M2-32 | Clear-sky numerical simulation',color='white',fontsize=18,fontweight='bold',y=.98)
    fig.text(.5,.06,f'{r["accepted"]}/{r["total_frames"]} frames accepted  |  integration {r["accepted_seconds"]:.0f}s  |  elapsed {r["wall_s"]:.1f}s  |  no clouds simulated',ha='center',color='#d7e4f5',fontsize=12)
    fig.text(.5,.015,'Synthetic input and actual algorithm output - not a camera photograph',ha='center',color='#b9c8d7',fontsize=9)
    fig.subplots_adjust(left=.035,right=.96,top=.88,bottom=.15,wspace=.09)
    fig.savefig('M2-32-clear-sky-integration.png',dpi=150,facecolor=fig.get_facecolor());plt.close(fig)
    print(r['accepted_seconds'],r['coverage_fraction_90'])
if __name__=='__main__':main()
