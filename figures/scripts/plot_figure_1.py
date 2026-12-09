"""Redraw Figure 1 from retained aggregate numerical results."""
from pathlib import Path
import argparse,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
def read_csv(path):
 with path.open(newline='') as f:return list(csv.DictReader(f))
def save(fig,stem):
 stem.parent.mkdir(parents=True,exist_ok=True)
 for ext,dpi in [('png',300),('tiff',600),('pdf',300),('svg',300)]:
  kw={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
  fig.savefig(stem.with_suffix('.'+ext),dpi=dpi,bbox_inches='tight',facecolor='white',**kw)
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--data-dir',type=Path,default=ROOT/'data');p.add_argument('--output-dir',type=Path,default=ROOT/'rendered_figures');a=p.parse_args()
 events=sorted(read_csv(a.data_dir/'event_study.csv'),key=lambda r:int(r['k']))
 trends=sorted(read_csv(a.data_dir/'trajectories_and_support.csv'),key=lambda r:int(r['event_time']))
 if [int(r['k']) for r in events]!=list(range(-4,5)):raise ValueError('Expected event years -4 through 4.')
 if [int(r['event_time']) for r in trends]!=list(range(-4,5)):raise ValueError('Expected trajectory years -4 through 4.')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelsize':11,'axes.linewidth':1,'xtick.major.width':1,'ytick.major.width':1,'svg.fonttype':'none','pdf.fonttype':42})
 fig,axes=plt.subplots(1,2,figsize=(9.2,3.9),layout='constrained')
 x=[int(r['k']) for r in events];y=[float(r['estimate']) for r in events]
 lo=[float(r['ci_low']) for r in events];hi=[float(r['ci_high']) for r in events]
 if any(not l<=v<=h for l,v,h in zip(lo,y,hi)):raise ValueError('Invalid confidence bounds.')
 axes[0].errorbar(x,y,yerr=[[v-l for v,l in zip(y,lo)],[h-v for h,v in zip(hi,y)]],fmt='o',color='black',markersize=4.5,elinewidth=1,capsize=2)
 axes[0].axhline(0,color='0.6',lw=.8)
 axes[0].set(ylabel='Adjusted difference (points)',ylim=(-11.8,21.3),yticks=[-10,-5,0,5,10,15,20])
 tx=[int(r['event_time']) for r in trends]
 axes[1].plot(tx,[float(r['acquired_weighted_mean']) for r in trends],'-o',color='black',lw=1,markersize=4.5,label='Acquired')
 axes[1].plot(tx,[float(r['comparison_weighted_mean']) for r in trends],'-s',color='0.55',lw=1,markersize=4.5,label='Comparison')
 axes[1].set(ylabel='MIPS final score (points)',ylim=(75.25,88.4),yticks=[76,78,80,82,84,86,88])
 axes[1].legend(loc='upper left',frameon=False,fontsize=10)
 for label,ax in zip(['A','B'],axes):
  ax.set(xlabel='Years relative to acquisition',xticks=list(range(-4,5)),xlim=(-4.4,4.4))
  ax.spines[['top','right']].set_visible(False)
  ax.text(-.18,1.04,label,transform=ax.transAxes,weight='bold',fontsize=12,va='bottom')
 save(fig,a.output_dir/'Figure_1');plt.close(fig)
 print('Figure 1: 9 event-year estimates and 18 trajectory means rendered.')
if __name__=='__main__':main()
