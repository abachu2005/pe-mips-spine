"""Redraw Supplementary Figure S1 from the displayed cohort counts."""
from pathlib import Path
import argparse,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
ROOT=Path(__file__).resolve().parents[1]
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--data-dir',type=Path,default=ROOT/'data');p.add_argument('--output-dir',type=Path,default=ROOT/'rendered_figures');a=p.parse_args()
 with (a.data_dir/'cohort_flow.csv').open(newline='') as f:n={r['key']:int(r['count']) for r in csv.DictReader(f)}
 assert n['spine_frame']==n['other_ownership_linked']+n['eligible_acquired']+n['comparison_pool']
 assert n['acquired_not_contributing']==n['acquired_no_post']+n['acquired_no_pre']
 assert n['eligible_acquired']==n['analytic_acquired']+n['acquired_not_contributing']
 assert n['comparison_pool']==n['analytic_comparison']+n['comparison_not_contributing']
 s=lambda k:f"{n[k]:,}"
 plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
 fig,ax=plt.subplots(figsize=(8.45,8.3));ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
 def box(x,y,w,h,t):
  ax.add_patch(Rectangle((x-w/2,y-h/2),w,h,fill=False,edgecolor='0.35',lw=1))
  ax.text(x,y,t,ha='center',va='center',fontsize=11,linespacing=1.15)
 def arrow(x,y1,y2):ax.annotate('',xy=(x,y2),xytext=(x,y1),arrowprops={'arrowstyle':'->','color':'0.4','lw':1})
 box(.5,.94,.43,.09,'Operative spine frame\n'+s('spine_frame')+' surgeons')
 box(.5,.78,.53,.10,'Other ownership-linked\n'+s('other_ownership_linked')+' excluded from comparison pool')
 ax.plot([.5,.5],[.895,.87],color='0.4',lw=1);ax.plot([.225,.775],[.87,.87],color='0.4',lw=1)
 for x in [.225,.775]:arrow(x,.87,.657)
 box(.225,.59,.41,.12,'Eligible acquired cohort\n'+s('eligible_acquired')+' surgeons\n'+s('eligible_acquired_parents')+' parent organizations')
 box(.775,.59,.37,.12,'Comparison pool\n'+s('comparison_pool')+' surgeons')
 arrow(.225,.525,.435);arrow(.775,.525,.435)
 box(.225,.355,.41,.13,s('acquired_not_contributing')+' without an analyzable\nMIPS window\n'+s('acquired_no_post')+' no post; '+s('acquired_no_pre')+' no pre')
 box(.775,.355,.40,.13,s('comparison_not_contributing')+' not contributing\nto the analytic\ncomparison sample')
 arrow(.225,.285,.175);arrow(.775,.285,.175)
 box(.225,.105,.41,.13,'Primary acquired sample\n'+s('analytic_acquired')+' surgeons\n'+s('analytic_acquired_parents')+' parent organizations')
 box(.775,.105,.41,.13,'Primary comparison sample\n'+s('analytic_comparison')+' distinct surgeons\n'+s('analytic_comparison_units')+' surgeon-cohort units')
 a.output_dir.mkdir(parents=True,exist_ok=True)
 for ext,dpi in [('png',300),('tiff',600),('pdf',300),('svg',300)]:
  kw={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
  fig.savefig(a.output_dir/('Figure_S1.'+ext),dpi=dpi,bbox_inches='tight',pad_inches=.05,facecolor='white',**kw)
 plt.close(fig);print('Figure S1: all flow counts and arithmetic verified and rendered.')
if __name__=='__main__':main()
