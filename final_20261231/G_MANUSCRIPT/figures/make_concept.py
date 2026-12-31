"""Vector schematic of analytical results only; no synthetic data or fitted curves."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Circle
import numpy as np
from pathlib import Path
out=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'mathtext.fontset':'dejavusans','svg.fonttype':'none','pdf.fonttype':42})
fig=plt.figure(figsize=(11.6,5.2),facecolor='white')
gs=fig.add_gridspec(2,3,height_ratios=[1,0.11],left=.025,right=.985,top=.97,bottom=.025,wspace=.035,hspace=.04)
navy='#163143'; teal='#137F80'; amber='#CA7026'; muted='#566978'; pale='#EAF4F3'; pale2='#F9F1E7'; grey='#E6ECF0'
def panel(ax,letter,title):
 ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off')
 ax.add_patch(FancyBboxPatch((.015,.025),.97,.95,boxstyle='round,pad=.012,rounding_size=.025',facecolor='white',edgecolor='#CCD8DE',linewidth=.8))
 ax.text(.055,.93,letter,fontsize=14,weight='bold',color=navy,va='top')
 ax.text(.13,.925,title,fontsize=11.4,weight='bold',color=navy,va='top')
def box(ax,x,y,w,h,text,face,edge,fs=9,color=navy):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.01,rounding_size=.017',fc=face,ec=edge,lw=.9))
 ax.text(x+w/2,y+h/2,text,ha='center',va='center',fontsize=fs,color=color,linespacing=1.35)
def arrow(ax,x,y,x2,y2,c=muted):
 ax.add_patch(FancyArrowPatch((x,y),(x2,y2),arrowstyle='-|>',mutation_scale=11,color=c,lw=1.1))
a,b,c=[fig.add_subplot(gs[0,i]) for i in range(3)]
panel(a,'a','Driven scalar field')
# Illustrative field of dots, not data.
for i in range(7):
 for j in range(5):
  color=[ '#B7D8D5','#9CC8C5','#E6A86D','#EAC79D'][((3*i+5*j+i*j)%4)]
  a.add_patch(Circle((.14+i*.083,.815-j*.052),.018,fc=color,ec='none'))
a.add_patch(Rectangle((.20,.584),.375,.255,fc='none',ec=teal,lw=1.8,linestyle='--'))
a.text(.71,.725,'local\naverage',ha='center',va='center',color=teal,fontsize=9)
a.text(.48,.548,r'averaging radius $\ell\uparrow$',ha='center',va='center',fontsize=9,color=muted)
arrow(a,.5,.52,.5,.45)
box(a,.09,.335,.82,.11,'Gaussian comparator\nreversible covariance',pale,teal,9)
arrow(a,.5,.33,.5,.265)
box(a,.09,.13,.82,.125,r'$I_C\leq A\ell^{-\eta}\to0$'+'\n'+r'$\dot{\mathcal{S}}=\Theta(V)$',grey,muted,10)
a.text(.5,.073,'fixed physical frame times',ha='center',va='center',fontsize=8.3,color=muted)
panel(b,'b','Rotational interacting field')
# matched detector boxes, no convergence curve.
box(b,.075,.727,.85,.12,'Gaussian comparator\nactual dynamical covariance',pale,teal,9.2)
arrow(b,.5,.72,.5,.66)
b.text(.5,.625,'same equal-time covariance',ha='center',fontsize=9.2,color=muted,weight='medium')
b.text(.5,.578,'matched sensor count, gains and noise',ha='center',fontsize=8.1,color=muted)
box(b,.075,.365,.39,.17,'Reflection-even\n'+r'$C_0$'+'\nzero arrow',grey,muted,9)
box(b,.535,.365,.39,.17,'Orientation-sensitive\n'+r'$C_+$'+'\nnonzero arrow',pale2,amber,9)
arrow(b,.28,.36,.28,.28);arrow(b,.72,.36,.72,.28,amber)
box(b,.075,.13,.39,.135,r'$I_{C_0}=0$'+'\nall histories',grey,muted,10)
box(b,.535,.13,.39,.135,r'$I_{C_+}\geq c\lambda^2h^2$'+'\nuniform in volume',pale2,amber,9)
b.text(.5,.073,r'$\dot{\mathcal{S}}=\Theta(N)$ in both',ha='center',va='center',fontsize=8.7,color=muted)
panel(c,'c','Inference without an arrow')
box(c,.075,.73,.85,.12,'Known interacting model\nreversible noisy even record',grey,muted,9)
arrow(c,.5,.72,.5,.65)
box(c,.075,.50,.85,.145,'Time-even covariance curvature\n'+r'$C_U^{\prime\prime}(0^+)=(\Gamma^2-g^2)T\,\mathbb{E}H_{UU}$',pale,teal,9.0)
arrow(c,.5,.49,.5,.42)
box(c,.075,.27,.85,.14,'Identifies '+r'$g^2$'+' and entropy density\n'+r'$\dot{\mathcal{S}}_N/N=k_Ng^2$',pale,teal,9.5)
arrow(c,.5,.26,.5,.20)
box(c,.075,.08,.85,.11,r'$n=O(\varepsilon^{-2-4/p})$ independent records',pale2,amber,9.0)
ax=fig.add_subplot(gs[1,:]);ax.axis('off')
ax.text(.5,.72,'Analytical result schematic, not measured scaling curves. Both models are interacting noncritical families.',ha='center',va='center',fontsize=8.5,color=muted)
ax.text(.5,.2,'Direction discrimination and thermodynamic parameter inference are different tasks.',ha='center',va='center',fontsize=9.2,color=navy,weight='medium')
fig.savefig(out/'concept.svg',bbox_inches='tight',pad_inches=.03)
fig.savefig(out/'concept.pdf',bbox_inches='tight',pad_inches=.03)
fig.savefig(out/'concept.png',dpi=170,bbox_inches='tight',pad_inches=.03)
