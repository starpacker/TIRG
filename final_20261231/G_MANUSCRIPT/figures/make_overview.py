"""Illustrates exact inequality statements and archived deterministic M2 checks.
No fabricated critical scaling or trajectories."""
from pathlib import Path
import json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
R=Path(__file__).resolve().parents[2]
O=Path(__file__).resolve().parent
data=json.load(open(R/'E_M2_STATIC_FISHER_REPLAY/result.json'))['fine']['rows']
curv=json.load(open(R/'F_ANALYTIC_CHECKS/curvature_result.json'))['fine']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.hashsalt':'tirg-20261231-proof','svg.fonttype':'none'})
fig,axs=plt.subplots(2,2,figsize=(10.8,7.2),constrained_layout=True)
teal='#087E86'; purple='#6B4C9A'; navy='#17324D';gray='#64748B'
ax=axs[0,0];ax.axis('off')
ax.set_title('(a) Actual noncritical active field: theorem',loc='left',fontweight='bold')
for x,y,w,h,t,fc in [(.04,.57,.91,.29,'Full physical path entropy production\n$\\dot{S}>2.4\\times10^{-9}V$','#E5F1F1'),(.04,.085,.91,.29,'Finite noisy long-wave movie\n$I_C\\leq A(m/V)^\\eta,\\quad\\eta>0$','#F3EDF8')]:
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.012',facecolor=fc,edgecolor='none',transform=ax.transAxes))
    ax.text(x+.035,y+h/2,t,va='center',transform=ax.transAxes,fontsize=11,color=navy,linespacing=1.8)
ax.annotate('',xy=(.50,.385),xytext=(.50,.56),xycoords=ax.transAxes,arrowprops=dict(arrowstyle='-|>',lw=1.7,color=gray))
ax.text(.53,.465,'long-wave projection',transform=ax.transAxes,va='center',fontsize=9,color=gray)
ax.text(.045,.02,'Explicit noncritical window β≤0.00125, R≥10⁶; not a critical exponent.',transform=ax.transAxes,fontsize=8.5,color=gray)
ax=axs[0,1];ax.set_title('(b) Same-box R3: certified KL separation',loc='left',fontweight='bold')
A=50.166842;B=50.730700
ax.axvspan(A,B,color='#E5F1F1',alpha=.65)
ax.annotate('',xy=(49.75,1),xytext=(A,1),arrowprops=dict(arrowstyle='-|>',color=purple,lw=3))
ax.annotate('',xy=(51.15,0),xytext=(B,0),arrowprops=dict(arrowstyle='-|>',color=teal,lw=3))
ax.plot(A,1,'o',color=purple);ax.plot(B,0,'o',color=teal)
ax.text(A,1.18,'upper ≤ 50.166842',ha='center',color=purple,fontsize=9)
ax.text(B,.18,'lower ≥ 50.730700',ha='center',color=teal,fontsize=9)
ax.text((A+B)/2,.53,'gap ≥ 0.563858',ha='center',color=navy,fontsize=9)
ax.set(xlim=(49.65,51.25),ylim=(-.3,1.45),yticks=[0,1],yticklabels=['B','A'],xlabel='Five-frame marginal KL (μnat)')
ax.text(.02,-.25,'One-sided bounds; continuous active steady state.',transform=ax.transAxes,fontsize=8.5,color=gray)
ax=axs[1,0];ax.set_title('(c) Interacting M2: recovery coefficient',loc='left',fontweight='bold')
l=np.array([x['lam'] for x in data]);J=np.array([x['direct_current_kl_h2'] for x in data]);F=np.array([x['fisher_kl_h2'] for x in data])
ax.loglog(l,J,'o-',color=teal,label='Direct stationary current',lw=1.5,ms=5)
ax.loglog(l,F,'x',color=purple,label='Static Fisher identity',ms=7)
ax.loglog(l,J[0]*(l/l[0])**2,'--',color=gray,lw=1,label='Weak-gain quadratic guide')
ax.set(xlabel='Odd-channel gain λ',ylabel=r'$\lim_{h\to0} I/h^2$');ax.legend(loc='upper left',fontsize=8,frameon=False)
ax=axs[1,1];ax.set_title('(d) Hidden EPR from reversible even history',loc='left',fontweight='bold')
gg=np.array([x['g'] for x in curv]);actual=[x['hidden_epr_direct'] for x in curv];infer=[x['hidden_epr_from_even_curvature'] for x in curv]
order=np.argsort(gg)
xx=np.linspace(-.22,.32,200); scale=actual[list(gg).index(.2)]/.2**2
ax.plot(xx,scale*xx**2,'-',color=teal,lw=1.3,label='Exact quadratic dependence')
ax.plot(gg,actual,'o',color=teal,label='Direct full EPR')
ax.plot(gg,infer,'x',color=purple,ms=8,label='Even-covariance inference')
ax.text(.05,.49,'Observed even-history KL = 0 (exact)',transform=ax.transAxes,fontsize=8.5,color=gray)
ax.set(xlabel='Rotational drive g',ylabel='Total EPR rate');ax.legend(loc='upper left',fontsize=8,frameon=False)
fig.suptitle('Dissipation, observable time arrow, and model-based inference',fontsize=15,fontweight='bold')
fig.savefig(O/'overview.svg',metadata={'Date':None,'Creator':'TIRG deterministic figure script'})
fig.savefig(O/'overview.png',dpi=150,metadata={'Software':'TIRG deterministic figure script'})
