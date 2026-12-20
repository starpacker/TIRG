"""Display only verified endpoints and lower bounds, no inferred scales."""
from pathlib import Path
import json
from decimal import Decimal, ROUND_FLOOR
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
from matplotlib.lines import Line2D

base = Path(__file__).resolve().parent
cert = json.loads((base/'certificate.json').read_bytes())
laws = json.loads((base/'transfer/results.json').read_bytes())['signed_outer_intervals']
ink = '#182637'
muted = '#44576b'
colors = {'A':'#006c72','B':'#b04a17'}
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':muted,
                     'xtick.color':muted,'ytick.color':ink,'font.size':10})
fig, (left,right) = plt.subplots(1,2,figsize=(12,4.9),gridspec_kw={'width_ratios':[1.5,1]})
fig.subplots_adjust(top=.78,left=.15,right=.97,bottom=.24,wspace=.31)
fig.text(.02,.915,'TIRG   /   Fixed five-frame observations',weight='bold',fontsize=16)
fig.text(.02,.852,'3D interacting development box     •     Conditional population bounds     •     One scale only',color=muted)
for ax in [left,right]:
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0,pad=7)
    ax.set_axisbelow(True)
left.set_title('a    Direction KL intervals',loc='left',size=12,weight='bold',pad=10)
left.set_xscale('log')
left.set_xlim(1e-13,.15)
left.set_xticks([10.**i for i in (-12,-10,-8,-6,-4,-2)])
left.xaxis.set_minor_locator(FixedLocator([]))
left.grid(axis='x',color='#dbe3eb')
left.set_ylim(-.57,2.58)
left.set_yticks([2,1,0],['Discrete start','Continuous start','Continuous steady'])
left.set_xlabel('Information per movie (nat)',labelpad=7)
for i,key in enumerate(['I_h_start','I_0_start','I_0_ss']):
    for c,delta in zip('AB',[.15,-.15]):
        a,b = map(float,laws[c][key])
        y=2-i+delta
        color=colors[c]
        left.plot([a or 3e-13,b],[y,y],color=color,lw=2.2)
        left.plot(b,y,'o',color=color,ms=5.2)
        if a:
            left.plot(a,y,'o',color=color,ms=5.2)
        else:
            left.plot(3e-13,y,'<',color=color,ms=7)
            left.text(1.45e-13,y,'0',ha='center',va='center',size=8,color=color)
left.legend(handles=[Line2D([],[],color=colors[k],label='Camera '+k,lw=2.5) for k in 'AB'],
            loc='lower left',frameon=False,bbox_to_anchor=(0.,-.41),ncol=2,borderaxespad=0)
right.set_title('b    Fourth-moment cost lower bounds',loc='left',size=12,weight='bold',pad=10)
right.set_yscale('log')
right.grid(axis='y',color='#dbe3eb')
right.set_ylim(.001,850)
right.set_yticks([.001,.01,.1,1,10,100])
right.yaxis.set_minor_locator(FixedLocator([]))
right.set_xlim(-.45,4.45)
right.set_xticks(range(5), list(cert['degrees']))
right.set_xlabel('Maximum polynomial degree',labelpad=7)
for k in 'AB':
    a=float(laws[k]['I_h_start'][1])
    right.axhline(a,color=colors[k],lw=1.1,ls='--')
    right.text(-.37,a*1.12,k+'   existing upper',color=colors[k],size=8,va='bottom')
for i, row in enumerate(cert['degrees'].values()):
    h=float(row['any_p_fourth_charge_lower'])
    right.plot(i,h,'^',color=ink,ms=7)
    value=Decimal(row['any_p_fourth_charge_lower'])
    label=value.quantize(Decimal(1).scaleb(value.adjusted()-3), rounding=ROUND_FLOOR)
    right.text(i,h*1.62,str(label),ha='center',va='bottom',size=9)
fig.text(.615,.04,'Triangles show certificate costs for the refresh kernel (nat).',size=9,color=muted)
fig.savefig(base/'bounds.png',dpi=165,facecolor='white')
