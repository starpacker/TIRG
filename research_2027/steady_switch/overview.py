"""All graphical marks use aggregated results. No unpublished time series."""
from pathlib import Path
import json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.spines.right":False,
  "axes.spines.top":False,"axes.spines.left":False,"axes.spines.bottom":False,
  "svg.fonttype":"none","svg.hashsalt":"tirg27","xtick.major.size":0,"ytick.major.size":0})
def read(f):return json.loads(Path(f+'.json').read_text())
ink='#16324a';teal='#00786d';muted='#4e6275';amber='#b24d29';paper='#fbfaf6';blue='#426399'
fig=plt.figure(figsize=(14,6.5),facecolor=paper)
fig.text(.043,.924,'When does a rotation signal determine useful power?',fontsize=21,color=ink,weight='bold')
fig.text(.044,.862,'Fixed predictions on public records    /    Two machines, distinct measurements and separate tests',color=muted,fontsize=11)
def setup(l,w,title,desc):
    ax=fig.add_axes([l,.22,w,.46],facecolor=paper)
    ax.tick_params(colors=muted,labelsize=9.5,pad=6)
    fig.text(l,.760,title,fontsize=12.8,color=ink,weight='bold')
    fig.text(l,.713,desc,fontsize=9.8,color=muted)
    return ax
a=setup(.060,.248,'a    Same motion summary','Björkö   ·   two matched 60 s records')
rows=read('comparison')['exploratory']['rows']
a.set_ylim(0,26)
a.yaxis.grid(True,color='#dbe1e2',lw=.8)
a.set_axisbelow(True)
for j,x in enumerate(rows):
    a.bar(j,x['p']/1000,width=.49,color=[blue,teal][j])
    a.text(j,x['p']/1000+.65,f"{x['p']/1000:.2f} kW",ha='center',fontsize=11,color=ink,weight='bold')
a.set_xticks([0,1],[f"{x['rpm']:.2f} rpm" for x in rows])
a.axhline(rows[0]['phat']/1000,ls='--',lw=1.4,c=amber)
a.text(.55,20.7,'Cubic prediction',ha='center',color=amber,fontsize=10)
a.set_yticks([0,5,10,15,20,25])
a.set_xlim(-.5,1.5)
a.set_ylabel('Rectifier power (kW)',color=muted)
fig.text(.060,.107,'Both records have 226 flips and D = 68.',color=ink,fontsize=9.6)
fig.text(.060,.067,'Exploratory match across operating days.',color=muted,fontsize=9)
b=setup(.391,.25,'b    Load order matters','Wind tunnel   ·   nine held-out settings')
groups=[(k,r) for k in ('t8','t4') for r in read(k+'_result')['groups']]
for i,(k,r) in enumerate(groups):
    d=r['powerpoints']
    v=d['tri']['ratio']*100
    u=d['desc']['ratio']*100
    b.plot([u,v],[i,i],color='#a9b7bd',lw=1.35)
    b.scatter(u,i,marker='x',s=48,color=amber,zorder=3)
    b.scatter(v,i,s=41,color=teal,zorder=3)
b.axvline(80,color=muted,ls='--',lw=1)
b.set_ylim(8.55,-.55)
b.set_xlim(0,105)
b.set_xticks([0,20,40,60,80,100])
b.set_yticks(range(len(groups)),[f"{k.upper()}  F{r['f']}" for k,r in groups])
b.set_xlabel('Selected shaft power (% of observed peak)',color=muted,labelpad=5,fontsize=9.3)
fig.text(.391,.096,'●  Earliest first',color=teal,fontsize=10,weight='bold')
fig.text(.515,.096,'×  Latest first',color=amber,fontsize=10,weight='bold')
fig.text(.391,.056,'Spectral selection chose the same nine points.',color=muted,fontsize=9)
c=setup(.722,.25,'c    Event count shifts','Wind tunnel   ·   one threshold at 2.5 V')
for j,k in enumerate(['early','middle','pulse','remaining']):
    v=read(k+'_audit')['thresholds']['2.5']['count']
    c.plot([j,j],[v[0],v[-1]],lw=1.3,c=muted)
    c.plot([j,j],[v[1],v[-2]],lw=6,c=blue if j<2 else teal,solid_capstyle='round')
    c.scatter(j,v[2],s=58,color=blue if j<2 else teal,zorder=4)
    c.text(j,v[0]-.15,'%.2f'%v[2],ha='center',color=ink,weight='bold')
c.set_ylim(2.38,4.62)
c.set_xlim(-.5,3.5)
c.set_ylabel('Low pulses per reference revolution',color=muted,fontsize=9)
c.set_yticks([2.5,3,3.5,4,4.5])
c.set_xticks(range(4),['July\n162','Jul–Aug\n450','Sep T4\n32','Sep rest\n61'])
c.yaxis.grid(True,color='#dbe1e2',lw=.8)
c.set_axisbelow(True)
fig.text(.722,.096,'Median, 10–90% interval and range.',color=ink,fontsize=9.6)
fig.text(.722,.056,'Numbers below labels count eligible records.',color=muted,fontsize=9)
fig.savefig('overview.svg',metadata={'Date':None})
if __name__=='__main__':
    Path('private').mkdir(exist_ok=True)
    fig.savefig('private/overview.png',dpi=97)
