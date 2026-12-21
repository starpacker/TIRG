"""A1, final insertion after ranks 7..9. Refit the dilation bound at the remaining three ranks."""
import sys,os
from pathlib import Path
own=Path(__file__).resolve().parent
sys.path.insert(0,str(own.parent/'density_mark_outer'))
from outer import *
sys.path.insert(0,str(own.parent/'density_lag_onepair'))
import price as lag
def main_terms(work,s):
    by={}
    for tag in lag.parts(s):
        G,op=start(work,s,tag)
        by[tag]=[row for row in G if branch[row[0]][0]>=7]
    return by,op
def missing(s,tag):
    if s!=tag:
        y=json.loads((adj/'expanded.json').read_bytes())
        post=np.asarray(y['terms'][tag]['contacts'])[:,1:].sum(axis=1)
        return float(np.linalg.norm(post,axis=0)@(weights*expansion(s)))
    data=json.loads((adj/'pre.json').read_bytes())[s]['terms']
    op=np.asarray(json.loads((adj/'scale.json').read_bytes())['op'])
    return max(expansion(s))*float(data[str((7,7,1,1,0))])*float(np.linalg.norm(op[:,7]))
def proposal(s,by,op,offset=0):
    P=[]
    for tag,G in by.items():
        q=pre(G,op)
        if offset:q[:,:,:offset,:]=0;q[:,:,:, :offset]=0
        P.append(q/np.sqrt(np.maximum(1.e-40,np.diagonal(q,axis1=-1,axis2=-2)@weights))[:,:,None,None])
    Z=sum(P)
    Z*=np.maximum(1.e-40,np.diagonal(Z,axis1=-1,axis2=-2)@weights)[:,:,None,None]
    W=optimize(Z,op,transform(np.arange(0,64,.1))*expansion(s))
    return W,test_frequency(W,s)
def rebill(details):
    old=json.loads((own.parent/'density_lag_onepair/checked.json').read_bytes())['budgets']
    mat=np.array(old['seven_nine']['matrix'])
    for k,s in [(0,'a'),(2,'d')]:mat[k,0]=min(mat[k,0],details[s]['price'])
    r=fees(mat)
    total=np.array(old['all']['matrix'])
    full=mat[:,:3]+np.array(old['joint']['matrix'])[:,:3]
    total[:,:3]=np.minimum(total[:,:3],full)
    return dict(high=r,all=fees(total))
def direct(s,by,op,W,freq):
    vals={};cost=0
    for tag,G in by.items():
        y=bound(G,op,W)*sqrt(freq['factor'])
        vals[tag]=y.tolist()
        cost+=missing(s,tag)
    net=np.linalg.norm(np.array(list(vals.values())).sum(axis=0))
    return dict(blocks=vals,extra=cost,price=net+cost,W=W.tolist(),test=freq)
def baseline(work):
    tab={}
    for s in 'ad':
        by,op=main_terms(work,s)
        W,freq=proposal(s,by,op)
        tab[s]=direct(s,by,op,W,freq)
        print(s,tab[s]['price'],tab[s]['extra'],freq,flush=True)
    bill=rebill(tab)
    print(bill)
    return dict(data=tab,budgets=bill)
if __name__=='__main__':
    d=baseline(Path(sys.argv[1]))
    if '--store'in sys.argv:
        with (own/'baseline.json').open('x')as fp:json.dump(d,fp,separators=(',',':'));fp.write('\n')
