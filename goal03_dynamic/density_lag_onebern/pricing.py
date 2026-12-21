"""Continuous convex pricing of raw degree-nine output interpolants on each lag cell."""
from bern import *
def charge_cell(E,i,t,weights0,center):
    l=9*sum(abs(x)for x in i)+lag.f.m*max(map(abs,i))
    def at(p):
        r=min((2*b-(4*(1-1/p)-2*e)*l)/p for b,e in [(40.497,.68261479),(43.27802432937124,.632310375)])
        return np.exp(.004*max(r,0.)*t)*lag.circular(E,p)
    a=at(2.)
    data={k:at(2*k/(k-2))for k in range(4,25,2)}
    c=np.min([value*float(center[str(k)])for k,value in data.items()],axis=0)
    return np.array([a@weights0,data[4]@weights0,c@weights0,float(center['2'])])
def weight(sub):
    step=(np.arange(sub)+1)/sub
    t=(np.arange(3)[:,None]+step).reshape(-1).repeat(10)
    return t,np.ones(len(t))/(sub*10)
def price(c,sub,kind):
    rows=[]
    t,w=weight(sub)
    S=lag.f.read('density_force_p/center.json')
    old=lag.f.read('density_multiplier_t/inputs.json')['moments']
    for s,i in zip('acd',lag.f.root):
        label=str(tuple(sorted(map(abs,i))))
        center=old[label]if kind=='base'else S[label]['moments']
        X=c.get(s,np.zeros((12,len(w)))).reshape(12,len(w))
        rows.append(charge_cell(X*X,i,t,w,center))
    return fees(np.asarray(rows))
def load(work):
    d={}
    for s in 'ad':
        mats=[]
        for name in ('low','middle','high'):
            z=np.load(work/(s+name+'.npy')).reshape(-1,3,10,10)
            mats.append(z)
        d[s]=np.concatenate(mats,axis=0)
    return d
def verify_gram(g):
    file=hereb.parent/'density_lag_onepair/checked.json'
    data=json.loads(file.read_bytes())['rows']
    out={}
    for s,z in g.items():
        ref=lag.balance(data[s],s)['joint']
        v=z.diagonal(axis1=-1,axis2=-2).reshape(9,30)
        np.testing.assert_allclose(v,ref,rtol=2.e-7,atol=2.e-14)
        assert np.max(abs(z-z.swapaxes(-1,-2)))<1.e-12
        mn=np.min(np.linalg.eigvalsh(z))
        assert mn>=-1.e-10
        out[s]=dict(error=float(np.max(abs(v-ref))),eig_min=float(mn))
    return out
def cost(gram,sub=16):
    B=controls(sub)
    low={s:np.pad(np.sqrt(grams(z,B)),((0,3),(0,0),(0,0)))for s,z in gram.items()}
    high={s:v for s,v in np.load(hereb/('angles'+str(sub)+'.npz')).items()}
    joint={s:low[s]+high[s]for s in 'ad'}
    result={}
    for key,d in [('old_center',joint),('m_1_6',low),('m_7_9',high),('all',joint)]:
        x=price(d,sub,'base'if key=='old_center'else 'new')
        print(key,x['total'],x['fees'])
        result[key]=x
    print('all',result['all']['matrix'])
    return dict(parts=sub,gram=verify_gram(gram),budgets=result)
if __name__=='__main__':
    p=hereb/'mixed_gram.npz'
    if len(sys.argv)>1:
        D=load(Path(sys.argv[1]))
        if '--store'in sys.argv:
            verify_gram(D)
            with p.open('xb')as stream:np.savez_compressed(stream,**D)
    else:D={s:v for s,v in np.load(p).items()}
    info=cost(D)
    file=hereb/'checked.json'
    if '--store'in sys.argv:
        with file.open('x')as g:json.dump(info,g,indent=1);g.write('\n')
    if file.exists():
        ref=json.loads(file.read_bytes())['budgets']
        for k,v in info['budgets'].items():np.testing.assert_allclose(v['matrix'],ref[k]['matrix'])
