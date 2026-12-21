"""Combine the directional estimates; the rest includes every V contact and the
tiny affine force. No fine estimate is used twice."""
from shape import *
def extra_inputs(root,tag):
    V={'dc':1,'ac':1,'ddc':2,'dac':2}[tag]
    good=(1<<V)-1
    a=channels(root/(tag+'.npz'))
    parts={};rest={}
    for (m,h,k,b,t),x in a.items():
        if t==good and (k,b)in hooks[:-1]:parts[m,h,k,b,t]=x
        else:rest[m,h,k,b,t]=x
    return combine(parts),combine(rest)
def estimate(kind,tag,source,dst):
    src=np.load(source/(tag+'_angular.npz'))
    A,G,T,L=src['A'],src['G'],src['tags'],src['L']
    hi=src['phi'].max(axis=0)
    raw=projected(A,T,L,kind)
    # Link row has no unresolved kinetic energy.
    pair,link=fold(T,L[None,...],G)
    gap=np.max(abs(np.linalg.norm(link,axis=0)-raw[7,-1]))
    assert gap<1.e-9
    assert all(np.all(np.linalg.norm(x[2],axis=0)<=raw[m-1,-1]+1.e-10)for m,x in pair.items())
    # Use the exact direct pair root and coarse angular weights if tighter.
    for m,x in pair.items():
        raw[m-1]=np.minimum(raw[m-1],np.sqrt(hi[:,None])*np.linalg.norm(x[2],axis=0))
    direct,extra=extra_inputs(dst,tag)
    eff=np.zeros((10,8,30))
    for j,(m,b)in enumerate(branch):eff[m]+=raw[j]
    orig=direct[:,None,:]*np.sqrt(hi[None,:,None])
    chosen=np.minimum(eff,orig)
    op=np.array(json.loads((folder/'scale.json').read_bytes())['op'])
    old=op.copy()
    new=np.zeros((12,10,30))
    for j,(a,b)in enumerate(hooks[:-1]):
        for m in range(6,10):
            n=m-a+b
            c=sqrt(factorial(m)*factorial(n))/factorial(m-a)
            old[n,m]-=c*sqrt(hi[j])
            new[n,m]+=c*chosen[m,j]
    assert old[:,6:].min()>-1e-10
    new+=np.maximum(old,0)[:,:,None]*direct[None,:,:]
    # Every omitted branch (including V contractions) is still billed at full
    # operator norm with its own time and frequency-integrated envelope.
    omitted=op[:,:,None]*extra[None,:,:]
    print(tag,norm(direct)[6:],norm(chosen[:,-1])[6:],norm(extra)[6:],flush=True)
    ratio=(norm(chosen[6:].reshape(-1,30))/np.maximum(norm(orig[6:].reshape(-1,30)),1e-200)).reshape(4,8)
    return dict(stats=src['stats'].tolist(),direct=norm(direct)[6:].tolist(),extra=norm(extra)[6:].tolist(),
        unmarked=norm(chosen[:,-1])[6:].tolist(),ratio=ratio.tolist(),link_gap=float(gap),
        matrix=new[:,6:].tolist(),contacts=omitted[:,6:].tolist())
def group(t):
    singlet=json.loads((folder/'shape.json').read_bytes())['terms']
    rows={}
    for s in ('a','d'):
        names=('ac','dac')if s=='a'else ('dc','ddc')
        def total(k):return sum(np.array(t[y][k])for y in names)
        rows[s]={k:singlet[s][k]for k in ('singlet','ratio')}
        a=total('matrix')
        b=total('contacts')
        old=np.array(singlet[s]['others'])
        rows[s]['others']=(a+b).tolist()
    r=price_all(rows)
    for name,sel in [('ac+dc',('ac','dc')),('dac+ddc',('dac','ddc'))]:
        r[name]=bill({s:(np.asarray(t[tag]['matrix'])+np.asarray(t[tag]['contacts'])).sum(axis=1)for s,tag in zip(('a','d'),sel)})
    r['remaining']=bill({s:sum(np.array(t[tag]['contacts']).sum(axis=1)for tag in names)for s,names in [('a',['ac','dac']),('d',['dc','ddc'])]})
    return r
def run(source,dst,out):
    t={}
    for kind,name in [('d','ddc'),('a','dac'),('a','ac'),('d','dc')]:
        p=out/(name+'.json')
        if p.exists():data=json.loads(p.read_bytes())
        else:
            if not(source/(name+'_angular.npz')).exists():continue
            data=estimate(kind,name,source,dst)
            with p.open('x',encoding='ascii')as g:json.dump(data,g,separators=(',',':'));g.write('\n')
        t[name]=data
    return t
def main():
    receipt=folder/'expanded.json'
    if len(sys.argv)>1:
        t=run(*(Path(x)for x in sys.argv[1:4]))
        if len(t)<4:return
        z=group(t)
        if '--store'in sys.argv:
            with receipt.open('x',encoding='ascii')as g:json.dump(dict(terms=t,budgets=z),g,separators=(',',':'));g.write('\n')
    else:
        x=json.loads(receipt.read_bytes())
        z=group(x['terms'])
    old=json.loads(receipt.read_bytes())['budgets']
    for k,d in z.items():np.testing.assert_allclose(d['matrix'],old[k]['matrix'],rtol=2e-6,atol=1e-10)
if __name__=='__main__':main()
