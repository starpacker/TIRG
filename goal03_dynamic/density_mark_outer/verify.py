from outer import *
from lift import charge
def controls(work):
    data={}
    for s in 'ad':
        tags=['a','ac','dac'] if s=='a'else['d','dc','ddc']
        P=[]
        for tag in tags:
            G,op=start(work,s,tag)
            Q=pre(G,op)
            P.append(Q/np.sqrt(np.maximum(1.e-40,np.diagonal(Q,axis1=-1,axis2=-2)@weights))[:,:,None,None])
        Z=sum(P)
        Z*=np.sqrt(np.maximum(1.e-40,np.diagonal(Z,axis1=-1,axis2=-2)@weights))[:,:,None,None]**2
        W=optimize(Z,op,transform(np.arange(0,64,.1))*expansion(s))
        data[s]=W.tolist()
    return data
def check():
    read=lambda name:json.loads((here/(name+'.json')).read_bytes())
    j=read('multi')
    m=np.array(j['old']['matrix'])
    q=read('endpoint');x=read('lift');a=read('points')
    base=0.;alt=0.;small=np.zeros_like(m)
    for s,row in [('a',0),('d',2)]:
        M=np.asarray(a[s])
        d=test_frequency(M,s)
        y=j['coverage'][s]
        for k,p in d.items():np.testing.assert_allclose(p,y['freq'][k],rtol=1.e-7)
        B=y['blocks']
        t=np.linalg.norm(sum(np.array(u['R'])for u in B.values()))+sum(v['extra']for v in B.values())
        np.testing.assert_allclose(t,y['price'],rtol=1.e-12)
        m[row,0]=min(m[row,0],t)
        v=q['terms'][s]
        amp=np.array(v['profile'])
        np.testing.assert_allclose(marks(s,amp[:,0]),v['mark'],rtol=1.e-11)
        U=functional(s,.004*tau,amp[:,1:31])@weights*.004
        np.testing.assert_allclose(U,v['tail'],rtol=1.e-11)
        V=charge(s,amp[:,1:31],*[{int(k):w for k,w in b.items()}for b in x[s]['moments']])
        np.testing.assert_allclose(V,x[s]['prices'],rtol=1.e-11)
        base+=sum(U)
        alt+=U[0]+sum(V)
        tiny=json.loads((adj/'pre.json').read_bytes())[s]['terms']
        op=np.asarray(json.loads((adj/'scale.json').read_bytes())['op'])
        smallamp=sum(float(tiny[str((j,h,a,b,0))])*op[:,j]for j,h,a,b in [(6,7,1,0),(6,6,1,1),(7,7,1,1)])
        # No other intermediate multiplier on the singlet.
        small[row]=marks(s,smallamp)
        small[row,:3]*=np.exp(40.497*.012)
    np.testing.assert_allclose(fees(m)['total'],j['new']['total'],rtol=1.e-12)
    np.testing.assert_allclose(fees(q['aggr']['matrix'])['total'],q['aggr']['total'],rtol=1.e-12)
    low=fees(small)['total']
    a0=q['aggr']['total']
    print(dict(endpoint=a0,tiny=low,naive=base+a0+low,lifted=alt+a0+low,all_v=fees(m)['total']))
if __name__=='__main__':
    if '--write'in sys.argv:
        t=controls(Path(sys.argv[1]))
        with (here/'points.json').open('x')as f:json.dump(t,f,separators=(',',':'));f.write('\n')
    check()
