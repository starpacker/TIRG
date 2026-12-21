"""All of A1, including crossed early reads and the tiny channels left outside the angular table."""
from motion import *
def test_frequency(W,s,step=.005,top=120):
    v=np.linalg.eigvalsh(W).min()
    d=expansion(s)
    inv=np.linalg.inv(W)
    bound=np.sum(d*d*weights)/v
    # For |omega|>=top use integration by parts on Legendre order <=9.
    series=sum((2*n+1)*(sum(factorial(n+r)/(factorial(n-r)*factorial(r)*top**r)for r in range(n+1)))**2 for n in range(10))
    tails=(2/top)**2*3*series*max(d*d*weights)/v
    h=int(top/step);assert abs(h*step-top)<1.e-12
    mx=0.
    for off in range(0,h+1,2000):
        U=transform(np.arange(off,min(h+1,off+2000))*step)*d
        mx=max(mx,np.sum((U@inv)*U.conj(),axis=1).real.max())
    # f'' bounded by 9 * (sum g_j^2 ||leg_j||_1^2) / lambda_min.
    err=9*bound*step**2/8
    return dict(minimum=float(v),tail=float(tails),mesh=float(mx),error=float(err),factor=float(max(tails,mx+err)))
def remainder(s,tag):
    if s!=tag:
        y=json.loads((adj/'expanded.json').read_bytes())
        post=np.asarray(y['terms'][tag]['contacts']).sum(axis=1)
        return float(np.linalg.norm(post,axis=0)@(weights*expansion(s)))
    data=json.loads((adj/'pre.json').read_bytes())[s]['terms']
    op=np.asarray(json.loads((adj/'scale.json').read_bytes())['op'])
    return max(expansion(s))*sum(float(data[str((m,h,a,b,0))])*np.linalg.norm(op[:,m])for m,h,a,b in [(6,7,1,0),(6,6,1,1),(7,7,1,1)])
def outer(work,multi=False):
    vals={}
    for s in 'ad':
        D=json.loads((here/'dilation.json').read_bytes())[s]
        W=np.asarray(D['weight'])
        freq=test_frequency(W,s)
        tags=['a','ac','dac'] if s=='a'else['d','dc','ddc']
        rows={}
        if multi:
            P=[]
            for tag in tags:
                G,op=start(work,s,tag)
                Q=pre(G,op)
                P.append(Q/np.sqrt(np.maximum(1.e-40,np.diagonal(Q,axis1=-1,axis2=-2)@weights))[:,:,None,None])
            Z=sum(P)
            Z*=np.sqrt(np.maximum(1.e-40,np.diagonal(Z,axis1=-1,axis2=-2)@weights))[:,:,None,None]**2
            W=optimize(Z,op,transform(np.arange(0,64,.1))*expansion(s))
            freq=test_frequency(W,s)
        for tag in tags:
            G,op=start(work,s,tag)
            y=bound(G,op,W)*sqrt(freq['factor'])
            rows[tag]=dict(R=y.tolist(),extra=remainder(s,tag),norm=np.linalg.norm(y))
        net=np.linalg.norm(sum(np.asarray(x['R'])for x in rows.values()))+sum(x['extra']for x in rows.values())
        vals[s]=dict(price=net,blocks=rows,freq=freq)
        print(s,net,freq,flush=True)
    old=json.loads((adj/'expanded.json').read_bytes())['budgets']['joint']
    m=np.array(old['matrix'])
    m[0,0]=min(m[0,0],vals['a']['price'])
    m[2,0]=min(m[2,0],vals['d']['price'])
    y=fees(m)
    print(y,flush=True)
    return dict(old=old,new=y,coverage=vals)
if __name__=='__main__':
    m="--multi"in sys.argv
    y=outer(Path(sys.argv[1]),m)
    if '--write'in sys.argv:
        with (here/('multi.json' if m else 'outer.json')).open('x')as out:json.dump(y,out,indent=1);out.write('\n')
