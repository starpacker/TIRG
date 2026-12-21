"""Physical upper via one hidden score application, then a second signed lift."""
from pathlib import Path
import runpy
globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name('lift.py'))).items()if not k.startswith('_')})
def loadhead(cam,k):
    with gzip.open(here_l/(cam+str(K[k])+'.json.gz'),'rt',encoding='ascii')as f:
        head,bank=json.load(f)
    assert head['value']==evaluate(bank)
    return head
@cache
def X4():
    data=fh.read('density_hodge_product/bins')
    z=fh.read('density_hodge_product/checked')
    B=[[{tuple(p):F(m,n*comb(d,j)*data['scale']**2)for p,m,n in row}for j,row in enumerate(b)]
       for d,b in enumerate(data['bins'])]
    v=[F(z['gaussian2'])**2]+list(map(F,z['variance']))
    assert len(v)==2*len(B)-1
    V=[sq(x)for x in v]
    g8=sum(t*t for t in co.four.transfer(B,co.four.transfer(B,V)))
    return sq(sq(sum(v)+sigma*sq(g8)))

def combine(cam,head):
    t=fh.read('density_hodge_product/checked')
    p4=F(fh.read('density_hodge_second/checked')['P']['L4'])
    off=F(t['PK'])*sq(F(1,3))/2
    tau=F(t['Q'])
    L=Counter()
    for row in head:
        L.update({i:F(x)for i,x in row['L'].items()})
    assert '(0, 0, 0)' not in L
    norm=lambda p:sq(2*sum(F(x['N'][str(p)])**2 for x in head))
    n4,n8=norm(4),norm(8)
    u=sq(2*sum(F(x['value']['mu2']) for x in head))
    c=[F(x['linear'])for x in head]
    e=u+n4*p4
    v=view(cam)
    fx=fh.read('density_hidden_stein/'+cam)['rows']
    px=fh.read('density_odd_center/center')
    a4=sq(2*sum((sq(F(fx[str(K[k])]['F4_sq']))+mon((k,),4)*abs(ci))**2 for k,ci in zip(v,c)))
    op4=sq(2*sum(F(px[str(K[k])]['four_sq']) for k in v))
    W4=a4+op4+X4()/2
    scale=10**30
    def tail(lam,b,j,mg):
        D=sum((lam*b+j)**i/fac(i)for i in range(168))
        return F(ceil(mg*(j/lam)**j*scale/D),scale)
    candidates=[]
    for slope in (95,98):
        lam=F(slope,100)/max(L.values())
        mg=F(ceil(prod(1/(1-lam*x)for x in L.values())*scale),scale)
        for ix in range(32,51,3):
            b=ix/lam
            tailnorm=sq(tail(lam,b,2,mg)+sigma*sq(tail(lam,b,4,mg)))
            def ok(x):
                return x>e and (x-e)*x>=tau*(sq(b*x*x+tailnorm*W4*W4)+n8*sq(x*W4))
            lo,hi=0,10**20
            assert ok(F(hi,10**20))
            while hi>lo+1:
                mid=(lo+hi)//2
                if ok(F(mid,10**20)):hi=mid
                else:lo=mid
            candidates.append((F(hi,10**20),slope,ix,b,tailnorm))
    w,slope,ix,b,tn=min(candidates)
    t1=F(fh.read('density_tri_visible/direct')['limits'][1])if cam=='B'else F()
    t2=F(fh.read('density_tri_visible/joint')['J2']['limits'][0])if cam=='B'else F()
    if cam=='B':
        tv=[q[i]for i in v]
        a=[sum((j-i)*j for j in tv)/(25*sum(tv))for i in tv]
        fee=max(-4*sum(ci*ai for ci,ai in zip(c,a))*F(x) for x in fh.read('density_tri_visible/angle')['limits'])
        fee-=2*(sum(ci*ci/q[k]for ci,k in zip(c,v))-sigma*sq(sum(ci**4/q[k]**2 for ci,k in zip(c,v))))
    else:fee=F()
    Z=sq(F(1,3))*tau
    r=w+off+Z/2
    x=min((r/2+sq(t1+r*r/4))**2,2*t1-t2+fee+r*r)
    values=dict(polynomial=u,N4=n4,N8=n8,OP4=op4,X4=X4(),W4=W4,exp=e,b=b,tail=tn,
        W=w,KP_shift=off,nonJ_rms=w+off,Z=Z,Jv=t1,J2_lower=t2,gradient_charge=fee,current_only=x)
    return dict(slope_percent=slope,cut=ix,**{k:fmt(y,k!='J2_lower')for k,y in values.items()})
def main():
    cam='A'if '--A'in sys.argv else 'B'if '--B'in sys.argv else 'AB'
    data={}
    for i in cam:
        d=combine(i,[loadhead(i,k)for k in view(i)])
        data[i]=d
        print(i,json.dumps(d,indent=1),flush=True)
    p=here_l/'checked.json'
    if '--store'in sys.argv:
        assert cam=='AB'
        with p.open('x',encoding='ascii')as f:json.dump(data,f,indent=1);f.write('\n')
    elif p.is_file():
        ref=json.loads(p.read_bytes());assert all(ref[i]==x for i,x in data.items())
if __name__=='__main__':main()
