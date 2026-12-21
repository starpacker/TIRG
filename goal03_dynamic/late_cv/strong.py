"""Same frozen supremum, retain the zero-frequency remainder of two squares."""
from direct import *
def verify_inverse():
    seed=int((directory/'seed.txt').read_text(encoding='ascii').strip(),16)
    K=np.array([9*sum(i*i for i in a) for a in product(range(-3,4),repeat=3) if sum(i*i for i in a)<=9])
    coef=1/np.maximum((K+2.974)*K,1)
    coef[61]=0
    coef=np.r_[coef[:62],coef[:61]]
    rows=[]
    for j in range(320):
        stream=np.random.default_rng(np.random.SeedSequence(seed,spawn_key=(j,)))
        data=np.stack([stream.standard_normal(123) for _ in range(512)])
        rows.append(np.sqrt((data*data)@coef))
    inv=np.concatenate(rows)
    assert inv.max()+1e-6<.631
    return sha256(inv.astype('<f8').tobytes()).hexdigest()


def profile2(s,P,gain,angle):
    u=np.arange(321)/32
    v=np.arange(225)/32
    gl=np.maximum(0,u-1/32)
    out=np.full((len(u),len(v),len(s)),-np.inf)
    knots=[F(i,40) for i in range(21)]+[F(i,20) for i in range(11,21)]
    reg=ub(root(F(1,216),4))
    prev=np.r_[0.,np.maximum(0,down(down(s[:-1])))]
    for a,b in zip(knots,knots[1:]):
        ca=ub(root(1-a*a,2))
        cb=max(0,lb(root(1-b*b,2)-F(1,10**26)))
        x=u[:,None]+ca*s
        y=np.maximum(v[:,None]+ub(b)*s,1e-100)
        yroot=np.sqrt(y)*(1+1e-10)
        assert (yroot*yroot>y*(1+1e-11)).all()
        amp=powers(x,9)*(1+1e-10)
        anti=powers(np.maximum(u[:,None],ca*s),9)*(1+1e-10)
        y15=reg*y*yroot
        offset=down(gl-ub(F('.824')))
        term=down(down(offset*np.where(offset>0,cb,ca))[:,None]+prev*.5)
        extra=np.maximum(term,0.)**2*P*lb(gain)*(1-1e-10)
        cut=lb(9*angle*a*a)*P*(1-1e-10)
        for i in range(0,len(u),16):
            r=slice(i,i+16)
            rhs=amp[r,None,:]*y15[None,:,:]-extra[r,None,:]
            rhs=np.maximum(rhs,anti[r,None,:]*y15[None,:,:])-cut*(1-1e-10)
            np.maximum(rhs,out[r],out=out[r])
    np.maximum.accumulate(out,axis=0,out=out)
    assert out.min()>=0
    return out*(1+1e-10)


def rank2(X,Y,G,j,table,rad,angle,eta):
    s,P,B,S6,S10=rad
    R,h,o,f,u,b=force(X,Y,j)
    g0,z0=G
    t=j/16
    if j>=0:
        f=down(X[18]-ub(eps+slope*F(j,16)))
        u=-1+(slope*mass-F('.04'))*F(j,16)
    ga=ub(root(F(1)/mass,2))
    za=ub(root(F(1)/(9+mass),2))
    def idx(x,y):
        return np.ceil(up(x+up(t*y))*32).astype(np.int64)
    gi,gj,zi,zj=idx(g0,ga),idx(g0,up(ga*ub(F('.8')))),idx(z0,za),idx(z0,up(za*ub(F('.6'))))
    assert gi.max()<len(table) and zi.max()<table.shape[1]
    # One common Young multiplier per center and radius.
    g=up(g0+up(t*ga))
    prop=R/(3.45*np.maximum.reduce([np.full(len(f),.18),1.28*R,.25*g*g]))
    rem=max(ub(angle+eta+F('.0001')),ub(-u/mass+F('.001')))
    delta=np.minimum(np.maximum(prop,.012),down(f-rem))
    vf=down(f-delta)
    assert delta.min()>0 and vf.min()>=ub(angle+eta)
    A=down(down(lb(mass)*vf)+lb(u))
    assert A.min()>0
    h=up(h+up(up(R*R)/down(4*delta)))
    C=up(h+up(4*o))
    D=up(h+up(8*o))
    neg=lb(F(1,24))*B
    res=[]
    for i in range(0,len(g),512):
        a=slice(i,i+512)
        hp=table[gi[a],zj[a]]
        if j:
            np.maximum(hp,table[gj[a],zi[a]],out=hp)
        pl=hp+C[a,None]*S6+D[a,None]*S10
        mn=A[a,None]*P+neg
        obj=pl*(1+1e-10)-mn*(1-1e-10)
        res.append(np.maximum(obj.max(axis=1),0.)*(1+1e-10))
    cost=np.concatenate(res)
    assert np.isfinite(cost).all() and cost.min()>0
    vals=-np.partition(-cost,ks)[ks]
    return [ceil(F(float(x))*10**15) for x in vals]


def strong():
    assert __debug__
    c.risk()
    old=json.loads((here/'direct.json').read_text(encoding='utf8'))
    assert old['freeze']==freeze and old['trial']==0
    X,Y,G,ident=stored()
    assert ident==old['replayed_lengths_sha256']
    inv_id=verify_inverse()
    endpoint=far(X,Y,G)
    rad=radial(*family[0])
    rows=[]
    phases=[(36,F('.14'),F('.18'),F('.15')),
            (128,F('.046'),F('.11'),F('.11'))]
    for end,gain,angle,eta in phases:
        radius=F(end,16)
        norm=F('.631')+radius*F('.097')
        assert F('.097')**2*9*(9+mass)>1
        assert gain<=eta/(2*eta+norm**2)
        table=profile2(*rad[:2],gain,angle)
        while len(rows)<len(times) and times[len(rows)]<=end:
            j=times[len(rows)]
            v=rank2(X,Y,G,j,table,rad,angle,eta)
            rows.append([min(x,y) for x,y in zip(old['rank_1e15'][len(rows)],v)])
        del table
    rows.append(endpoint)
    result=c.integrated(F(10),rows)
    fee=root(F(result['cost'])**2,3)
    return dict(freeze=freeze,trial=0,replayed_lengths_sha256=ident,inverse_sha256=inv_id,
                phases=[[k,str(a),str(b),str(x)] for k,a,b,x in phases],
                bounds=result,L_three_halves_upper=show(fee),rank_1e15=rows)


if __name__=='__main__':
    print(json.dumps(strong(),separators=(',',':')))
