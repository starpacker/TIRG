from budget import *
def refine(T,B2,x2,x4,S,P,N,I=2048,J=512,clips=(16,12,10,8)):
    a=root(T*P/4)*(root(N)+x4)
    c=F(4,3)*root(F(2))
    y=F(21,25)
    factor=F('14.827')
    assert 6+8/y-(4-4/y**2)**2/4>=factor
    scale=10**17
    terms=[]
    for j,R in enumerate(clips):
        l=F(j,len(clips));r=F(j+1,len(clips))
        L,H,E=[ceil(z*scale)for z in (r**4-l**4,c*(r**3-l**3),r**2-l**2)]
        vec=[]
        ell2=P**2/(factor*R**2)
        for i in range(I):
            f=ceil(scale*a*(i+1)/I)
            w=ceil(scale*root(ell2*(1-F(i,I)**4)))
            vec.append((L*f*f+H*f*w+E*w*w,2*L*f+H*w))
        terms.append((R,L,vec))
    def hist(d2):
        d=root(d2)
        plus=F()
        for R,L,vec in terms:
            z=ceil(scale*R*root(T*d2/4))
            plus+=F(max(y+v*z for y,v in vec)+L*z*z,scale**3)
        minus=a*a+c*a*d+d2
        return (plus+minus)/2,plus,minus
    def current(z2):return (S+(root(z2)+x2)/2)**2
    h,p,m=hist(B2)
    def price(j):
        h,p,m=hist(B2*F(J-j,J));w=current(B2*F(j+1,J))
        return h+w,j,p,m,w
    rate,j,p0,m0,s=max(price(j)for j in range(J))
    return dict(clips=list(clips),I=I,J=J,coefficient=str(factor),regular=out(a),history=out(h),
        positive=out(p),negative=out(m),visible_now=out(current(B2)),four_JS_rate=out(rate),
        worst_cell=j,joint_positive=out(p0),joint_negative=out(m0),joint_current=out(s))
def full(**opts):
    cuts=load('density_prefix_cut/checked')
    data={}
    for k in 'AB':
        x=all_inputs(k);x['x2']=F(load('density_hist_cov/orbit')['rms'])
        y=refine(**x,**opts)
        v=F(y['four_JS_rate'])
        total,z=min((x['T']*(v/(1-F(z))+F(u)),z)for z,u in cuts['rates'].items())
        data[k]=dict(**y,cut=z,KL=out(total))
    return data
if __name__=='__main__':
    y=full();print(json.dumps(y,indent=1))
    f=home/'joint.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as w:json.dump(y,w,indent=2);w.write('\n')
    else:assert y==json.loads(f.read_bytes())
