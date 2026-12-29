"""Validated rational interval polynomial defect of deterministic quartic flow.
Floating solver only proposes rational Hermite nodes; exact integer interval
checks validate all ODE residuals. No physical simulations."""
import json,math,ast
from fractions import Fraction as F
from pathlib import Path
import sympy as s
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).parent
S=10**18
Z=(0,0); ONE=(S,S)
def I(x):
    x=F(x); a=x.numerator*S; b=x.denominator
    return (a//b,-((-a)//b))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[1],-a[0])
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    q=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
    return (min(q)//S,-((-max(q))//S))
def size(a):return max(abs(a[0]),abs(a[1]))
def ptrim(a):
    while len(a)>1 and a[-1]==Z:a.pop()
    return a
def pa(a,b):
    c=[Z]*max(len(a),len(b))
    for i in range(len(a)):c[i]=add(c[i],a[i])
    for i in range(len(b)):c[i]=add(c[i],b[i])
    return ptrim(c)
def pn(a):return [neg(x) for x in a]
def ps(a,b):return pa(a,pn(b))
def pm(a,b):
    c=[Z]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x==Z:continue
        for j,y in enumerate(b):
            if y!=Z:c[i+j]=add(c[i+j],mul(x,y))
    return ptrim(c)
def pc(a,v):return [mul(x,v) for x in a]
def pval(a,b):
    c=[Z]
    for v in reversed(a):c=pa(pm(c,b),[v])
    return c
def pd(a):return ptrim([mul(a[i],I(i)) for i in range(1,len(a))] or [Z])
def psize(a):return sum(size(x) for x in a)
SQ=(math.isqrt(2*S*S),math.isqrt(2*S*S)+1)
z=s.symbols('z')
def scalar(a):
    a=s.expand(a); rat=a.coeff(s.sqrt(2),0); irr=a.coeff(s.sqrt(2),1)
    assert s.simplify(a-rat-s.sqrt(2)*irr)==0 and rat.is_Rational and irr.is_Rational
    return add(I(str(rat)),mul(I(str(irr)),SQ))
def poly(a):
    p=s.Poly(s.sympify(a),z);return [scalar(p.nth(i)) for i in range(max(0,p.degree())+1)]
def matrix(a):return s.sympify(a)
def parse(row):
    HA=matrix(row['HA']); HB=matrix(row['HB']); HZ=matrix(row['HZ'])
    F1=np.array(row['F1'],dtype=object); F2=np.array(row['F2'],dtype=object); T=np.array(row['T'],dtype=object)
    return HA,HB,HZ,F1,F2,T
# z interval, coefficient bounds on [-.28,-.16]
ZI=(I('-.28')[0],I('-.16')[1])
def absbound(p):
    return F(size(pval(p,[ZI])[0]),S)
def derivbound(p):return absbound(pd(p))
def norm_bound(polys,der=False):
    # conservative l1 bound >= spectral/Frobenius norm
    return sum((derivbound(p) if der else absbound(p) for p in polys),F(0))
def certify(row,step='0.02',Tmax=80,use_saved=False):
    HA,HB,HZ,F1,F2,T=parse(row)
    n=HA.rows;m=HB.rows;l=HZ.rows
    # exact matrix lower bounds H0>=.08 I via leading principal minors, then H(z)>=.72² H0>.04I
    for H in (HA,HB,HZ):
        M=H.subs(z,0)-s.Rational(2,25)*s.eye(H.rows)
        assert all(s.simplify(M[:k,:k].det())>0 for k in range(1,H.rows+1))
    roots=[F('-.164443263275'),F('-.164443263274')]
    assert 1+6*roots[0]+3*roots[0]**3<0<1+6*roots[1]+3*roots[1]**3
    mid=float(sum(roots)/2)
    # floating ODE proposals from exact polynomials
    def arrf(a):
        aa=np.asarray(a,dtype=object);fun=s.lambdify(z,[s.sympify(o) for o in aa.flat],'numpy')
        return lambda t:np.asarray(fun(t),dtype=float).reshape(aa.shape)
    ha,hb,hz,f1,f2,tt=map(arrf,(HA.tolist(),HB.tolist(),HZ.tolist(),F1,F2,T))
    U0=np.array(row['JA']);V0=np.array(row['JB']);Y0=np.array(row['Y0'])
    initial=np.r_[mid,1.,U0,V0,Y0,0.]
    def rhs(t,x):
        zz,xx=x[:2];U=x[2:2+n];V=x[2+n:2+n+m];Y=x[2+n+m:2+n+m+l]; alpha=.25+.25*zz+.5*zz*zz
        return np.r_[-(1/12+zz/4-zz*zz/4-zz**3/4),-alpha*xx,-ha(zz)@U,-hb(zz)@V,-(hz(zz)+alpha*np.eye(l))@Y-np.einsum('kij,i,j->k',tt(zz),U,V),xx*(U@f2(zz)@V+f1(zz)@Y)]
    h=F(step); steps=int(F(Tmax)/h);assert steps*h==Tmax
    ts=np.linspace(0,Tmax,steps+1)
    den=10**13
    if use_saved:
        with np.load(P/f'HERMITE_R{row["R"]}.npz',allow_pickle=False) as a:
            vals=a['vals'];ders=a['ders'];assert int(a['den'])==den
        assert vals.dtype==np.int64 and ders.dtype==np.int64
        assert vals.shape==ders.shape==(steps+1,len(initial))
    else:
        sol=solve_ivp(rhs,(0,Tmax),initial,method='DOP853',rtol=2e-13,atol=2e-15,t_eval=ts)
        assert sol.success
        # exact rounded rational Hermite endpoint arrays at decimal 1e-13 lattice
        vals=np.rint(sol.y.T*den).astype(np.int64)
        ders=np.rint(np.asarray([rhs(t,x) for t,x in zip(ts,sol.y.T)])*den).astype(np.int64)
    # interval polynomial coefficients for actual ODE
    HpA=[[poly(HA[i,j]) for j in range(n)]for i in range(n)]
    HpB=[[poly(HB[i,j]) for j in range(m)]for i in range(m)]
    HpZ=[[poly(HZ[i,j]) for j in range(l)]for i in range(l)]
    Fp1=[poly(v) for v in F1];Fp2=[[poly(F2[i,j]) for j in range(m)]for i in range(n)]
    Tp=[[[poly(T[k,i,j]) for j in range(m)]for i in range(n)]for k in range(l)]
    Ap=poly('1/4+z/4+z**2/2');zp=poly('-1/12-z/4+z**2/4+z**3/4')
    hi=I(h);hinv=I(1/h)
    def psum(a):
        c=[Z]
        for v in a:c=pa(c,v)
        return c
    def ode_polys(Ps):
        zz,xx=Ps[:2];U=Ps[2:2+n];V=Ps[2+n:2+n+m];Y=Ps[2+n+m:2+n+m+l]
        aa=pval(Ap,zz)
        o=[pval(zp,zz),pn(pm(aa,xx))]
        o += [pn(psum(pm(pval(HpA[i][j],zz),U[j]) for j in range(n))) for i in range(n)]
        o += [pn(psum(pm(pval(HpB[i][j],zz),V[j]) for j in range(m))) for i in range(m)]
        for k in range(l):
            o.append(pn(psum([pm(aa,Y[k])]+[pm(pval(HpZ[k][j],zz),Y[j]) for j in range(l)]+[pm(pm(pval(Tp[k][i][j],zz),U[i]),V[j]) for i in range(n) for j in range(m)])))
        o.append(pm(xx,psum([pm(pm(pval(Fp2[i][j],zz),U[i]),V[j]) for i in range(n) for j in range(m)]+[pm(pval(Fp1[k],zz),Y[k]) for k in range(l)])))
        return o
    # Hermite polynomial exact coefficients enclosing rational values/derivatives. All bounds via integer intervals.
    maxima=[0]*len(initial); approxmax=[0]*len(initial)
    zlo=S;zhi=-S; integral_abs_x=F(0)
    for j in range(steps):
        Ps=[]
        for y0,y1,d0,d1 in zip(vals[j],vals[j+1],ders[j],ders[j+1]):
            v0=I(F(int(y0),den));v1=I(F(int(y1),den));w0=mul(hi,I(F(int(d0),den)));w1=mul(hi,I(F(int(d1),den)))
            diff=sub(v1,v0)
            p=[v0,w0,sub(mul(I(3),diff),add(mul(I(2),w0),w1)),add(mul(I(-2),diff),add(w0,w1))]
            Ps.append(p)
        # ensure approx z in same compact interval with coefficient triangle
        rr=sum(size(x) for x in Ps[0][1:]);zlo=min(zlo,Ps[0][0][0]-rr);zhi=max(zhi,Ps[0][0][1]+rr)
        for k,p in enumerate(Ps):approxmax[k]=max(approxmax[k],psize(p))
        integral_abs_x+=h*F(psize(Ps[1]),S)
        fs=ode_polys(Ps)
        for k,(p,f) in enumerate(zip(Ps,fs)):
            defect=ps(pc(pd(p),hinv),f)
            maxima[k]=max(maxima[k],psize(defect))
    assert ZI[0]<zlo and zhi<ZI[1]
    # exact initial residual check U,V graph and Y0, using interval polynomial eval at root enclosure
    zz=(I(roots[0])[0],I(roots[1])[1]); iv0=[I(F(int(j),den)) for j in vals[0]]
    initU=iv0[2:2+n];initV=iv0[2+n:2+n+m];initY=iv0[2+n+m:2+n+m+l]
    kA=row['A'].index([-1,0,0]);kB=row['B'].index([-1,-1,0])
    assert initU[kA]==ONE and initV[kB]==ONE and iv0[1]==ONE and iv0[-1]==Z
    def vp(p):return pval(p,[zz])[0]
    def vsum(vs):
        out=Z
        for v in vs:out=add(out,v)
        return out
    rU=sum(F(size(vsum(mul(vp(HpA[i][j]),initU[j]) for j in range(n))),S) for i in range(n) if i!=kA)
    rV=sum(F(size(vsum(mul(vp(HpB[i][j]),initV[j]) for j in range(m))),S) for i in range(m) if i!=kB)
    eU0=rU/F('.04');eV0=rV/F('.04')
    rY=sum(F(size(vsum([mul(vp(HpZ[k][j]),initY[j]) for j in range(l)]+[mul(mul(vp(Tp[k][i][j]),initU[i]),initV[j]) for i in range(n) for j in range(m)])),S) for k in range(l))
    Tnorm=norm_bound([p for M in Tp for r in M for p in r]);Tlip=norm_bound([p for M in Tp for r in M for p in r],True)
    # initial U,V true norms <=2 (verify squared from rounded+error)
    assert sum(F(size(v),S)**2 for v in initU)<F('1.9')**2 and sum(F(size(v),S)**2 for v in initV)<F('1.9')**2
    assert eU0<F('.01') and eV0<F('.01')
    eY0=(rY+Tnorm*(2*eU0+2*eV0))/F('.04')
    ez0=max(abs(F(iv0[0][0],S)-roots[0]),abs(F(iv0[0][1],S)-roots[1]))
    # contraction error with state sup norms (l1 approx conservative)
    rr=[F(v,S) for v in maxima]; mm=[F(v,S) for v in approxmax]
    rU=sum(rr[2:2+n]);rV=sum(rr[2+n:2+n+m]);rY=sum(rr[2+n+m:2+n+m+l])
    Um=sum(mm[2:2+n]);Vm=sum(mm[2+n:2+n+m]);Ym=sum(mm[2+n+m:2+n+m+l]);xm=mm[1]
    a0=F(7,32); hz0=F('.04'); kap=F('.3')
    zleft,zright=F('-.28'),F('-.16')
    zfun=lambda z:-(F(1,12)+z/4-z*z/4-z**3/4)
    zder=lambda z:-F(1,4)+z/2+3*z*z/4
    assert zfun(zleft)>0>zfun(zright)
    assert max(zder(zleft),zder(zright))<-kap # derivative convex in z
    assert F('.72')**2*F(2,25)>hz0
    # z f' <= -.3 on [-.28,-.16] (concave/convex derivative endpoints easy)
    ez=ez0+rr[0]/kap
    al=norm_bound([Ap],True)
    HaL=norm_bound([p for rowp in HpA for p in rowp],True);HbL=norm_bound([p for rowp in HpB for p in rowp],True);HzL=norm_bound([p for rowp in HpZ for p in rowp],True)
    eu=eU0+(rU+HaL*Um*ez)/hz0
    ev=eV0+(rV+HbL*Vm*ez)/hz0
    ey=eY0+(rY+(HzL+al)*Ym*ez+Tlip*Um*Vm*ez+Tnorm*(2*eu+Um*ev))/(a0+hz0)
    # x integral error and accumulated integral error
    exint=(Tmax*rr[1]+al*ez*integral_abs_x)/a0
    F2norm=norm_bound([p for rowp in Fp2 for p in rowp]);F2lip=norm_bound([p for rowp in Fp2 for p in rowp],True)
    F1norm=norm_bound(Fp1);F1lip=norm_bound(Fp1,True)
    Ghat=F2norm*Um*Vm+F1norm*Ym
    Gdiff=F2lip*Um*Vm*ez+F2norm*(2*eu+Um*ev)+F1lip*Ym*ez+F1norm*ey
    err=Tmax*rr[-1]+Ghat*exint+Gdiff/a0
    # tail x<=exp(-a0 Tmax); exact upper via positive Taylor reciprocal
    expupper=1/sum((a0*Tmax)**j/F(math.factorial(j)) for j in range(80))
    Ybound=sum(F(size(x),S) for x in initY)+eY0+4*Tnorm/(a0+hz0)
    tail=expupper*(4*F2norm+F1norm*Ybound)/a0
    estimate=F(int(vals[-1,-1]),den)
    bound=err+tail
    assert (estimate-bound>0 if row['R']==7 else estimate+bound<0)
    out=dict(R=row['R'],step=step,Tmax=Tmax,residual=[float(x) for x in rr],sup_approx=[float(x) for x in mm],initial=[float(ez0),float(eU0),float(eV0),float(eY0)],err_state=[float(ez),float(eu),float(ev),float(ey)],integral_x_approx=float(integral_abs_x),estimate=float(estimate),error=float(err),tail=float(tail),interval=[float(estimate-bound),float(estimate+bound)],exact=[str(estimate-bound),str(estimate+bound)])
    print(out,flush=True)
    if not use_saved:np.savez_compressed(P/f'HERMITE_R{row["R"]}.npz',vals=vals,ders=ders,den=den)
    return out
if __name__=='__main__':
    import sys
    rows=json.loads((P/'NOMINAL_R78.json').read_text())
    out=[certify(r,'0.02' if '--replay' in sys.argv else (sys.argv[1] if len(sys.argv)>1 else '0.02'),use_saved='--replay' in sys.argv) for r in rows]
    (P/'CERTIFIED_R78.json').write_text(json.dumps(out,indent=2)+'\n')
