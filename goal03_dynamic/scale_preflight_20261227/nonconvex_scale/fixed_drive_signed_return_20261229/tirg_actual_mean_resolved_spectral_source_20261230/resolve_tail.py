from signed import *
from functools import lru_cache
import json,math,sys
T=Q('.234');ELL=Q('.095');EPSILON=Q('.002')
gu=Q('.526');gl=Q('.353');qcap=Q('8.125')**2;data=grid(gu)
ks=list(map(F,[8,12,16,24,32,48,64,96,128,162]))
@lru_cache(maxsize=None)
def pair(l,y):return floor_pair(data,l,y)
@lru_cache(maxsize=None)
def pairlow(l,y,b):
 cells,vol,den,ratio=data
 n=max(0,min(M,int((b-2*E)*M)))
 return floor_pair((cells[:n],vol,den,ratio),l,y)[0]
@lru_cache(maxsize=None)
def pairtail(l,y,b):
 cells,vol,den,ratio=data
 n=max(0,min(M,ceil((b+2*E)*M)+1))
 return floor_pair((cells[n:],vol,den,ratio),l,y)[0]
def bounds(zl,zh,tl,th,ml,mh):
 mu=F(0) if ml<=0<=mh else min(abs(ml),abs(mh))
 w=AHI*mh if mh>=0 else ALO*mh
 zs=max(zl,6*(ELL+tl),mu*mu)
 lam=zh/6-tl
 J=g=F(0)
 for _ in range(6):
  zs=max(zs,mu*mu+J)
  if zs>zh:return None
  zA=min(max(9*th,zs),zh);A=18*N+18*th*zA-zA*zA
  wm=min(w,AHI*root(zh-J)) if w>0 else w
  Y=min([qcap-zs*zs]+[(A-(162-k)*max(g,gl)-(k-wm)*g-4*(81*TA/(4*k))*mu*mu*J)/(1-81*TA/(4*k)) for k in ks if k>=wm])
  if Y<4*mu*mu*J:return None
  lq,yq=F(ceil(lam*100),100),F(ceil(8*Y),8)
  j1,g1=pair(lq,yq);J,g=max(J,j1),max(g,g1)
 if zs>zh-mu*mu+mu*mu:return None
 D=zh-mu*mu-J;B=Y-4*mu*mu*J
 if D<0 or B<0:return None
 # mean necessary, direct term interval and shared residual.
 cmin=zs+2*J-18*th
 cmax=zh+2*(zh-mu*mu)-18*tl
 products=[x*y for x in (ml,mh) for y in (cmin,cmax)]
 # sign-specific mean covariance bounds (dropping negative W is safe)
 # At fixed m,z,Y,t the Cauchy envelope in J is nested: using Jlo widens BOTH ends.
 cmax_tight=zh+2*J-18*tl
 tight_products=[x*y for x in (ml,mh) for y in (cmin,cmax_tight)]
 if max(tight_products)+root(D*B) < ALO*max(g,gl) or min(tight_products)-root(D*B) > AHI*gu:return None
 mp=mn=root(D*B)
 for k in [Q('.01'),Q('.015'),Q('.02'),Q('.025'),Q('.03'),Q('.04'),Q('.05'),Q('.06'),Q('.08'),Q('.1'),Q('.15'),Q('.2'),Q('.3'),Q('.5')]:
  val=k*(A-(162-wm)*g-4*mu*mu*J)+D/(4*k)
  # positive M bound, W coefficient may be positive
  cpos=AHI/4-(162-81*TA/4)*k
  mp=min(mp,val+max(F(0),cpos)*(gu-g))
  mn=min(mn,val) 
 if max(products)+mp < ALO*max(g,gl) or min(products)-mn > AHI*gu:return None
 return zs,zh,tl,th,J,g,Y,lam,mu,lq,yq
def gap(data0,b):
 zs,zh,tl,th,J,g,Y,lam,mu,lq,yq=data0
 kap=9*b*b-th;emax=th+EPSILON;den=9-th/(b*b)-6*TA*(1-b*b)
 score_credit=pairlow(lq,yq,b)
 prev=F(0)
 for gamma in [Q(x) for x in ['.70','.75','.80','.85','.90','.95'] if Q(x)>b]:
  f=1-kap/(9*gamma*gamma-th)
  score_credit+=(f-prev)*pairtail(lq,yq,gamma);prev=f
 YH=Y-4*mu*mu*score_credit
 if YH<=0:return F(100)
 G2=Q('.346971');choices=[]
 zf,zhf,guf,glf,G2f,kapf,Yf,df,ef,taf=map(float,(zs,zh,gu,max(g,gl),G2,kap,YH,den,emax,TA))
 Df=float(6*(ELL-EPSILON))
 for ts in ['.25','.30','.35','.40','.45','.5','.55','.6','.65','.7','.75','.8','.85','.9','.95']:
  tf=float(ts);cf=taf/(tf*df)
  for et in ['.2','.35','.5','.75','1','1.5','2','3']:
   eta=float(et)
   if cf*(3+eta)>1/6:continue
   gs=min(max(eta*zhf/2,glf),guf)
   Rf=zf-G2f/eta-gs+gs*gs/(eta*zhf)
   af=(1-tf)*kapf/Yf;bf=6/zhf+36*cf*Rf/(zhf*zhf if Rf>=0 else zf*zf);Cf=1+6*cf
   low=af*(zf-6*ef)**2/ef+bf*ef if af*zf*zf>=(36*af+bf)*ef*ef else 2*zf*math.sqrt(af*(36*af+bf))-12*af*zf
   low2=af*Df*Df/ef+bf*ef if af*Df*Df>=bf*ef*ef else 2*Df*math.sqrt(af*bf)
   choices.append((max(low,low2)-Cf,ts,et))
 val=F(-100)
 for _,ts,et in sorted(choices,reverse=True)[:4]:
  theta,eta=Q(ts),Q(et);c=TA/(theta*den)
  if c*(3+eta)>F(1,6):continue
  gs=min(max(eta*zh/2,max(g,gl)),gu)
  Rlo=zs-G2/eta-gs+gs*gs/(eta*zh)
  A=(1-theta)*kap/YH;B=6/zh+36*c*Rlo/(zh*zh if Rlo>=0 else zs*zs);C=1+6*c
  low=A*(zs-6*emax)**2/emax+B*emax if A*zs*zs>=(36*A+B)*emax*emax else 2*zs*(root(A*(36*A+B))-F(1,SCALE))-12*A*zs
  D0=6*(ELL-EPSILON)
  low2=A*D0*D0/emax+B*emax if A*D0*D0>=B*emax*emax else 2*D0*(root(A*B)-F(1,SCALE))
  val=max(val,max(low,low2)-C if zs>=6*emax else low2-C)
 return val
def solve(b):
 initial=checked=refined=0;worst=F(100);arg=None
 for i in range(326):
  zl=F(i,40);zh=min(root(qcap),zl+F(1,40))
  if zl>=zh:continue
  for t in range(ceil(T*200)):
   tl=F(t,200);th=min(T,tl+F(1,200))
   d=bounds(zl,zh,tl,th,Q('-.8'),Q('1.775'))
   if d is None:continue
   initial+=1
   v=gap(d,b)
   if v>0:
    if v<worst:worst,arg=v,(zl,zh,tl,th,Q('-.8'),Q('1.775'))
    continue
   refined+=1
   stack=[(Q('-.8'),Q('1.775'),0)]
   while stack:
    ml,mh,dep=stack.pop()
    if ml<0<mh:
     stack.extend([(ml,F(0),dep+1),(F(0),mh,dep+1)]);continue
    d=bounds(zl,zh,tl,th,ml,mh)
    if d is None:continue
    checked+=1;v=gap(d,b)
    if v>0 or mh-ml<=Q('.025'):
     if v<worst:worst,arg=v,(zl,zh,tl,th,ml,mh)
    else:
     mid=(ml+mh)/2;stack.extend([(ml,mid,dep+1),(mid,mh,dep+1)])
 return dict(beta=str(b),gap=str(worst),approx=float(worst),boxes_initial=initial,refined=refined,checked=checked,worst=[str(x) for x in arg])
if __name__=='__main__':
 for b in map(Q,sys.argv[1:]):
  print(json.dumps(solve(b)),flush=True)

