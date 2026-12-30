from signed import *
def cert(t,mmin,rho=None):
    gl=Q('.353');gu=Q('.526');qcap=Q('8.125')**2; Z=root(qcap)
    data=grid(gu);from functools import lru_cache
    @lru_cache(maxsize=None)
    def pair(lam,y): return floor_pair(data,lam,y)
    ks=list(map(F,[8,12,16,24,32,48,64,96,128,162]))
    best=F(-100);arg=None;num=0
    for zz in range(42):
      zl=F(zz,5);zh=min(Z,zl+F(1,5))
      if zl>=Z:continue
      for mm in range(42):
       lo=max(mmin,F(mm,20));hi=min(Q('1.775'),F(mm+1,20))
       if lo>=hi or lo*lo>zh:continue
       for tt in range(10):
        tlo=F(tt,40);thi=min(t,tlo+F(1,40))
        if tlo>=thi:continue
        w=AHI*hi;lam=zh/6-tlo
        if lam<=0:continue
        j=g=F(0);bad=False
        for _ in range(6):
         zmin=max(zl,lo*lo+j)
         if zmin>zh:bad=True;break
         zA=min(max(9*thi,zmin),zh);Ar=18*N+18*thi*zA-zA*zA
         Y=min([qcap-zmin*zmin]+[(Ar-(162-k)*max(g,gl)-(k-w)*g-4*(81*TA/(4*k))*lo*lo*j)/(1-81*TA/(4*k)) for k in ks if k>=w])
         if Y<4*lo*lo*j:bad=True;break
         j1,g1=pair(F(ceil(lam*100),100),F(ceil(8*Y),8));j,g=max(j,j1),max(g,g1)
        if bad:continue
        zmin=max(zl,lo*lo+j);d=zh-lo*lo-j;b=Y-4*lo*lo*j
        if d<0 or b<0:continue
        # mean feasibility lower
        c=zmin+2*j-18*thi
        lower=(lo*c if c>=0 else hi*c)-root(d*b)
        if lower>AHI*gu:continue
        # upper
        jmax=zh-lo*lo
        c=zh+2*jmax-18*tlo
        upper=(hi*c if c>=0 else lo*c)+root(d*b)
        if upper<ALO*max(g,gl):continue
        lamlo=max(Q('.095'),zmin/6-thi)
        K=2*zh-18*tlo
        u=min(max(K/2,lo*lo),hi*hi)
        C=Y+4*u*(K-u)-4*ALO*lo*max(g,gl)
        ratio=(AHI/18)*Q('1.2')*C/(24*lo*lamlo)
        num+=1
        if ratio>best:best=ratio;arg=tuple(float(v) for v in [zl,zh,lo,hi,tlo,thi,C,Y,lamlo])
    return best,arg,num
if __name__=='__main__':
 import sys;print(cert(Q('.234'),Q(sys.argv[1])))
