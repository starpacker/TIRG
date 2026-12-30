from signed import *
from functools import lru_cache

def cert(t,M,max_nodes=100000):
    gu=Q('.526') if t<=Q('.234') else Q('.553')
    gl=Q('.353') if t<=Q('.234') else Q('.3429')
    qcap=(Q('8.125') if t<=Q('.234') else Q('9.230'))**2
    data=grid(gu); Z=root(qcap)
    ks=list(map(F,[8,12,16,24,32,48,64,96,128,162]))
    @lru_cache(maxsize=None)
    def pair(l,y):return floor_pair(data,l,y)
    def check(zlo,zhi,lo,hi,tlo,thi):
        # tau between -thi and -tlo.
        w=-ALO*lo
        lam=zhi/6-tlo
        if lam<=0:return F(100)
        j=g=F(0)
        def upper(A,j,g,zmin):
            vals=[qcap-zmin*zmin]
            for k in ks:
                if k<w:continue
                c=81*TA/(4*k)
                vals.append((A-(162-k)*max(g,gl)-(k-w)*g-4*c*lo*lo*j)/(1-c))
            return min(vals)
        for _ in range(7):
            zmin=max(zlo,lo*lo+j)
            if zmin>zhi:return F(100)
            zmaxA=min(max(9*thi,zmin),zhi)
            A=18*N+18*thi*zmaxA-zmaxA*zmaxA
            Y=upper(A,j,g,zmin)
            if Y<4*lo*lo*j:return F(100)
            j1,g1=pair(F(ceil(lam*400),400),F(ceil(8*Y),8))
            j,g=max(j,j1),max(g,g1)
        zmin=max(zlo,lo*lo+j)
        if zmin>zhi:return F(100)
        zmaxA=min(max(9*thi,zmin),zhi)
        A=18*N+18*thi*zmaxA-zmaxA*zmaxA
        Y=upper(A,j,g,zmin)
        d=zhi-lo*lo-j;B=Y-4*lo*lo*j
        if B<0 or d<0:return F(100)
        acoef=18*thi-zmin-2*j
        direct=hi*acoef if acoef>=0 else lo*acoef
        negM=root(d*B)
        # Combine same negative cubic residual with radial exact identity.
        for i in range(1,81):
            k=F(i,100)
            # Conservative upper on coeff of W=-4.5a-(162-81a²/4)k
            ck=AHI/4-(162-81*TA/4)*k
            if ck>0:continue
            cg=-k*(162-w)-ck
            # E G >= gl, g<=G. To maximize c_g*g+c_G*G,
            # use g lower if c_g<=0, or merge if c_g>0.
            cG=ck
            if cg>0:cG+=cg;cg=0
            assert cG<0
            bound=k*(A-4*lo*lo*j)+d/(4*k)+cg*g+cG*max(g,gl)
            negM=min(negM,bound)
        return ALO*max(g,gl)-direct-negM
    total=0;best=F(100);stack=[]
    tt=F(0)
    while tt<t:
        thi=min(t,tt+Q('.025'))
        stack.append((M*M,Z,M,root(Z),tt,thi,0));tt=thi
    while stack:
        zl,zh,lo,hi,tlo,thi,dep=stack.pop()
        total+=1
        if total>max_nodes:return None,total,best,'cap'
        if lo*lo>zh:continue
        hi=min(hi,root(zh))
        gap=check(zl,zh,lo,hi,tlo,thi)
        if gap>0:best=min(best,gap);continue
        if dep>=26:return False,total,gap,(zl,zh,lo,hi,tlo,thi)
        if zh-zl>2*(hi-lo):
            mid=(zl+zh)/2;stack.extend([(zl,mid,lo,hi,tlo,thi,dep+1),(mid,zh,lo,hi,tlo,thi,dep+1)])
        else:
            mid=(lo+hi)/2;stack.extend([(zl,zh,lo,mid,tlo,thi,dep+1),(zl,zh,mid,hi,tlo,thi,dep+1)])
    return True,total,best,''
if __name__=='__main__':
    import sys
    t,M=map(Q,sys.argv[1:])
    a=cert(t,M)
    print(float(t),float(M),a[:2],float(a[2]),a[3],flush=True)
