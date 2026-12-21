"""Condition the HS contractions on nonzero counts before symmetrization."""
from blocks import *
from math import gcd
import numpy as np
@cache
def nonzero(m):
    t=defaultdict(Counter)
    if m==0:t[(0,0,0)][0]=F(1)
    else:
        for z,a in nonzero(m-1).items():
            for j in ball:
                if not sq(j):continue
                b=t[add(j,z)]
                r=sq(j)
                for k,x in a.items():b[k+r]+=x/Q[j]
    return t
@cache
def kernels(d,s,t,c):
    # p is momentum of new legs, u that of the contracted ones.
    tt=nonzero(t);uu=nonzero(c)
    by=defaultdict(Counter)
    cnt=F(comb(d-s,t)*comb(s,c))/q0**(d-t-c)
    for p,tr in tt.items():
        if p!=rep(p):continue
        for u,ur in uu.items():
            i=add(p,u)
            if i not in Q:continue
            z=0 if not sq(i)else 1 if 9*sq(i)in cam else 2
            box=by[p,z]
            for a,x in ur.items():
                for b,y in tr.items():
                    box[a+sq(i),b]+=x*y*kernel2(d,a+b-sq(i))*cnt
    return by
@cache
def row(m,d,s,x,t,c):
    n=m+d-2*s
    l=m-s
    mscale=scale(m,d,s)*F(comb(s,c)*comb(l,x),comb(m,c+x))*F(comb(d-s,t)*comb(l,x),comb(n,t+x))
    ranks=[F()for _ in range(3)]
    for (p,z),mat in kernels(d,s,t,c).items():
        a=max(minenergy(x,p),x)
        a+=(sq(p)-a)%2
        if a>9*x:continue
        cap=sum(y/rate(n,a+b)for (e,b),y in mat.items())
        ranks[z]=max(ranks[z],mscale*cap)
    return [root(y)if y else F() for y in ranks]
def create(m,n):
    dst=defaultdict(F)
    # Combine nonzero marked outputs across pooled shells before triangle.
    for d in range(4):
        for s in range(d+1):
            if m+d-2*s!=n:continue
            for x,t,c in product(range(m-s+1),range(d-s+1),range(s+1)):
                b=x+t
                # Kernels for disjoint marker shell sets can share the output,
                # requiring the joint squared bound.
                weights=row(m,d,s,x,t,c)
                for z,y in enumerate([weights[0],root(weights[1]**2+weights[2]**2)]):
                    j=x+c+z
                    if j>=2:dst[b,j,z]+=y
    return dst
def matrix(m,n):
    data=create(m,n)
    W=[];vec=[]
    for b in range(n+1):
        sub=[];vv=[]
        for j in range(2,m+2):
            y,z=data[b,j,0],data[b,j,1]
            # y,cost on a zero marker, has a cap from the exact norm of P0 R Pcam.
            e=j+j%2
            Z=(m+1-j)*q0/rate(m+1,e)
            if j==m+1:
                assert y==0
            cap=F(1) if Z>=F(1,2) else root(4*Z*(1-Z))
            sub.append(min(root(y*y+z*z),cap*y+z))
            vv.append((ceil6(y),ceil6(z)))
        W.append(sub);vec.append(vv)
    return W,vec
def certify(A):
    # A has nonnegative rational entries. Use a rounded positive eigenvector,
    # then a rational Collatz bound on A^T A.
    x=np.array(A,dtype=float)
    _,_,V=np.linalg.svd(x,full_matrices=False)
    v=[max(1,round(10**12*abs(t)))for t in V[0]]
    t=[sum(w*z for w,z in zip(v,line))for line in A]
    g=[sum(w*z for w,z in zip(column,t))for column in zip(*A)]
    cap=max(u/a for u,a in zip(g,v))
    return dict(upper=ceil6(root(cap)),trial=v)
def screen():
    outs={}
    for m in range(3,8):
        block=[]
        for n in range(6,m+4):
            w,v=matrix(m,n)
            block+=w
            outs[f'{m}-{n}']=dict(matrix=[[ceil6(t)for t in r]for r in w],components=v,**certify(w))
        outs[str(m)]=certify(block)
    return outs
if __name__=='__main__':
    result=screen()
    for x,row in result.items():print(x,row['upper'])
    if '--store'in sys.argv:
        with (here/'counts.json').open('x',encoding='ascii')as w:json.dump(result,w,separators=(',',':'));w.write('\n')
    else:
        src=json.loads((here/'counts.json').read_bytes())
        for x,row in result.items():assert abs(float(row['upper'])-float(src[x]['upper']))<1e-7
