"""Select a physical moment test in the orthogonal complement of all zero-mode tests."""
import kernel as k
from stein import *
from scalar import rt,fmt
def controls():
    groups=sorted(set(map(canon,k.tri)),key=lambda x:(rate(x),x))
    if '--large' in sys.argv:
        shells=sorted(set(map(canon,k.pair)),key=lambda x:(rate(x),x))
        for n in range(3):
            groups.extend(canon(S+(zero,)*n) for S in shells)
        groups.extend(canon(S+S) for S in shells)
    return groups
def marginal(d):
    a=Counter()
    z=Counter()
    for S,w in d.items():
        T=tuple(x for x in S if x!=zero)
        n=len(S)-len(T)
        if not T:a[n]+=w
        elif len(T)==2:
            r=9*g*dot(T[0],T[0])-beta/2
            z[n]+=2*cov(T)*r*w
            z[n+1]-=cov(T)*w
            if n:z[n-1]-=cov(T)*w*n/m
        elif len(T)==3:z[n]-=cov(T)*w
    out={('a',i):x for i,x in a.items() if i and x}
    out.update({('c',i):x for i,x in z.items() if x})
    return out,a[0]
def matrix(f):
    rows=[marginal(h) for h in f]
    g=[t[1] for t in rows]
    keys=sorted(set().union(*(set(t[0]) for t in rows)))
    M=[[r.get(z,F()) for r,_ in rows] for z in keys]
    def compress(L):
        mat=[list(x) for x in L]
        piv=[]
        for j in range(len(g)):
            i=len(piv)
            if i==len(mat):break
            s=max(range(i,len(mat)),key=lambda p:abs(mat[p][j]))
            if not mat[s][j]:continue
            mat[i],mat[s]=mat[s],mat[i]
            mat[i]=[w/mat[i][j] for w in mat[i]]
            for t in range(len(mat)):
                if t!=i:mat[t]=[x-mat[t][j]*w for x,w in zip(mat[t],mat[i])]
            piv.append(j)
        assert not any(any(a) for a in mat[len(piv):])
        return piv,mat[:len(piv)]
    piv,r=compress(M)
    return g,M,piv,r

def select(f):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.linalg import null_space
    g,M,piv,R=matrix(f)
    cols={}
    a=[]
    b=[]
    v=[]
    for j,row in enumerate(f):
        for w,x in row.items():
            if not w:continue
            a.append(cols.setdefault(w,len(cols)));b.append(j)
            v.append(float(x)*float(var(w))**.5)
    A=coo_matrix((v,(a,b)),shape=(len(cols),len(f))).tocsr()
    J=null_space(np.array(M,dtype=float))
    H=(A.T@A).toarray()
    c=J@np.linalg.solve(J.T@H@J,J.T@np.array(g,float))
    x=[F(f'{v:.10g}') for v in c]
    for j,r in zip(piv,R):
        x[j]=-sum(y*t for i,(y,t) in enumerate(zip(x,r)) if i not in piv)
    return x
def run():
    group=controls()
    f=[action(S) for S in group]
    if '--propose' in sys.argv:return list(map(str,select(f)))
    c=list(map(F,json.loads((k.here0/('large.json' if '--large' in sys.argv else 'test.json')).read_bytes())))
    total=Counter()
    for r,b in zip(f,c,strict=True):
        for w,x in r.items():total[w]+=b*x
    M,z=marginal(total)
    assert not M
    n2=sum(var(w)*x*x for w,x in total.items() if w)
    return dict(tests=len(group),control_orbits=len(total),mean=fmt(z),
               variance=fmt(n2,True),density_complement_lower=fmt(rt(z*z/n2)))
if __name__=='__main__':print(json.dumps(run(),indent=1))
