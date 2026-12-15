"""Rational upper bounds on fifth and sixth chaoses of the mixed linear term."""
from coarse import data,q,shell,F,up,ceil,factorial,np,p3,p4,xyz,kernel
from collections import Counter

omega = (9,18,45)
rho = sum(q[shell.index(i)] for i in omega)
lam = F(".00165")
scale = 2**60
modes = [int(9*(x@x)) for x in xyz]
classes = np.array([shell.index(k) for k in modes])


def transfer():
    # Count all allowed ordered pairs (i,j) with output i by shell.
    rays = Counter()
    rays_by_i = {}
    lookup = {tuple(x):a for a,x in enumerate(xyz)}
    for i,I in enumerate(modes):
        for j,J in enumerate(modes):
            d = xyz[i]-xyz[j]
            P = int(9*(d@d))
            if tuple(sorted([I,J,P])) == omega:
                rays[I,J,P] += 1
                rays_by_i.setdefault(i, {})[j] = lookup[tuple(d)]
    assert len(rays) == 6 and set(rays.values()) == {24}
    return rays_by_i


def blocks():
    left,right = {},{}
    for u,idx in [(1,p3),(2,p4)]:
        terms,ix,_ = data[u]
        l,r = [],[]
        for seq,t,m,p in terms:
            W = kernel(t)**2/(q[seq[0]]*p)
            ave = sum(q[i] for i in (seq[0],)+seq[2:])/(u+1)
            l.append(ceil(scale*W))
            r.append(ceil(scale*W*ave**2))
        assert all(sum(y*t[2] for y,t in zip(weights,terms))<2**63 for weights in (l,r))
        left[u] = np.zeros((123,123,123),np.int64)
        right[u] = np.zeros((123,123),np.int64)
        np.add.at(left[u],(122-idx[:,0],idx[:,1],idx[:,2]),np.array(l,np.int64)[ix])
        np.add.at(right[u],(122-idx[:,1],idx[:,0]),np.array(r,np.int64)[ix])
    return left,right


def run():
    left,right = blocks()
    L = {u:m.sum(2) for u,m in left.items()}
    B = {v:m.sum(1) for v,m in right.items()}
    def norm(u,v,i):
        p = sum(int(x)*int(y) for x,y in zip(L[u][classes == i].sum(0),B[v]))
        return up(F(factorial(u+v+1)*p,scale**2))
    R4 = [norm(1,2,i)+norm(2,1,i) for i in range(len(shell))]
    R5 = [norm(2,2,i) for i in range(len(shell))]
    def transfer_norm(u,v):
        cost = [F() for k in shell]
        n = u+v+1
        for i,targets in transfer().items():
            I = classes[i]
            good = list(targets.values())
            extra_right = right[v][:,good].sum(1)
            for j,p in targets.items():
                J,P = classes[j],classes[p]
                extra_left = left[u][j][:,good].sum(1)
                dot = sum(int(a)*int(b) + u*int(c)*int(b) + (v+1)*int(a)*int(d)
                          for a,b,c,d in zip(L[u][j],B[v],extra_left,extra_right))
                cost[I] += q[J]/(q[I]*q[P])*F(factorial(n)*dot,scale**2)
        return [up(x)/(24*rho*lam) if x else F() for x in cost]
    G4 = [x+y for x,y in zip(transfer_norm(1,2),transfer_norm(2,1))]
    G5 = transfer_norm(2,2)
    p5 = [x+y for x,y in zip(R5,G4)]
    p6 = G5
    def show(name,V):
        val = up(sum(x*x for x in V))
        print(name,"per shell",*(round(float(x),9) for x in V),"total",float(val))
        return val
    show("R4",R4)
    show("R5",R5)
    show("G4",G4)
    x,y = show("p5",p5),show("p6",p6)
    assert x <= F(".006323302661") and y <= F(".000537059878")
    return x,y


if __name__ == "__main__":
    run()
