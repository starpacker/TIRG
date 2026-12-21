"""Upper bounds only for order eight, contracting two 3-vertex blocks exactly."""
from check import F,prod,graphs,matchings,root,first,pairs,add,G,lcm,comb,json
from graphs import combinations,opp
from functools import cache
from math import isqrt
from pathlib import Path

nodes=set(range(8))
# Each weight below has common denominator lcm.
g=[500*v for v in G]
one=[lcm]*len(g)
P0=[sum(g[i]*g[j] for i,j in p) for p in pairs]
P1=[sum(one[i]*g[j] for i,j in p) for p in pairs]
flat={(False,False):max(v*w for v,w in zip(g,P0)),
      (True,False):max(v*w for v,w in zip(g,P1)),
      (True,True):max(v*w for v,w in zip(one,P0))}


@cache
def end(shape,marked,inside):
    # Three vertices A,B,C. In a path AB carries the possible internal mark.
    # In a triangle choose BC as the possible internal mark.
    # With doubled AB, 'inside' means one of its copies is marked, else BC.
    if shape==(1,1,2):
        A,B=(one,P0) if inside else (g,P1 if marked else P0)
        z=P1 if marked else P0
        y=one if marked and not inside else g
        return sum(r*A[i]**2*B[i]*y[j]*g[k]**2*z[k] for i,j,k,r in first)
    if shape==(1,2,3):
        bc=one if marked and not inside else g
        a=one if marked and not inside else g
        ab=P1 if inside else P0
        c=P1 if inside else P0
        return sum(a[i]*bc[i]**2*ab[i]**2*c[i] for i in range(len(g)))
    assert shape==(2,2,2)
    bc=one if inside else g
    a=one if marked else g
    b=one if marked and not inside else g
    total=0
    for i,j,k,r in first:
        v=sum(bc[p]*g[d]*g[e] for p,(d,e) in enumerate(zip(add[j],add[opp[k]]))
              if d>=0 and e>=0)
        total+=r*a[i]*b[j]*b[k]*v**2
    return total


def plans(E):
    inc=[{i for i,e in enumerate(E) if v in e} for v in nodes]
    parts={}
    for S in combinations(nodes,3):
        S=frozenset(S)
        I={i for i,(u,v) in enumerate(E) if u in S and v in S}
        shape=tuple(sorted(len(inc[u]&I) for u in S))
        if not shape[0]:continue
        assert shape in [(1,1,2),(1,2,3),(2,2,2)]
        inner=I
        if shape==(1,2,3):inner={i for i in I if E.count(E[i])==2}
        parts[S]=(shape,frozenset(inner))
    def single(u,past):
        inputs={e for e in inc[u] if past.intersection(E[e])}
        if len(inputs)==1:return next(iter(inputs))
        if len(inputs)==2:return next(iter(inc[u]-inputs))
        return None
    choices=set()
    for left,A in parts.items():
        for right,B in parts.items():
            if not left.isdisjoint(right):continue
            p,q=nodes-left-right
            # Swapping left and right also covers the opposite order of p,q.
            i,j=single(p,left),single(q,right)
            if i is not None and j is not None:choices.add((A,B,i,j))
    assert choices
    return choices


def upper(choices,M):
    marked=bool(M)
    def v(part):
        sh,internal=part
        return end(sh,marked,not M.isdisjoint(internal))
    d=min(v(A)*v(B)*flat[marked,i in M]*flat[marked,j in M] for A,B,i,j in choices)
    t=isqrt(d)
    t+=t*t<d
    assert (t-1)**2<d<=t*t
    return F(t,lcm**12)


def run():
    ref=json.loads((Path(__file__).resolve().parent/'checked.json').read_bytes())
    def prior(key,mixed):
        def m(n):
            return F(ref[str(n)][key])* (prod(range(1,n,2)) if mixed else 1)
        # All partitions of eight into nonempty blocks of sizes <=6.
        return 28*m(2)*m(6)+35*m(4)**2-420*m(2)**2*m(4)+630*m(2)**4
    x=prior('cubic_moment',False)
    y=prior('projection_moment',True)
    rows=[]
    count=marked=0
    for E,(a,aut) in graphs(8):
        choices=plans(E)
        m=matchings(E,8)
        c=upper(choices,set())*6**8*a
        d=sum(upper(choices,set(M)) for M in m)*2**8*a
        x+=c
        y+=d
        count+=a*6**8
        marked+=a*2**8*len(m)
        rows.append(dict(edges=E,aut=aut,matchings=len(m),cubic_upper=str(c),marked_upper=str(d)))
    assert len(rows)==16 and count==95057867520 and marked==109428480
    return dict(cubic_upper=root(x,8),projection_upper=root(y/105,8),
                cubic_moment_upper=str(x),projection_moment_upper=str(y/105),graphs=rows)


if __name__=='__main__':
    assert __debug__
    print(json.dumps(run(),indent=1))
