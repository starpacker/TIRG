"""Exact Wick-response minimization across all nonempty subsets of 12 triangles."""
from gauge_triplets import *
from gauge_gate import energy
from math import prod,lcm
from collections import Counter
from itertools import combinations
def bits(mask):
    return tuple(i for i in range(12) if mask>>i&1)
def xor_bits(k):
    s=0
    for v in k:s^=v
    return s
def build():
    hh=sorted({rep(k) for k in modes if high(k)})
    assert len(hh)==12
    h={k:1<<i for i,k in enumerate(hh)}
    t={k:1<<i for i,k in enumerate(vertices)}
    edge=[key(k) for k in hh]
    assert len(set(edge))==12 and all(i.bit_count()==2 for i in edge)
    gram_den=lcm(*(8+45*sq(i) for i in modes))
    d={k:(key(k),h.get(rep(k),0),gram_den//(8+45*sq(k)),sq(k)) for k in modes}
    tri=Counter();quart=Counter();wick_gate=Counter();wick_u=Counter();adj=Counter()
    for a,b in product(modes,repeat=2):
        i,u,x,ia=d[a];j,v,y,ib=d[b]
        s=tuple(-a[n]-b[n] for n in range(3))
        if s in d:
            k,w,_,_=d[s]
            if (i^j^k)==0 and (u^v^w):
                tri[u^v^w]+=x*y*dot(a,b)**2
        for c in modes:
            r=(s[0]-c[0],s[1]-c[1],s[2]-c[2])
            if r not in d:continue
            k,w,z,ic=d[c];l,p,hp,ir=d[r]
            m=u^v^w^p
            if (i^j^k^l) or not m:continue
            quart[m]+=x*y*z
            wick_u[m]+=x*y*z*hp
            wick_gate[m,tuple(sorted((ia,ib,ic,ir)))]+=1
            adj[m]+=1
    for mask in range(1,4096):
        m=xor_bits(edge[i] for i in bits(mask)).bit_count()
        assert bool(quart[mask])==((mask.bit_count(),m)==(2,2)),(mask,m,quart[mask])
        assert bool(tri[mask])==(mask.bit_count()==1)
        assert not quart[mask] or adj[mask]==48
    g=Counter()
    for (m,tag),count in wick_gate.items():g[m]+=count*energy(tag)
    assert len(quart)==24
    tables=[{m:x*factor for m,x in tab.items()} for tab,factor in (
        (tri,F(2*81*25,2500*4000*gram_den**2)), (quart,F(125,6*4000*gram_den**3)),
        (wick_u,F(625,24*gram_den**4)),(g,F(1)))]
    for m in quart:
        assert xor_bits(edge[j] for j in bits(m)).bit_count()==4-m.bit_count()
    return hh,edge,tables
def main():
    hh,edge,tabs=build()
    def projected(S,tab):
        return sum((v for m,v in tab.items() if not m&~S),F(0))
    cost,_=cells()
    assert projected(4095,tabs[0])==cost['full']
    def axis_share(i,j):
        common=edge[i]&edge[j]
        assert common.bit_count()==1
        return sq(vertices[common.bit_length()-1])==1
    cl=Counter()
    for m in tabs[1]:
        j=bits(m)
        label='cycle' if len(j)==4 else ('axis' if axis_share(*j) else 'diagonal')
        cl[(label,*(tab[m] for tab in tabs[1:]))]+=1
    print('Γ-odd monomials surviving full hidden signs')
    print('class, n, projected cubic normalized cost, Var(U), Var(F4)')
    assert len(cl)==2
    for (tag,c,u,g),n in sorted(cl.items()):print(tag,n,*map(float,(c,u,g)))
    assert len(set(tabs[0].values()))==1
    print('triangle normalized projected f, each',float(tabs[0][1]))
    print('S size, C/|S| best, count, Var(U)/|S| best, Var(F4)/|S| best')
    best=Counter()
    for k in range(1,13):
        rows=[(projected(m,tabs[1])/k,projected(m,tabs[2])/k,projected(m,tabs[3])/k,m)
            for m in range(1,4096) if m.bit_count()==k]
        best[k]=min(rows)
        assert (best[k][0]==0)==(k<=3)
        print(k,float(best[k][0]),sum(row[0]==best[k][0] for row in rows),
              float(min(r[1] for r in rows)),float(min(r[2] for r in rows)))
    masks=[m for m in range(1,4096) if m.bit_count()==3 and projected(m,tabs[1])==0]
    covers=[v for v in combinations(masks,4) if sum(v)==4095 and xor_bits(v)==4095]
    print('disjoint matchings of all edges, one exact partition',len(covers))
    for m in covers[0]:
        assert not projected(m,tabs[2]) and not projected(m,tabs[3])
        print('triangles with high legs',*[hh[j] for j in bits(m)])
    assert len(covers[0])==4
if __name__=='__main__':
    assert __debug__
    main()
