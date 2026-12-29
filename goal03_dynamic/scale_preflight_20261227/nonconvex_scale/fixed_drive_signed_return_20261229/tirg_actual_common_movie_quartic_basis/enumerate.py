"""Exact symmetry quotient of common two-mode, up to five frames; no data."""
from itertools import combinations_with_replacement, product
from collections import Counter
import json
def raw(n):
 pairs=list(combinations_with_replacement(range(n),2))
 ret=[]
 for i in range(2):
  ret += [(p,q,(),()) if i==0 else ((),(),p,q) for p in pairs for q in pairs]
 ret += [((p,),(q,),(r,),(s,)) for p,q,r,s in product(range(n),repeat=4)]
 return ret
def conjugate(a):return a[1],a[0],a[3],a[2]
def canonical(a):return min(a,conjugate(a))
def reversal(a,n):return tuple(tuple(sorted(n-1-x for x in v)) for v in a)
def span(a):return max(x for v in a for x in v)-min(x for v in a for x in v)+1
def stationary_normal(a):
 t=min(x for v in a for x in v)
 return canonical(tuple(tuple(x-t for x in v) for v in a))
def reversed_normal(a):return stationary_normal(reversal(a,span(a)))
def kind(a):return "mixed" if a[0] and a[2] else ("pure_b" if a[0] else "pure_c")
out=[]
for n in range(2,6):
 R=raw(n); real=set(map(canonical,R)); trfixed=sum(canonical(reversal(a,n))==a for a in real)
 norm=set(map(stationary_normal,real))
 odd=[]
 for a in sorted(norm):
  b=reversed_normal(a)
  assert b in norm and reversed_normal(b)==a
  if a<b:odd.append({"positive":a,"negative":b,"span":span(a),"kind":kind(a)})
 byspan=Counter(o["span"] for o in odd);bykind=Counter(o["kind"] for o in odd)
 out.append({"frames":n,"neutral_complex_monomials":len(R),"spatial_inversion_real_classes":len(real),"pre_stationarity_odd_dimension":(len(real)-trfixed)//2,"stationary_odd_basis_size":len(odd),"by_span":dict(byspan),"by_kind":dict(bykind),"basis":odd})
assert [i["stationary_odd_basis_size"] for i in out]==[5,22,61,130]
assert out[-1]["by_kind"]=={"pure_c":23,"pure_b":23,"mixed":84}
open("QUARTIC_BASIS.json","w").write(json.dumps(out,indent=2)+"\n")
for i in out:print({k:v for k,v in i.items() if k!="basis"})
