"""Complete true passive charge-2b Gram intervals by certified fourth IBP.
No physical expectation or sampling. Reuses exact integer Wick and true Schur dependency."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import runpy, contextlib,io, json,hashlib
root=Path(__file__).resolve().parent.parent
with contextlib.redirect_stdout(io.StringIO()):
 env=runpy.run_path(str(root/'fn_history_R3_passive_gram_sign/verify.py'))
rr=env['rr']; moment4=env['moment4']; sqrtup=env['sqrtup']; expupper=env['expupper']; s=env['s'];sr=env['sr'];d=env['d'];W=env['W'];WS=env['WS'];m=env['m'];Dupper=env['Dupper'];sig=env['sig'];C=env['C'];C2=env['C2'];Z2=2*sum(s(k)**2 for k in W); Wnorm2=sum(v*v for v in C2.values())/24+d*d*Z2/4;Zupper=1+(Dupper-1-C)/C**2*Wnorm2
orb=lambda k:tuple(sorted(map(abs,k)))
q=(2,2,0);sub=lambda p,z:tuple(x-y for x,y in zip(p,z));add=lambda p,z:tuple(x+y for x,y in zip(p,z));neg=lambda p:tuple(-x for x in p)
pairs=[(p,sub(q,p)) for p in W if sub(q,p) in WS and p<=sub(q,p)]
assert len(pairs)==23
# Charge zero and |k|²=9 have distinct O_h orbits; do NOT assume all same shell equal.
orbits=sorted(set(orb(k)for pair in pairs for k in pair))
caps={}
for k in orbits:
    norm=sqrtup(sqrtup(Dupper*moment4(k)))
    caps[k]=norm
assert len(caps)==10
assert caps[orb((1,0,0))]==env['w4'][(1,0,0)]
assert caps[orb((1,1,0))]==env['w4'][(1,1,0)]
assert caps[orb((1,2,0))]==env['w4'][(1,2,0)]
PL={k:rr['floor'](1/(rr['a'][k]+rr['u']*rr['zU']/2)) for k in W}
PU=rr['PU']; cv=rr['cov2']; w=lambda k:caps[orb(k)]
firstupper=lambda k:1-PL[k]/s(k)
firstlower=lambda k:1-PU[k]/s(k)
def outward(x,up=False,n=16):
    D=10**n
    num=(-(-x.numerator*D//x.denominator) if up else x.numerator*D//x.denominator)
    assert (F(num,D)>=x if up else F(num,D)<=x)
    sg='-' if num<0 else ''; mag=abs(num); return sg+str(mag//D)+'.'+str(mag%D).zfill(n)
def interval(l,u):
    assert l<=u
    return [outward(l),outward(u,True)]
def offdiag(i,j):
    # E conjugate(f_i) f_j; all 4 derivative charges sum zero
    roots=tuple(neg(p)for p in pairs[i])+pairs[j]
    assert all(sum(p[k]for p in roots)==0 for k in range(3))
    assert all(add(roots[a],roots[b])!=(0,0,0) for a,b in combinations(range(4),2))
    Aup=sum(firstupper(k)for k in roots);Alo=sum(firstlower(k)for k in roots)
    # B=3 pair partitions. C=6 unordered derivative pairs and their complement.
    Bup=sum(cv[add(roots[0],roots[k])]/4 for k in (1,2,3))
    Cup=F(0)
    for a,b in combinations(range(4),2):
      rem=[k for k in range(4)if k not in (a,b)]
      Cup+=sqrtup(cv[add(roots[a],roots[b])]/4)*w(roots[rem[0]])*w(roots[rem[1]])
    Dup=F(1);prod=F(1)
    for k in roots:Dup*=w(k);prod*=s(k)
    Btotal=Aup+Bup+Cup+Dup
    l=prod*(-1+Alo-Cup-Dup);u=prod*(-1+Btotal)
    return l,u,Btotal
def diag(i):
    p,q=pairs[i]
    G=(2 if p==q else 1)*s(p)*s(q)
    # Unnormalized rank-one W4 diagonal (s_p*s_q)^2, plus W2 ratio d(s_p+s_q).
    momentW=(s(p)*s(q))**2/G+d*(s(p)+s(q))
    lo=G/(expupper(momentW)*Zupper)
    hi=(2*sr(p)*PU[p] if p==q else (sr(p)*PU[q]+sr(q)*PU[p])/2)
    assert lo>0
    return lo,hi
N=len(pairs)
mat=[[None]*N for _ in range(N)];rows=[];statuses={}
for i in range(N):mat[i][i]=interval(*diag(i))
for i,j in combinations(range(N),2):
    lo,hi,Rup=offdiag(i,j)
    mat[i][j]=mat[j][i]=interval(lo,hi)
    stat='negative' if hi<0 else ('positive' if lo>0 else 'unresolved')
    statuses[stat]=statuses.get(stat,0)+1
    rows.append({'i':i,'j':j,'interval':mat[i][j],'status':stat,'R_upper':outward(Rup,True)})
ia=pairs.index(((1,0,0),(1,2,0)));ib=pairs.index(((1,1,0),(1,1,0)))
lo,hi,Rup=offdiag(min(ia,ib),max(ia,ib))
assert F(-68,10**7)<lo<hi<F(-7,10**7)
assert sum(statuses.values())==253
summary={'pairs':N,'orbits':len(orbits),'entries':statuses,'closure_indices_zero_based':[ia,ib],'closure_interval':interval(lo,hi),'negative_neighbor_indices':{str(k):[i for i in range(N)if i!=k and F(mat[k][i][1])<0]for k in [ia,ib]},'strongest_negative':sorted((r for r in rows if r['status']=='negative'),key=lambda r:F(r['interval'][1]))[:10]}
out={'scope':'true original R3 passive r=u=1, actual Gram intervals; no finite-h direction claim','dependencies':{str(x.relative_to(root)):hashlib.sha256(x.read_bytes()).hexdigest() for x in [root/'fn_history_R3_passive_gram_sign/verify.py',root/'tirg_actual_passive_charge_schur_moments/refine.py',root/'tirg_actual_passive_charge_schur_moments/LEDGER.json']},'caps_by_cubic_orbit':{str(k):outward(v,True)for k,v in caps.items()},'basis_pairs':pairs,'matrix_intervals':mat,'offdiag_audit':rows,'summary':summary}
Path(__file__).with_name('LEDGER.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(summary,indent=2))
