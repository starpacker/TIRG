"""4-way true Jp/J²/JM/Jc Gaussian response isolation, same frozen A movie."""
from four_helpers import *
# Reuse previously frozen two tests exactly and only add n=3,4 filtered source moments.
prev=json.load(open(P/'FROZEN_TWO_TESTS.json'));m0=prev['radial']['mode'];t0=prev['radial']['lag']
def cross(t):return [(0,t,0),(2,t,0),(1,0,1),(1,0,1)]
def radial(m,t):return [(m,0,0),(m,0,0),(m,0,1),(m,t,1)]
def F(x,y,t):return (iv.exp(-x*t)-iv.exp(-y*t))/(y-x)
def det(A):
 n=len(A);z=I(0)
 from itertools import permutations
 for p in permutations(range(n)):
  odd=sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2
  z+=(-1 if odd else 1)*math.prod(A[i][p[i]]for i in range(n))
 return z
def minor(A,i,j):return [[a for q,a in enumerate(row)if q!=j]for p,row in enumerate(A)if p!=i]
def absup(x):return max(abs(x.a),abs(x.b))
def bounds(A):
 d=det(A);assert 0 not in d
 cof=[[(-1)**(i+j)*det(minor(A,i,j))for j in range(4)]for i in range(4)]
 inv_f=iv.sqrt(sum(absup(x)**2 for row in cof for x in row))/min(abs(d.a),abs(d.b))
 # ||A^-1||2 <= ||A^-1||F, so 1/invF is certified lower sigma_min.
 return d,cof,1/inv_f
vals,errors,H=compute(iv,Q,h);assert all(0 in x for x in errors)
rows=[];tests=[]
# rebuild exact first radial; check old frozen normalization and weights are identical
factors=radial(m0,t0);rmap={k:ir(w)for k,w in odd_map(factors).items()};rb,rt,err=normalize(rmap)
assert str(rb)==prev['radial']['B'] and rt==prev['radial']['terms']
L=evaluate(iv,Q,h*t0)[2+3*m0];fac=rates[m0]**2*lam**4/ir(rb)
rrow=[-2*L*fac,I(8)/3*L*fac,L*fac,I(0)]
rows.append(rrow);tests.append(dict(kind='radial',mode=m0,lag=t0,B=str(rb),terms=rt,implementation_error=err))
A,B,C=rates;u=A+C;v=2*B
for n0 in (2,3,4):
 c=F(u,v,h*n0)/F(u,v,h)
 cmap=defaultdict(lambda:I(0))
 for k,w in odd_map(cross(n0)).items():cmap[k]+=ir(w)
 for k,w in odd_map(cross(1)).items():cmap[k]-=c*ir(w)
 b,ts,err=normalize(cmap)
 if n0==2: 
  # previous test's filter expression algebraically equivalent; rational rounding exact comparison.
  assert str(b)==prev['cross']['B']
  assert [(q['k_integer'],q['coefficient_rational']) for q in ts]==[(q['k_integer'],q['coefficient_rational']) for q in prev['cross']['terms']]
 fac=iv.sqrt(A*C)*B*lam**4/ir(b);z=H[n0-2]
 rows.append([-z[0]*fac,z[1]*fac,-z[2]*fac,-z[3]*fac])
 tests.append(dict(kind='cross_filtered',lag=n0,coefficient_h=enc(c),B=str(b),terms=ts,implementation_error=err))
d,cof,smin=bounds(rows)
# cofactor column zero dot A = (det(A),0,0,0); freeze exact rational rounded weights.
co=[row[0]for row in cof];sign=1 if d.a>0 else -1
scale=sum(max(abs(x.a),abs(x.b))for x in co)
c_exact=[sign*x/scale for x in co]
rr=[Fr(round(((float(x.a)+float(x.b))/2)*10**18),10**18)for x in c_exact]
L1=sum(abs(x)for x in rr);rr=[x/L1 for x in rr]
outrow=[sum(ir(w)*row[j]for w,row in zip(rr,rows))for j in range(4)]
assert outrow[0].a>0
impl=up(sum(ir(abs(w))*I(x['implementation_error'])for w,x in zip(rr,tests)))
# certified perturbation upper budget for 4x4 if all entry uncertainties equal eta: ||E||F≤4eta.
# direct coefficient-null condition uses ℓ1-normalization; for uniform eta each projected response error≤eta.
smax=iv.sqrt(sum(absup(x)**2 for row in rows for x in row))
out=dict(scope='four bounded same-five-frame A tests source only, exact Gaussian matching coordinates [Jp,J²,JM,Jc]; no interacting experiment or transfer claim',
source_two_tests_sha256=hashlib.sha256((P/'FROZEN_TWO_TESTS.json').read_bytes()).hexdigest(),
source_zip_sha256=prev['source_zip_sha256'],dimensionless_h=prev['dimensionless_h'],frequency=prev['frequency'],coordinate_order=prev['coordinate_order'],columns=['Jp','J2','JM','Jc'],
tests=tests,response_matrix=[[enc(x)for x in row]for row in rows],determinant=enc(d),
sigma_min_certified_lower=lo(smin),sigma_max_certified_upper=up(smax),condition_upper=up(smax/smin),uniform_entry_error_preserving_rank=lo(smin/4),
isolate=dict(weights=[str(x)for x in rr],response={k:enc(x)for k,x in zip(['Jp','J2','JM','Jc'],outrow)},implementation_expectation_error=impl,
source_null_certificate='exact cofactor weights annihilate last three columns; frozen rounded rational weights pay explicit interval residuals; ℓ1 weights normalized=1',cofactor_intervals=[enc(x)for x in co]),
symbolic_polarization_checks=[real_fixture(cross(3)),real_fixture(cross(4))])
assert all(out['symbolic_polarization_checks'])
(P/'FROZEN_FOUR_TESTS.json').write_text(json.dumps(out,indent=2)+'\n')
print('matrix',out['response_matrix']);print('det',out['determinant'],'sigma',out['sigma_min_certified_lower'],'condition',out['condition_upper']);print('isolate',out['isolate'])
