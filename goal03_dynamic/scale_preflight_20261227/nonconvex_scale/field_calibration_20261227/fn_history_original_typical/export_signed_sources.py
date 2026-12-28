# Reproduce existing 12-control frozen exact sources, not a new fit/search.
import contextlib,io,gzip,json
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
def run(name):
 ns={}
 t=Path(name).read_text()
 # Cache identical arithmetic in existing verification, no change in ranks or coefficients.
 if name.startswith('pentad'):
  t=t.replace('def norbit(w):','@lru_cache(None)\ndef norbit(w):',1).replace('def wgt(w):','@lru_cache(None)\ndef wgt(w):',1)
 if name.startswith('ell'):
  t=t.replace('\nimport numpy as np','\nimport numpy as np\nwgt=lru_cache(None)(wgt)\nnorbit=lru_cache(None)(norbit)',1)
 with contextlib.redirect_stdout(io.StringIO()):exec(compile(t,name,'exec'),ns)
 return ns
M=run('pentad_controls12.py');L=run('ell_controls12.py')
sources=[M['new'],L['new'],L['proj'](L['G']),L['S0']]
names=['M','ell','G','S0'];modes=M['modes'];idx={k:i for i,k in enumerate(modes)};q=M['q'];wgt=M['wgt']
G4=M['G'];s=M['s'];prod=M['prod']
def center(P):return sum(v*G4.get(w,F())*prod(s[k]for k in w)for w,v in P.items())
# Compact union of all nonzero neutral orbit representatives, source raw orbit totals.
rows=[];allw=sorted(set().union(*[set(P)for P in sources]),key=lambda x:(len(x),x))
for w in allw:
 if not w:continue
 vals=[P.get(w,F())for P in sources]
 if not any(vals):continue
 assert M['orbitkey'](w)==w
 code=bytes(idx[k] for k in w).hex()
 rows.append([code,str(sum(q[k]for k in w)),str(wgt(w)),[str(v)for v in vals]])
# exact source gram
def cov(P,T):
 return sum(v*T.get(w,F())*wgt(w)for w,v in P.items()if w and w in T)
gram=[[str(cov(x,y))for y in sources]for x in sources]
def freq(w):return sum(q[k]for k in w)
# direct quadratic matrix H_D inverse for original mass setting k=.357; d'_nu sign must be kept.
k=F('.357');alpha=(1-F('.632310375')-k)/k
def dp(w):
 nu=freq(w);return nu-144+(alpha*nu if nu>144 else 0)
assert all(dp(w)!=0 for w in allw if w)
direct=[[str(sum(v*T.get(w,F())*wgt(w)/dp(w)for w,v in P.items()if w and w in T))for T in sources]for P in sources]
data=dict(scope='original causal R3 exact frozen source coefficients, no new controls or samples',mode_order=modes,source_names=names,source_center=[str(center(P))for P in sources],zero_constant=[str(P.get((),F()))for P in sources],source_file_sha256={n:sha256(Path(n).read_bytes()).hexdigest()for n in ('pentad_controls12.py','ell_controls12.py','pentad_control.py')},row_schema=['canonical_hex','frequency','norm_weight_m_over_o_prodq','orbit_aggregate_coefficients'],rows=rows,gram=gram,direct_matrix_k357=direct,rank_counts={str(d):sum(len(bytes.fromhex(z[0]))==d for z in rows)for d in range(1,9)})
out=Path('SIGNED_SOURCE_ROWS.json.gz')
with gzip.open(out,'wt',compresslevel=6) as f:json.dump(data,f,separators=(',',':'))
print(json.dumps(dict(rows=len(rows),rank_counts=data['rank_counts'],sizes=[sum(v!=0 for w,v in P.items()if w)for P in sources],center=list(map(lambda x:float(F(x)),data['source_center'])),direct=[[float(F(x))for x in row]for row in direct],sha256=sha256(out.read_bytes()).hexdigest()),indent=2))
