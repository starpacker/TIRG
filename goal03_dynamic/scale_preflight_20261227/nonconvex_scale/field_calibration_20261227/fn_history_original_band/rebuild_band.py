"""Minimal isolated original mathematical band source. Original files preserved and unmodified.
Adapter only supplies exact constants from GitHub propagation.py, gaussian.py, stein.py."""
from fractions import Fraction as F
from itertools import permutations,product
from pathlib import Path
from types import SimpleNamespace,ModuleType
import hashlib,json,sys,time
root=Path(__file__).resolve().parent
src=root/'source';goal=src/'goal03_dynamic'
for rel,blob,sha in json.load(open(src/'SOURCE_LEDGER.json')):
 b=(src/rel).read_bytes()
 assert hashlib.sha256(b).hexdigest()==sha and hashlib.sha1(b'blob '+str(len(b)).encode()+bytes([0])+b).hexdigest()==blob
# Provenance: goal03_sigma/propagation.py first 26 lines.
m=F('2.974');beta=F('.824');g=F('.02');zero=(0,0,0)
neg=lambda k:tuple(-v for v in k)
dot=lambda a,b:sum(i*j for i,j in zip(a,b))
order=tuple(sorted(k for k in product(range(-3,4),repeat=3)if dot(k,k)<=9))
assert len(order)==123
# static_bridge/gaussian.py
q={k:m+9*dot(k,k)for k in order}
lin=m-1-beta**2/2-sum(1/v for v in q.values())/2
bias=-beta-beta**3/6+sum((9*g*dot(k,k)-beta/2)/v for k,v in q.items())
def total(W):return tuple(map(sum,zip(*W))) if W else zero
# static_bridge/stein.py exact signed permutation maps.
transforms=[{x:tuple(v[i]*x[p[i]]for i in range(3))for x in order}for p in permutations(range(3))for v in product((-1,1),repeat=3)]
shim=ModuleType('joint')
shim.S=SimpleNamespace(order=order,zero=zero,neg=neg,dot=dot,total=total,q=q,lin=lin,bias=bias,transforms=transforms)
sys.modules['joint']=shim
sys.path.insert(0,str(goal/'density_band'))
from assemble import assemble
from product import gram
from stencil import ready,compare,build
from lift import canon
ref=json.load(open(goal/'density_high/checked.json'));exact=json.load(open(goal/'density_high/exact.json'))
work=root/'band144';work.mkdir(exist_ok=False)
# Strict mathematical fixture for nonzero representative, all-zero and one large ring, compares original two exact paths.
cols,groups=ready(144);assert len(cols)==ref['source']['n']==7959 and len(groups)==ref['source']['transverse']==1364
for u in list(groups)[:1]+[list(groups)[len(groups)//2],list(groups)[-1]]:
 a=build(u);l,i=groups[u][0];compare(u,l,a);print('fixture',u.hex(),l,flush=True)
print('ASSEMBLE_START',flush=True);t=time.monotonic()
meta=assemble(work,144,log=True)
assert json.loads(json.dumps(meta))==ref['source']
print('SOURCE_METADATA_EXACT',time.monotonic()-t,flush=True)
M,stats=gram(work,meta)
assert stats==ref['gram']
assert hashlib.sha256(M).hexdigest()==exact['matrix_sha256']
(work/'result.json').write_text(json.dumps(stats),encoding='ascii')
print('MATRIX_SHA_EXACT',stats,'seconds',time.monotonic()-t,flush=True)
