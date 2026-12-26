"""Replay frozen rational common-time pair combination, exact band hash and inverse multiply.
Independent scalar pricing loops, not relying on optimizer convergence."""
from pathlib import Path
import sys,json,gzip,hashlib
from fractions import Fraction as F
import numpy as np
root=Path('/tmp/tirg-active/goal03_dynamic/density_phase_current')
here=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import bounds as b
z=json.loads(gzip.decompress((here/'grids.json.gz').read_bytes()));lo=json.load(open(here/'low.json'));p=json.load(open(here/'price.json'))
def sha(path):
 h=hashlib.sha256()
 with open(path,'rb')as f:
  for x in iter(lambda:f.read(4<<20),b''):h.update(x)
 return h.hexdigest()
with np.load(here/'solution.npz')as f:x=f['c'].copy()
assert x.shape==(177558,) and max(abs(x))<19000
assert hashlib.sha256(x.tobytes()).hexdigest()==z['x_sha256']==lo['solution_sha256']
for n,count in [(7,2361188),(8,31142228)]:
 f=here/f'compact{n}.bin';r=z['stats'][str(n)]
 assert f.stat().st_size==count*24 and r['rows']==count and sha(f)==r['sha256']
bd=here.parent/'band144';expected=json.load(open(root.parent/'density_high/checked.json'))
assert json.load(open(bd/'head.json'))==expected['source']
assert sha(bd/'mat')==expected['gram']['matrix_sha256']
assert b.s.exact_mv(bd,[z['inverse']])[0]==z['product']
# Replay rational support functions with fixed stored parameters using scalar loops.
h=b.high(z);a,m,w=b.joint(z,h);h['negative_error']*=2;shift=b.sq(F(b.bl.read('density_outer/combined')['normalization']['energy']))*(F(lo['negative'])+h['negative_error'])+F(json.load(open(here/'audit_static_grid.json'))['source_mean_error_upper_micro'])
for sign in [-1,1]:
 rec=p['cost'][str(sign)];v=[F(1)]+[F(t,rec['denominator']) for t in rec['params']];T=v[5]
 direct=sum(v[i]*a[i,j]*v[j]for i in range(6)for j in range(6))
 inv=(b.sq(sum(v[i]*m[i,j]*v[j]for i in range(6)for j in range(6)))+sum(abs(x)*y for x,y in zip(v,w)))**2
 fee=(direct+2*abs(T)*h['cross_error']*(abs(1+v[3])+abs(v[2]))+inv)/(4*b.bl.k*abs(T))
 value=F(lo['center'][int(sign>0)])+sign*(fee+shift)
 assert (b.bl.upward if sign>0 else b.bl.downward)(value)==rec['bound']
 assert sign*T>0
 print(sign,rec['bound'],flush=True)
assert F(p['static_source_micro'][0])>0
print('Independent exact hashes, inverse product and frozen rational endpoints verified.',flush=True)
