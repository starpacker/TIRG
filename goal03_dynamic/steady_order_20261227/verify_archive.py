"""Read-only archival verification; no sampling; no new statistical claim."""
from pathlib import Path
import hashlib,json
from fractions import Fraction as F
from decimal import Decimal,localcontext
base=Path(__file__).resolve().parent
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
n=0
for line in (base/'ARTIFACTS.sha256').read_text().splitlines():
 h,p=line.split('  ',1)
 assert sha(base/p)==h,p
 n+=1
print('Archive SHA records:',n,'PASS')
new=base/'tirg-direct-rank-20261227';old=base/'tirg-certificate-20261226'
plan=json.loads((new/'PLAN.json').read_text())
records=[json.loads(x)for x in (new/'ledger.jsonl').read_text().splitlines()]
assert sorted(x[0]for x in records)==list(range(plan['blocks']))
for k,size,h,*_ in records:
 p=new/f'part_{k:05d}.bin'
 assert p.stat().st_size==size and sha(p)==h
assert plan['blocks']*plan['rows_per_block']==plan['N']==6291456
rec=[json.loads(x)for x in (old/'ledger.jsonl').read_text().splitlines()]
assert len(rec)==len(set((x[0],x[1])for x in rec))==384
for t,b,size,h,*_ in rec:
 p=old/f'kind{t}_block{b:04d}.bin'
 assert p.stat().st_size==size and sha(p)==h
print('Raw receipts: 1536 new + 384 old PASS')
a=json.loads((new/'FINAL.json').read_text()); b=json.loads((new/'audit/INDEPENDENT_FINAL.json').read_text())
j=json.loads((new/'FINAL_JOINT_PRICE.json').read_text()); f=json.loads((new/'joint_terminal_third_tail_price.json').read_text())
assert [x['arm'] for x in a]==[x['arm'] for x in b]==[0,1]
for k in range(2):
 assert F(j['tail_moments_upper'][k])>=max(F(a[k]['S_upper']),F(b[k]['S_upper']))
assert F(f['B_lower_nat'])==F(j['B_lower_nat'])==F(plan['target_B_lower'])
assert not j['strict_ordering_pass'] and f['strict_ordering_pass']
assert F(f['upper'])==min(map(F,f['cuts'].values()))<F(f['B_lower_nat'])
# Independent high precision price check against displayed rational upper bounds.
# Use upper-rounded covariance moments and certified projection and residual bounds.
with localcontext() as c:
 c.prec=65
 D=Decimal
 aa,bb=map(D,j['conditional_covariance_at_1_3'])
 delta=D('0.0683464778063518926785329'); d=D('.008325572125495410659')/D(3).sqrt()
 x=(aa.sqrt()/125).sqrt()*(bb.sqrt().sqrt()+delta)
 hist=x*x/2+4*x*d/3+d*d
 tail=json.loads((old/'third_tail_reprice.json').read_text())
 for name,t in tail.items():
  value=D('.016')*(D(t['JS'])*(D('.000189530982018762940')+hist)+D(t['tail_rate']))
  assert value<=D(f['cuts'][name]),name
print('Final pricing: A <=', f['upper'], 'B >=', plan['target_B_lower'], 'conditional ordering PASS')
print('Scope: original finite-box continuous active steady five-frame ordering only. Gate D not passed.')
