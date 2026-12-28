"""Combine exact archived full passive-weak certificates, no new data."""
import json
from pathlib import Path
rows=[]
for r in (3,4,5):
 p=Path(f'fn_history_R{r}_proof/R{r}_FULL_CERTIFICATE.json' if r<5 else 'R5_ACTUAL_KB_FULL_LEDGER.json')
 j=json.loads(p.read_text())
 for z in j['rows']:
  a,b=z['K_interval'] if r<5 else z['actual_full_static_KB_interval']
  pair=z['pair'];expected='positive' if pair==5 else 'negative'
  sign='positive' if a>0 else 'negative' if b<0 else 'unresolved'
  assert sign==expected,(r,z)
  rows.append(dict(R=r,root=z['root'],pair=pair,interval=[a,b],sign=sign,margin=min(abs(a),abs(b)),source=str(p)))
assert len(rows)==18 and len({(x['R'],x['root'],x['pair'])for x in rows})==18
obj=dict(scope='independent conjugate-field/mass-calibrated finite continuous even passive R3/R4/R5 weak B first-order static generator antisymmetry, not active finite-drive KL or theta or Gate D',strict_count=18,minimum_margin_by_R={str(r):min(x['margin']for x in rows if x['R']==r)for r in (3,4,5)},rows=rows)
Path('R345_FULL_STATIC_WEAK_B_LEDGER.json').write_text(json.dumps(obj,indent=2)+'\n');print(obj['minimum_margin_by_R'])
