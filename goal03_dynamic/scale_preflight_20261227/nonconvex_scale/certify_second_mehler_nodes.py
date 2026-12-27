"""Rational quadrature certificate for second leading Hodge correction."""
from certify_mehler_jacobi_nodes import certify
import json
from pathlib import Path
if __name__=='__main__':
 out=dict(scope='exact rational Gauss-Jacobi second leading correction quadrature; no physical expectation',rows=[certify(2,10),certify(4,19)])
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
 print([{k:v for k,v in row.items()if k!='nodes'}for row in out['rows']])
