"""Independent replay of fixed vector-null held diagnostics from binary rows."""
import json,numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
r=json.loads((here/'hidden_mode_vector_movie_single.json').read_text());Y=np.load(here/'hidden_mode_vector_movie_202612270615.npz')['rows'][0,r['train']:]
out=[]
for row in r['results']:
    raw=Y[:,0];Z=Y[:,row['indices']]@np.array(row['coeff']);A=Y[:,-1];S=raw+Z
    RMS=np.linalg.norm(S)/np.sqrt(len(S));se=np.std(S*A,ddof=1)/np.sqrt(len(S))
    assert abs(RMS-row['levels'][0]['adjusted_RMS'])<1e-10 and abs(se-row['levels'][0]['adjusted_witness_SE'])<1e-12
    out.append(dict(name=row['name'],RMS=float(RMS),squared_gain=float(np.mean(raw**2)/np.mean(S**2)),witness_SE=float(se)))
d=dict(scope='independent numerical replay; shell variants fail to improve held scalar null',rows=out)
(here/'audit_hidden_vector_movie.json').write_text(json.dumps(d,indent=2)+'\n');print(d)
