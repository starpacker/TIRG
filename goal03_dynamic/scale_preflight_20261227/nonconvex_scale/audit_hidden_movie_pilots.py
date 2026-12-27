"""Independent numerical replay of held RMS and witness covariance from fixed raw rows."""
import numpy as np,json
from pathlib import Path
here=Path(__file__).resolve().parent
r=json.loads((here/'centered_weak_movie_pilot.json').read_text());X=np.load(here/'centered_weak_movie_202612270612.npz')['rows'];cs=r['cs'];k=r['train'];a=[]
for l in range(2):
    y=X[l,k:];S=y[:,0];Z=y[:,1];A=y[:,-2];tr=X[l,:k]
    c=-np.dot(tr[:,0],tr[:,1])/np.dot(tr[:,1],tr[:,1]);assert abs(c-r['results'][l]['c_opt'])<1e-12
    V=np.column_stack([S,S+cs[1]*Z,S+c*Z,y[:,2:5]])
    rms=np.linalg.norm(V,axis=0)/np.sqrt(len(y));cov=V.T@A/len(A)
    assert np.max(abs(rms-r['results'][l]['score_RMS']))<1e-10
    assert np.max(abs(cov-r['results'][l]['score_witness_mean']))<1e-12
    a.append(dict(RMS_gain=float(rms[0]/rms[2]),variance_gain=float((rms[0]/rms[2])**2),witness_SE_gain=r['results'][l]['score_witness_SE'][0]/r['results'][l]['score_witness_SE'][2]))
s=json.loads((here/'nonlinear_hidden_null_pilot.json').read_text());Y=np.load(here/'nonlinear_hidden_null_202612270613.npz')['rows'];z=Y[s['training']:];b=[]
for row,idx in zip(s['results'],[[1],list(range(1,5)),list(range(1,13))]):
    vv=z[:,0]+z[:,idx]@np.array(row['coef']);rms=np.linalg.norm(vv)/np.sqrt(len(vv));G=z[:,-1]
    assert abs(rms-row['adjusted_RMS'])<1e-10
    assert abs(np.dot(vv,G)/len(G)-row['adjusted_witness'])<1e-12
    b.append(dict(name=row['name'],RMS_gain=row['raw_RMS']/rms,variance_gain=(row['raw_RMS']/rms)**2))
out=dict(scope='independent numerical replay of archived diagnostic rows, no physical weak coefficient',paired=a,nonlinear=b)
(here/'audit_hidden_movie_pilots.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
