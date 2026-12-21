"""Quick receipt check or full recomputation in a private cache."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import subprocess,tempfile
from shift import *
from ellipse import support
def run(file):
    subprocess.run([sys.executable,'-B','-X','utf8',str(file)],check=True)
def validate():
    def read(k):return json.loads((stage/(k+'.json')).read_bytes())
    rec=read('response')
    M=np.zeros((3,4))
    for v in rec['parts'].values():
        matrix=np.asarray(v['matrix'])
        M[:,:3]+=matrix[:,:3];M[:,3]=matrix[:,3]
        np.testing.assert_allclose(fees(matrix)['fees'],v['fees'],rtol=2.e-11)
    np.testing.assert_allclose(M,rec['all']['matrix'],rtol=2.e-11)
    for k in ('norms','angular','mobility','ellipse','response'):
        report=read(k)
        x=report['joint'if 'joint'in report else 'all']
        np.testing.assert_allclose(fees(x['matrix'])['fees'],x['fees'],rtol=2.e-11)
    for e,d in read('signed').items():
        for n,ys in d.items():
            grams=np.array(list(ys.values()))
            assert np.linalg.eigvalsh(grams).min()>-1e-11
            C=grams.sum(axis=0)
            print(e,n,np.sqrt(C[0,0]),np.sqrt(C.sum()))
    # For independent point masses on the output frequency axis, the diagonal
    # response is the exact norm. A collinear family also cannot beat its peak.
    B=np.arange(1.,15.)[:,None]*np.arange(2.,8.)[None,:]/19
    X=np.stack([np.sin(B),np.cos(B),B])
    cap=support(X)
    assert np.all(np.linalg.norm(X,axis=-1).max(axis=1)<=cap+1.e-9)
    d=np.arange(1.,19.)
    assert support(np.diag(d)[None])[0]>=np.linalg.norm(d)-1.e-9
    np.testing.assert_allclose(support(np.eye(18)[None]),np.sqrt(18),rtol=1e-11)
    G=read('angular')
    assignment=Time(18)
    for E in selected():
        raw=G[code(E)]
        for tag,T in assignment.assignment(E).items():
            A=np.zeros((10,len(T)))
            for m,rows in raw['gram'].items():
                X=np.einsum('ti,nij,tj->nt',T,rows,T,optimize=True)
                A[int(m)]=np.sqrt(np.maximum(X,0)).sum(axis=0)
            np.testing.assert_allclose(A@f.Nodes(10).w,raw['shapes'][tag],rtol=2.e-7,atol=1.e-10)
    A=np.array(read('mobility')['joint']['matrix'])
    M[:,:3]+=A[:,:3]
    return fees(M)
if __name__=='__main__':
    if '--full'in sys.argv:
        with tempfile.TemporaryDirectory(prefix='tirg-augmented-')as wd:
            os.environ['TIRG_PRE_D3']=wd
            for k in ['single','budget']:run(local/(k+'.py'))
            for k in ['pull','price','shift','norms','ellipse','angular','isolate']:run(stage/(k+'.py'))
    if '--full'in sys.argv or '--algebra'in sys.argv:
        for k in ['audit','cross','mobility']:run(stage/(k+'.py'))
    summary=validate()
    print(summary)
    file=stage/'joint.json'
    if '--store'in sys.argv:
        with file.open('x')as g:json.dump(summary,g,indent=1);g.write('\n')
    else:
        np.testing.assert_allclose(summary['fees'],json.loads(file.read_bytes())['fees'],rtol=2e-7)
