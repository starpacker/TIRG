"""Diagnostic only. Pick coefficients with a dense in-place factorization."""
from source import *
import numpy as np
from scipy.sparse import csr_matrix
from scipy.linalg.lapack import dposv
def propose(work,cols):
    n=len(cols)+1
    d=np.zeros(n)
    d[-1]=14.0
    gram=np.zeros((n,n),order='F')
    for pos in range(jo.NFILES):
        with (work/str(pos)).open('rb') as fp:
            ids={}
            size=fp.seek(0,2)//jo.fmt.size
            indices=np.empty(size,np.int32)
            rows=np.empty(size,np.int32)
            data=np.empty(size)
            wt=[]
            count=0
            for H,i,x in jo.records(fp):
                if not x:continue
                if not H:d[i]+=x/P;continue
                row=ids.get(H)
                if row is None:
                    row=ids[H]=len(ids)
                    wt.append((c.mul(H)*500**(len(H)+1)/(c.orbit(H)*prod(c.q[i] for i in H)*c.rate(H)))**.5)
                indices[count]=i
                rows[count]=row
                data[count]=x/P*wt[row]
                count+=1
            X=csr_matrix((data[:count],(rows[:count],indices[:count])),shape=(len(ids),n))
            del ids,indices,rows,data,wt
            G=(X.T@X).tocoo()
            gram[G.row,G.col]+=G.data
            del X,G
            if pos%32==31:print('Gram bins',pos+1,flush=True,file=sys.stderr)
    diag=np.sqrt(np.diag(gram))
    gram/=diag[:,None]
    gram/=diag[None,:]
    fac,sol,info=dposv(gram,d/diag,overwrite_a=1,overwrite_b=1)
    assert not info
    sol/=diag
    norm=(d@sol)**.5/abs(sol[-1])
    sol/=sol[-1]
    print('proposal center and norm',float(d@sol)-d[-1],norm,flush=True,file=sys.stderr)
    return [[h.hex(),str(round(float(sol[i])*U))]for i,h in enumerate(cols)]
if __name__=='__main__':
    work=Path(sys.argv[1])
    info=json.loads((work/'meta.json').read_bytes())
    coeff,cols=selection()
    assert info['controls']==len(cols)
    print(json.dumps(propose(work,cols),indent=1))
