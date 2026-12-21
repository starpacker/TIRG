"""Save all-by-frequency lag data without dropping the inferred kinetic energy."""
from lag_cost import *
def prepare(work):
    out={}
    cases={}
    for label in ('a','ac','dac','d','dc','ddc'):
        grouped=channels(work/(label+'.npz'))
        symbol='a'if label in('a','ac','dac')else'd'
        x=combine(grouped)
        branch={str(key):float(norm(np.linalg.norm(t,axis=0)[None,:])[0])for key,t in grouped.items()}
        for (m,h,A,B,mk),w in grouped.items():
            k=label+str(m)
            if k not in out:out[k]=np.zeros_like(w)
            out[k]+=w
        for m in range(6,10):np.testing.assert_allclose(x[m],np.linalg.norm(out[label+str(m)],axis=0))
        print(label,norm(x)[6:],flush=True)
        cases[label]=dict(orders=norm(x).tolist(),terms=branch)
    return cases,out
def assemble(prefix,dst,label):
    cases,out=prepare(prefix)
    with (dst/(label+'.npz')).open('xb')as g:np.savez(g,**out)
    with (dst/(label+'.json')).open('x',encoding='ascii')as g:json.dump(cases,g,indent=1);g.write('\n')
if __name__=='__main__':
    assemble(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
