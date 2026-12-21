"""Direct emission test for rank-preserving insertions and the lower-rank cross term."""
from middle import *
from audit_high import mini
def trial():
    rec={}
    T=spans_array((),raw())
    with middlelib()as lib0,native()as api:
        for i in (f.root[0],f.root[2]):
            fields={}
            H=[];V=[]
            for d in (4,5,6):
                h,t=mini(i,d)
                M=np.asarray([[1,-2],[.3,-.6],[d,d*d]],float)
                fields[d]=(encode(h.astype('u8')),M)
                H.extend(map(tuple,h));V.extend(M)
            sol=execute(lib0,i,fields)
            keys,op=prop(api,T,H,i,False)
            n,_,w=metrics(keys,i)
            mask=n==6
            v=np.array(V)
            E=w[mask]@((op[mask]@v)**2)
            F=w[mask]@((op[mask,-3:]@v[-3:])**2)
            np.testing.assert_allclose(E,sol['joint'],rtol=2e-10)
            np.testing.assert_allclose(F,sol['add'],rtol=2e-10)
            sol.update(direct=E.tolist(),single=F.tolist())
            print(f.abc[i],E,F)
            rec[f.abc[i]]=sol
    return rec
if __name__=='__main__':
    q=trial()
    if '--store'in sys.argv:
        with (owner/'middle_check.json').open('x')as h:json.dump(q,h,indent=1);h.write('\n')
