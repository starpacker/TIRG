"""Small deterministic cross-check of every high-order contraction."""
from high import *
from test_gram import enumerate_direct
def mini(i,n):
    group=sym[list(f.stab((i,)))]
    leg=122-idx[i]
    def can(H):return tuple(min(tuple(sorted(map(int,g[list(H)])))for g in group))
    h=[can([leg]+[61]*(n-1)),can([leg,52,70]+[61]*(n-3)),can([leg,leg,122-leg]+[61]*(n-3))]
    q=np.array([.3,-.7,.61])
    return np.array(h,np.uint8),np.tile(q[:,None],(1,30))
def run():
    rec={}
    with native_high()as fn:
        for i in (f.root[0],f.root[2]):
            group=sym[list(f.stab((i,)))]
            H,T=mini(i,6);R,V=mini(i,5)
            parts=run_gram(fn,i,(H,T),(R,V))
            g={k:enumerate_direct(group,X[:,0],P,d)for k,P,X,d in [('8',H,T,3),('7',H,T,2),('5',R,V,3)]}
            r={}
            for key,h,k in [('833','8','8'),('722','7','7'),('723','7','5')]:
                t=sum(v*g[k].get(z,0.)for z,v in g[h].items())
                y=np.sum(parts[key],axis=0)
                gap=float(np.max(abs(y-t))/abs(t))
                print(code((i,)),key,t,gap,flush=True)
                assert gap<1.e-9
                r[key]=dict(direct=t,split=np.array(parts[key])[:,0].tolist(),relative=gap)
            rec[code((i,))]=r
    return rec
if __name__=='__main__':
    q=run()
    if '--store'in sys.argv:
        with (owner/'audit.json').open('x')as g:json.dump(q,g,indent=1);g.write('\n')
