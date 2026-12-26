"""Exact hidden-centered potential for the actual third-score polynomial G.
Potential degree <=5, all scalar cubic orbit representatives counted exactly.
No integration of a potentially nonnormalizable exponential tilt.
"""
from conditional_lift import *
from math import comb
def main():
    masses=Counter();vis=Counter();visible={};count=Counter();hidden_words=Counter()
    for W,size in fh.reps():
        n=len(W);k=fh.neg(W[0]);H=W[1:];d=n-1
        C=(hd.e0 if k==O else F()) if d==0 else hd.e1 if d==1 else hd.g(k,*H) if d==2 else F(-1,6) if d==3 else F()
        p=(C+fh.P(k,H)+S[W])/n
        val=p*fac(n)/multi(W)
        m=val*val*wc(W)
        masses[n]+=size*m;count[n]+=size
        if not any(hd.K[i] not in (9,18,45) for i in W):
            b=bytes(fh.index[x]for x in W)
            for I in fh.images(b):
                Vword=tuple(fh.vectors[x]for x in I)
                if all(i in VS for i in Vword):
                    assert Vword not in visible
                    visible[Vword]=val
                    vis[n]+=m;hidden_words[n]+=1
    out=dict(scope='exact Gaussian potential mass after subtracting conditional Gaussian mean; no physical likelihood expansion',rank={str(n):dict(all=fmt(masses[n]),visible=fmt(vis[n]),hidden=fmt(masses[n]-vis[n]),words=count[n],vis_words=hidden_words[n]) for n in range(1,6)},hidden_gamma2=fmt(sum(masses.values())-sum(vis.values())),hidden_gamma_norm=fmt(tr.sq(sum(masses.values())-sum(vis.values()))),visible_coefficients=[[list(H),str(v)]for H,v in visible.items()])
    (here/'potential_mass.json').write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items()if k!='visible_coefficients'},flush=True)
if __name__=='__main__':main()
