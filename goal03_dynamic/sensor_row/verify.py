"""Check every projected derivative on a fixed complex Fourier pair. No sampling."""
import json
from pathlib import Path
import subprocess,sys
from fractions import Fraction as F
root=Path(__file__).resolve().parent
assert __debug__
from price import geometry,S,grid,o,neg,pairs

def test():
    # All intermediate complex components are integers smaller than 2^53.
    # Fields X_k=(824 delta_0 + G_k + W_k)/1000.
    G={i:complex(1+(grid[i]**2*11+5)%97,grid[i]) for i in S}
    W={i:complex(-7+(grid[i]**2*3+4)%31,-grid[i]) for i in S}
    X={i:824*(i==o)+G[i]+W[i] for i in S}
    for v in (G,W,X):assert all(v[neg(i)]==x.conjugate() for i,x in v.items())
    def conv(A,B,k):return sum(A[i]*B[l] for i,l in pairs[k])
    def get_c(key):
        terms,mu,slope=geometry(key)
        assert len(terms)==702
        norm=0
        for j,l,k,a in terms:
            # Differentiate both slots in +.02 sum_{u+v=j}(-9 u dot v)X_u X_v.
            pulse=sum(-180*sum(r*s for r,s in zip(u,v))*((u==l)*X[v]+(v==l)*X[u]) for u,v in pairs[j])
            target=-conv(X,X,k)+2*pulse
            assert (1000*a).denominator==1
            left=2*int(1000*a)*G.get(k,0)-conv(G,G,k)
            lin=2*int(1000*a)*W.get(k,0)-2*conv(G,W,k)
            quad=-conv(W,W,k)
            assert target==left+lin+quad
            norm+=int(target.real)**2+int(target.imag)**2
        return norm
    return {key:get_c(key) for key in ('A','B')}

if __name__=='__main__':
    ans=test()
    assert ans=={'A':15573915349548,'B':15201746384906}
    print('Exact-integer derivative squares at scale 2000000',ans)
    for name in ('price','gram','improve','reference'):
        actual=json.loads((root/(name+'.json')).read_bytes())
        if '--full' in sys.argv:
            data=subprocess.check_output([sys.executable,'-B','-X','utf8',str(root/(name+'.py'))])
            assert json.loads(data)==actual,name
        if name=='improve':
            for key,v in actual.items():
                for p,r in v['price'].items():
                    # Individual terms and the final quantity are rounded up separately.
                    assert sum(map(F,r['terms']))<=F(r['upper'])+F(5,10**13)
        print(name,'OK')
