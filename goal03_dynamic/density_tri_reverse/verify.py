"""Forward-source cross-check, native signed-Gram control, and integral check."""
from main import *
import exact
sys.path.insert(0,str(folder.parent/'density_tri_force'))
import budget
def ward(W,k):
    truth={bytes(idx[x]for x in w):v for w,v in marked(W,1).items()if v}
    assert budget.tri(k,'F'if len(W)==1 else 'G')==truth
def weight(t,a,b):
    return sum((-1)**k*t**(k+3)*(b**(k+1)-a**(k+1))/((b-a)*fac(k+3))for k in range(27))
def original(a,b):
    return sum((-1)**k*h**(k+1)*(b**(k+1)-a**(k+1))/((b-a)*fac(k+1))for k in range(27))
def checks():
    data=json.loads((folder/'checked.json').read_bytes())
    assert weights==tuple(F(i,1000)for i in (-115,-195,-920))
    with exact.tool()as api:
        for i,k in enumerate(legs3):
            j,l=legs3[:i]+legs3[i+1:]
            ch=data['channels'][str(K[k])]
            for W,key in [((k,),'F0'),((j,l),'G0')]:
                ward(W,i)
                z=exact.fourth(api,marked(W,-1))
                assert F(z['gauss2'])==F(ch[key]['gamma2'])
                assert F(z['gauss4'])<=F(ch[key]['gamma4'])
                print(K[k],key,z['norm'],ch[key]['rms'],flush=True)
            a,b=q[k],q[j]+q[l]
            for r,v in enumerate(ch['cells']):
                t=weight(h*F(8-r,8),a,b)-weight(h*F(7-r,8),a,b)
                assert 0<=F(v['weight'])-t<F('1.001e-21')
            u,v=3+K[k],6+K[j]+K[l]
            assert 0<=original(u,v)-F(ch['denominator_lower'])<F('1.001e-21')
if __name__=='__main__':checks()
