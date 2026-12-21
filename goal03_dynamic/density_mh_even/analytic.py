"""No forcing trajectory inputs. Use T4 moment algebra and radial polynomial bounds only."""
import clock as c
from clock import F,fac,comb,here,root,sys,json,fmt
sys.path.insert(0,str(root/'goal03r4_next/tangent_source'))
import radial as r
def u(k):
    v={(0,0,0):1}
    for _ in range(k):v=r.times(v,r.P)
    return F(sum(w*r.field(j,l,m)for (j,l,m),w in v.items()if j%2==0),r.S*r.d**k)
def coefficients():
    a=1-F('.03137')/2
    M={2:F('.037867'),4:F('.006400'),6:F('.004260'),8:F('.00587')}
    M.update({k:u(k)for k in range(10,19,2)})
    T={0:[F(1)]}
    for n in (2,4,6):
        U=[None]*(n//2+1)
        U[-1]=sum(comb(n,i)*a**(n-i)*M[n+2*i]/6**i for i in range(n+1))
        for j in range(n//2-1,-1,-1):
            U[j]=T[n-2][j]+F('1.04')*U[j+1]+r.mixed(n-2-2*j,2*j,True)
        T[n]=U
    return M,{k:T[k]for k in (2,4,6)}
def run():
    M,T=coefficients()
    c.moment.cache_clear()
    c.upper=T
    g=c.weighted_grid()
    return dict(U={str(k):fmt(v)for k,v in M.items()},
                E={str(k):[fmt(w)for w in v] for k,v in T.items()},
                pairs={str(k):c.trial(g,k)for k in (2,4,6)})
if __name__=='__main__':
    assert __debug__
    data=run()
    print(json.dumps(data,indent=1))
    dest=here/'analytic.json'
    if '--store'in sys.argv:
        with dest.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert data==json.loads(dest.read_bytes())
