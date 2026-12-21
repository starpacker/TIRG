"""Rank graph review, symmetric low-degree Hodge shift, exact arithmetic."""
from inspect_rows import *
from itertools import combinations_with_replacement as choices
from functools import cache
def prices():
    data=read('density_hodge_product/bins')
    assert data['scale']==upstream.scale
    B=[];sizes={};energies=[]
    for d,b in enumerate(data['bins']):
        row=[]
        for l,i in enumerate(b):
            mass={}
            for v,p,o in i:
                orbit=fac(3)*2**sum(t!=0 for t in v)//mul(v)
                assert orbit==o
                sizes[tuple(v)]=o
                mass[tuple(v)]=F(p,o*comb(d,l)*upstream.scale**2)
            row.append(mass)
        B.append(row)
        norms=[sum(sizes[k]*x for k,x in m.items()) for m in row]
        assert len(set(norms))==1
        energies.append(fac(d)*norms[0])
    @cache
    def pair(i,j,l,external):
        a=i-l if external else l
        b=j-l if external else l
        return sum((sizes[k]*x*B[j][b].get(k,0)for k,x in B[i][a].items()),F())
    D=Counter()
    for i,j in choices(range(7),2):
        for k,m in choices(range(7),2):
            if (i+j-k-m)%2:continue
            # Keep each vertex of an outer pair, account for the two swaps.
            mult=(1+(i!=j))*(1+(k!=m))
            for l in range(min(i,j)+1):
                degree=i+j-2*l
                if not degree:continue
                v=(k+m-degree)//2
                if not 0<=v<=min(k,m):continue
                for w in range(min(i-l,k-v)+1):
                    x=i-l-w
                    y=k-v-w
                    u=m-v-x
                    if min(u,x,y)<0:continue
                    assert u+y==j-l
                    T=[]
                    for a,b,c,d,e,f,o in ((i,j,k,m,l,v,True),(i,k,j,m,w,u,False),(i,m,j,k,x,y,False)):
                        T.append(pair(a,b,e,o)*pair(c,d,f,o))
                    wt=mult*fac(i)*fac(j)*fac(k)*fac(m)//(fac(l)*fac(w)*fac(x)*fac(y)*fac(u)*fac(v))
                    D[min(i,j,k,m),degree]+=wt*ur(min(T))
    target=read('density_hodge_product/checked')
    low=read('density_hodge_second/checked')
    h=read('density_hodge_second/first')
    sig=F(read('density_mark_center/mass_checked')['sigma'])
    assert [fmt(x) for x in energies]==target['energy']
    assert [fmt(sum(D[t,i]for t in range(7)),27)for i in range(1,13)]==target['variance']
    partial=[]
    for t in range(3):
        var=sum(x for (m,j),x in D.items()if m>=t)
        y=ur(sum(energies[t:])+sig*ur(var))
        extra=F(low['P']['L4'])*F(low['K']['L4'])*ur(F(1,2))
        if t==0:assert fmt(y)==target['rms']and fmt(y+extra)==target['Q']
        moment=sum(energies[:t])
        # For affine real vector fields the one-dimensional Gaussian moments
        # dominate, including a possibly nonzero mean at the uniform mode.
        root=ur(ur((3+sig*ur(F(105)))*moment**2))
        transfer=root*(F(h['H']['op_L4'])+F(low['K']['L4'])*ur(F(1,2)))
        partial.append(dict(shift_to_degree=t-1,gamma2=fmt(moment),L4_shift=fmt(root),
                           shifted_residual=fmt(y),cross=fmt(transfer),radius_twice=fmt(y+extra+transfer)))
    return partial
if __name__=='__main__':
    d=prices()
    print(json.dumps(d,indent=1))
    p=home/'result.json'
    if '--store' in sys.argv:
        with p.open('x')as f:json.dump(d,f,indent=1);f.write('\n')
    else:assert d==json.loads(p.read_bytes())
