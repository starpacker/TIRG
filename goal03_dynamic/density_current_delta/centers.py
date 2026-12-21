"""Use the shifted dual prices while preserving actual joint J and N support."""
from account import *
def cost(j,mask,n=2400):
    if j==0:source=read('density_outer/zero')
    else:
        assert j==10
        source=read('density_outer/joint')
    _,jmin,sig,B=data()
    y=source[mask]['lower_proof']
    dual,ball=constants()
    q=F(y['raw'])+F(y['inverse'])
    p=F(y['P'])
    assert min(q,p)>0
    shift=F(y['shift'])-F(1,10**15)
    # Both defects together are less than 2e-12.
    err=F(2,10**12)
    k=F(j,100)
    Y=F(source['budget'])
    tab=read('density_small_k/checked')[str(j)]
    U=F(tab['u']);cen=F(tab['center_norm_upper'])
    assert Y==B[k] and U>0
    dr=get('price')
    M=F(dr['J_plus_coefficient_N'])
    a=F(dr['coefficient'])
    worst=F(-100)
    for i in range(n):
        l=Y*i/n;v=Y*(i+1)/n
        # m=J+kE; on [l,v], these are simultaneous constraints.
        sigmax=min(sig,cen+root((Y-l)/U))
        j0=max(jmin,(l-k*144*(sigmax**2-F('.02')))/(1+k))
        if k:
            j0=max(j0,max((r*l-k*y)/(r-k) for r,y in B.items()if r>k))
        if j0>v:continue
        assert M>j0
        h=root(dual*(M-j0)/a)+sum(ball(sigmax))
        peak=max(l,min(v,Y*q/(q+p)))
        charge=root(q*peak)+root(p*(Y-peak))-shift+err
        if h+charge>worst:
            worst=h+charge
            info=dict(cell=i,minimum_J=floorstr(j0),sigma=up(sigmax),
                history=up(h),source=up(charge))
    return dict(upper=up(worst),partial={k:floorstr(v-worst)for k,v in anchors().items()},peak=info)
def evaluate():
    assert case=='2'
    return {mask:{str(k):cost(k,mask)for k in [0,10]}for mask in ['old','combined']}
if __name__=='__main__':dump('centers',evaluate())
