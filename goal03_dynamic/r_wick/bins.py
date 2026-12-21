"""Bin partial momentum of R and the two groups of split external legs.
Values stored are integer numerators with common denominator U*48*multinomial.
"""
from basis import *
H={}
X=np.arange(-9,10,dtype=np.int32)
XYZ9=np.stack(np.meshgrid(X,X,X,indexing='ij'),axis=-1).reshape(-1,3)
XYZ9=XYZ9[np.sum(XYZ9**2,axis=1)<=81]
grid=np.full(31**3,-1,dtype=np.int32)
grid[XYZ9@np.array([961,31,1])]=np.arange(len(XYZ9))
assert np.array_equal(XYZ9[grid[code]],XYZ)
def k2(x):
    return np.sort(abs(x),axis=1)@np.array([100,10,1])
def card(j):return len(orbit((j//100,(j//10)%10,j%10)))

def group(P,x,z):
    # Pair (P,x) orbit. Reflect the first nonzero component along each axis,
    # then remove axis order. Every label lies between 0 and 189.
    y=np.where(P>0,x,np.where(P==0,abs(x),-x))
    b=np.sort(abs(P)*19+y+9,axis=1)
    ids,inv=np.unique(b@np.array([190*190,190,1]),return_inverse=True)
    masses=np.zeros(len(ids),np.int64)
    np.add.at(masses,inv.ravel(),z)
    out={}
    for label,v in zip(ids,masses,strict=True):
        a,b,c=tuple(int(label//190**j%190) for j in (2,1,0))
        p=(a//19)*100+(b//19)*10+c//19
        m=len({a,b,c})
        orbit_size=[0,1,3,6][m]*2**sum(i!=9 for i in (a,b,c))
        assert orbit_size%card(p)==0
        mass=int(v)*(48//orbit_size)
        peak,sq=out.get(p,(0,0))
        out[p]=max(peak,mass),sq+mass*mass*(orbit_size//card(p))
    return {p:[peak,isqrt(sq-1)+1] for p,(peak,sq) in out.items() if sq}

def get(n,data,total):
    for s in range(n+1):
        # s = number of external legs from this vector kernel.
        orders=[np.asarray(comb0,dtype=np.int32) for comb0 in combinations(range(n),s)]
        sums=np.zeros(31**3,dtype=np.int64)
        for i,w,hi in data:
            c=code[w].astype(np.int32)
            for sel in orders:
                idx=c[sel].sum(axis=0,dtype=np.int32)
                np.add.at(sums,idx,hi)
        t={}; hist=np.zeros(1000,dtype=np.int64)
        v=XYZ9@np.array([961,31,1])
        np.add.at(hist,k2(XYZ9),sums[v])
        norm=comb(n,s)
        assert hist.sum()==total*norm
        for p in np.flatnonzero(hist):
            p=int(p);m=card(p)
            assert 48%m==0
            t[p]=int(hist[p])*(48//m)
        H[f'{n}{s}0']={str(p):[z,z] for p,z in t.items()}
        for a in range(1,s//2+1):
            b=s-a
            # Joint histogram of momenta U,V. The maximum of both lengths
            # is 9 since the complement includes the output.
            tab=np.zeros((len(XYZ9),len(XYZ9)),dtype=np.int64)
            if a==b:assert norm*comb(s,a)%2==0
            for i,w,hi in data:
                c=code[w].astype(np.int32)
                for sel in orders:
                    p=c[sel].sum(axis=0,dtype=np.int32)
                    for u in combinations(sel,a):
                        if a==b and u[0]!=sel[0]:continue
                        x=c[list(u)].sum(axis=0,dtype=np.int32)
                        ix,iy=grid[x],grid[p-x]
                        assert ix.min()>=0 and iy.min()>=0
                        np.add.at(tab,(ix,iy),hi)
            if a==b:tab+=tab.T.copy()
            assert int(tab.sum())==total*norm*comb(s,a)
            x,y=np.nonzero(tab)
            z=tab[x,y]; del tab
            X,Y=XYZ9[x],XYZ9[y]
            P=X+Y
            assert np.sum(P*P,axis=1).max()<=81
            # Check that marginalising over either split recovers the previous bins.
            agg=np.zeros(1000,dtype=np.int64)
            np.add.at(agg,k2(P),z)
            assert np.array_equal(agg,hist*comb(s,a))
            W=group(P,X,z)
            assert W.keys()==t.keys()
            for p,(peak,l2) in W.items():
                assert 0<peak<=l2<=t[p]*comb(s,a)
            H[f'{n}{s}{a}']={str(p):v for p,v in W.items()}

def run(probe=None):
    m=base(get,probe)
    return dict(grid=U,energies=m,profiles=H)

if __name__=='__main__':
    receipt=run()
    path=here/'profiles.json'
    if '--write' in sys.argv:
        with path.open('x',encoding='utf8') as f:json.dump(receipt,f,indent=1)
    assert receipt==json.loads(path.read_bytes())
    print('Verified the full momentum profiles.')
