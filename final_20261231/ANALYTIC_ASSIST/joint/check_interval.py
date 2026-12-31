from fractions import Fraction as F
from moment_interval import bounds, sign

def main():
    # Orthonormal stationary x,y with Lx=-x+y, Ly=-x-y.
    # Two independent constant drift channels; P_*=D_diffusion=1.
    U=[[1,0],[0,1]]
    D=[[1,0],[0,1]]
    for a,b in [(1,0),(0,1),(2,-1),(-1,-4),(1,-1)]:
        r=bounds([[2,0],[0,2]],[-1,-1],1,U,D,[a,b])
        assert r==(F(a+b,2),0)
        assert sign(*r)==("POSITIVE" if a+b>0 else "NEGATIVE" if a+b<0 else "UNRESOLVED")
        redundant=bounds([[2,0,2],[0,2,0],[2,0,2]],[-1,-1,-1],1,
                         [[1,0,1],[0,1,0]],D,[a,b])
        assert redundant==r
    # Using x alone leaves a nonzero radius, smaller than the unprojected bound.
    assert bounds([[2]],[-1],1,[[1],[0]],D,[1,0])==(F(1,2),F(1,4))
    assert bounds([[2]],[-1],1,[[1],[0]],D,[0,1])==(0,F(1,2))
    assert sign(1,1)=="UNRESOLVED"
    assert sign("4/3","8/5")=="POSITIVE"
    for args in [
        ([[0]],[1],1,[[0]],[[1]],[1]),
        ([[1,2],[2,1]],[0,0],1,[[0,0]],[[1]],[1]),
        ([[1]],[1],1,[[2]],[[1]],[1]),
        ([[1]],[2],1,[[0]],[[1]],[1]),
        ([[1.0]],[1],1,[[0]],[[1]],[1]),
        ([[1]],[1],1,[[1],[1]],[[2,0],[1,2]],[1,1]),
    ]:
        try:
            bounds(*args)
        except (TypeError, ValueError):
            continue
        raise AssertionError("accepted inconsistent data")
    print("PASS: exact projected Gram support, redundant columns, signed channels and rejections")

if __name__ == '__main__':
    main()
