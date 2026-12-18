"""Floating-point proposal for the exact certificate. Prints to stdout only."""
from pair import *
from contextlib import redirect_stdout
import sys
def main():
    from mpmath import mp
    mp.dps=85
    P,E=make()
    with redirect_stdout(sys.stderr):
        x,f=optimize(P,E)
    # Solve T_s(a,a,a)-a_s=0 in the symmetric test subspace.
    n=[sum(shell(x)==k for x in W) for k in S]
    def calc(y):
        F=mp.matrix(10,1);J=mp.matrix(10)
        for i in range(10):F[i]=-y[i];J[i,i]=-1
        for e,m in E.items():
            t=list(map(sid.__getitem__,e))
            for row,i in enumerate(t):
                a=mp.mpf(m)/(4*n[i])
                for k,j in enumerate(t):
                    if row!=k:a*=y[j]
                F[i]+=a
                for k,j in enumerate(t):
                    if row!=k:J[i,j]+=a/y[j]
        return F,J
    v=mp.matrix(x)/mp.sqrt(mp.mpf('42.50717'))
    for _ in range(4):
        F,J=calc(v)
        v-=mp.lu_solve(J,F)
    F,J=calc(v)
    assert max(map(abs,F))<mp.mpf('1e-70')
    print(*[int(mp.nint(z*10**50)) for z in v])
    inverse=J**(-1)
    for i in range(10):print(*[int(mp.nint(inverse[i,j]*10**9)) for j in range(10)])
    for e in E:
        print(*[int(round(f[e,j]*10**9)) for j in sorted(set(pairs(e)))])
if __name__=='__main__':main()
