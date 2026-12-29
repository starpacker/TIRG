"""Optional longer cross-check with 2026-12-29 joint/jet.txt."""
from sympy import Matrix, Rational
import b_fourth as f
# Exchange the two perturbation labels to get z w^3 instead of z^3 w.
f.b,f.e=f.e,f.b
T=[(-32631,980,87,4),(-1623423,43120,765,32),
   (-48252839647,155823360,10521,64),(12847999313997,8546446720,-24273,32)]
refs={1009:[[659,500,336,557,290],[982,482,730,54,841],[588,723,356,815,861],[57,54,834,515,463]],
      10007:[[5507,4999,2530,5056,5296],[1253,4981,2023,54,8106],[6813,2468,434,5314,8600],[8363,54,3972,8504,4869]]}
for r in range(3,7):
    M=Matrix(f.run(r))
    a,b,c,d=T[r-3]
    N=Matrix(M)
    N[1,:]+=Matrix([[Rational(a,b),Rational(c,d)]])
    print("joint diagonal",r,N,N.det())
    for p,expected in refs.items():
        vals=[int(v.p)*pow(int(v.q),-1,p)%p for v in list(N)+[N.det()]]
        print(p,vals,vals==expected[r-3],flush=True)
        assert vals==expected[r-3]
print("Joint diagonal: all 40 entries PASS")
