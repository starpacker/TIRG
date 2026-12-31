"""Read-only arithmetic for the additional sparse single-trajectory corollary."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from finite_r3 import verify, witness_fourth, bayes_A, bayes_B, repo_root, require


def main(repo):
    U,_,L,H,M=verify(repo)
    bayes_A(U)
    bayes_B(repo,L,H,M,witness_fourth(repo))

    g=Q(1,50)
    s=2*g*g
    spectrum=[9*sum(x*x for x in k) for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9]
    require(len(spectrum)==123 and max(spectrum)==81,'engineering cutoff')
    require(1-4*s*max(spectrum)>0,'retained quartic')
    require(all(0<1-s*x<=1 and x*(1-s*x)>=x*(1-s*x)**2 for x in spectrum),'contraction metric')
    trace=sum(1/(1-s*x) for x in spectrum)
    require(trace<=123/Q('.9352'),'trace')
    gap=20
    h=Q(1,250)
    require(gap/h==5000,'window spacing')
    exp_lower=sum(Q((2*gap)**j,factorial(j)) for j in range(100))
    tv=Q(3,10**6)
    require((28230-1)*trace/(2*(exp_lower-1)) < tv*tv,'sparse record TV')
    require(Q('.20002')-tv>Q('.2')>Q('.19995')+tv,'operating comparison')
    print('For a single stationary trajectory with 20 engineering-time gaps, n <= 28230: TV < 3e-6.')
    print('Gap protocol only: e_A(28230) > .200017, e_B(28200) < .199953.')
    print('N_B <= 28200 < 28231 <= N_A. No conclusion for unrestricted intermediate frames.')


if __name__=='__main__':
    main(repo_root())
