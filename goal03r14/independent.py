"""Sign certificate without any momentum grouping of contractions.

Use only the ordered shell counts of 03R.13 and exact rational arithmetic.
The product bound below even allows momentum-forbidden contractions. It
gives a weaker power inequality, still enough to separate 4 p72 and p18.
"""
from pathlib import Path
import sys
from math import comb, factorial, prod
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'goal03r13'))
from shell import shell, size, c, h, E, F, r, b, e0, e1, tables, up


def certify():
    lam = F('.082')
    d = F('2.8')
    w = {i: F(int(i == 18), 12) for i in shell}
    q = {i: i+r for i in shell}
    m = {i: 1+i*(c-h/d)-w[i]/lam if i else 1-h*d for i in shell}
    D = {i: m[i]*q[i] for i in shell}
    assert min(m.values()) > 0
    norms = [e0**2/(4*m[0])]
    # A[u][i] is the squared whitened kernel norm of the u-th Wick
    # component of N, summed over all rows in shell i and all columns.
    # Factorials are inserted only on passing to the Gaussian L2 norm.
    A = [dict.fromkeys(shell, F()) for _ in range(3)]
    pairs = Counter({(i, i): size[i] for i in shell})
    for n, tab in enumerate([pairs, *tables()], 1):
        val = F()
        for t, count in tab.items():
            force = {
                1: lambda i: e1+2*w[i]/lam,
                2: lambda i: F(sum(t)-2*i, 100)-b/2,
                3: lambda i: -F(1, 6),
            }[n]
            f = sum(q[i]*force(i) for i in t)
            a = sum(D[i] for i in t)
            S = sum(q[i] for i in t)**2 - sum(q[i]**2 for i in t)
            coeff = -n*f/(2*(a+S))
            val += count*factorial(n)*(f+2*S*coeff/n)**2 / (
                4*(n+1)*prod(q[i] for i in t)*a)
            A[n-1][t[0]] += count*coeff**2/prod(q[i] for i in t[2:])
        norms.append(val)
    # Sum over all internal columns and all s contracted legs at once.
    # The Frobenius norm of each contraction is bounded by the product
    # of the two kernel norms. Symmetrizing the external legs contracts.
    corr = [F()]
    for j in range(5):
        tail = F()
        for i in shell:
            for k in shell:
                t = sum(comb(u, s)*comb(v, s)*factorial(s)
                        * up(factorial(j)*A[u][i]*A[v][k])
                        for u in range(3) for v in range(3)
                        for s in range(min(u, v)+1) if u+v-2*s == j)
                tail += t*t*q[i]*q[k]/(D[i]+D[k]+j*min(D.values()))
        corr.append(tail*(j+1)*(j+2)/4)
    charge = sum((up(a1)+up(a2))**2
                 for a1, a2 in zip(norms+[F(), F()], corr))
    noise = sum(factorial(i)*sum(v.values()) for i, v in enumerate(A))
    P = 1/q[18]+lam*(E+charge+noise)
    # Deliberately reuse the older 03R.13 total power upper bound here.
    V = 73+F('5.045')/2+F('1.631')/48
    source = F('2.88')/P-F('.72')*V
    print('Ungrouped p18 upper, 4 p72 lower, normalized direct lower',
          float(P), float(4/V), float(source))
    assert P < F('.05250') < 4/V and source > F('.46')


if __name__ == '__main__':
    certify()
