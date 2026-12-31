"""Exact scalar bounds in WEIGHTED_SCORE_ZH.md, no paths or physical quadrature."""
from fractions import Fraction as Q

def check(cond, name):
    if not cond:
        raise ValueError(name)

# R>=60 lattice counts, radius padding at most 0.0145
d=Q('.0145')
check(d*d > Q(3,120**2),'lattice radius')
check(4*Q('3.14159')*(1-d)**3/3>4 and 4*Q('3.14160')*(1+d)**3/3<Q('4.4'),'N/V')
check(Q('.108')*12**2-Q('.468')*12>Q('8.8'),'fourth moment')
check((Q('8.8')+Q('.468')**2/(4*Q('.108')))/9<Q('1.1'),'gradient')
check(4*Q('.0972')*Q('1.1') < (12-Q('9.234')-2)**2,'Db')
check(Q(144,3)<7**2 and Q(12,2)==6,'directional score')
s=Q('.0648')
g=1-s
gam=(1-4*s)/6
eps=Q('.014')
check(g*gam*4>Q('.67')**2,'coercive cross term')
check(63*eps/(2*gam*4)<(1-2*eps/Q('.67'))**2,'bounded profile')
check(sum(Q('.7')**n / [1,1,2,6,24][n] for n in range(5))>2,'log 2')
check(eps/(8*Q('.7'))==Q('.0025'),'Lorentz cost')
check(Q('.0025')*Q(3,2)*Q(1,2)==Q('.001875'),'tilt entropy')
check(Q('.0025')*400==1,'resolvent mapping')
print('PASS: conditional Fisher tail factor 31.5, bounded cost .014, Lorentz cost .0025, dual factor 400.')
