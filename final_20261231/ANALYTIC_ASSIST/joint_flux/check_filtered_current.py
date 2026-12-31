"""Rational lower witnesses for the true-to-symmetric clock defect."""
from fractions import Fraction as Q


def check(ok,name):
    if not ok:
        raise ArithmeticError(name)


rows=[('4.16','.490291','.16722','.09153',
       ('.259','.659','1.216','1.635'),('.5759','.3448','.1237','.0299')),
      ('8.36','.345858','.12765','.07480',
       ('.394','.733','1.212','1.575'),('.6609','.4909','.2965','.1826'))]
r=Q('.1642')
for B,b,k,l,cs,ds in rows:
    B,b,k,l=map(Q,(B,b,k,l))
    check(B*b*b>1 and 1-b*b>k*k,'concavity')
    check(k>=r*(b+l*6/Q('1.04')),'pairing')
    for t,c,d in zip(map(Q,['.5','1','2','3']),map(Q,cs),map(Q,ds)):
        check(0<c<1/b and t*b*b<1,'admissible')
        need=d-(1-t-2*c*b-c*c*(1-b*b)+max(0,r-c*k)**2)
        check(need<0 or need*need<4*c*c*t,'strict margin')
print('PASS: 8 joint symmetric-clock penalties.')
