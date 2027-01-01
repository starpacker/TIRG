"""Apply Zhang (Zenodo 24775780) Eq. 4 to exactly stationary full movie counts."""
from fractions import Fraction as F
import math,json
from pathlib import Path
from test3 import sup
def main():
    w=json.loads(Path('movie_audit.json').read_text())['words']
    E,H,D,C,G,B,J,A=w
    assert H==G and C==J and D+C==H+B
    p=F(C+D,sum(w))
    terms=[]
    for aa,cc,bb in ((E,2*H,B),(A,2*C,D)):
        n=aa+cc+bb
        rho=F(n,sum(w))
        a,b=F(cc+2*bb,2*n),F(bb,n)
        assert rho*a==p
        d=math.sqrt(max(a*a-b,0))
        terms.append((d/a,d/(1-a),rho*(1-a),sup((aa,cc,bb),1)))
    phi=lambda z:2*z*math.atanh(z)
    zhang=2*p*phi(max(t[0] for t in terms))+sum(v*phi(u) for r,u,v,_ in terms)
    mov=json.loads(Path('movie.json').read_text())
    score=mov['best']['best']['Tlog']
    print('Zhang plug-in (if exact stationary law), nats/step',round(zhang,10))
    print('best conditional local score per word',round(sum(t[-1] for t in terms)/sum(w),10))
    print('integrated T per word',round(score/sum(w),10))
    print('formal realized bound under stationary instantaneous assumptions only',round(2*(score-mov['cut']),7))
if __name__=='__main__':main()
