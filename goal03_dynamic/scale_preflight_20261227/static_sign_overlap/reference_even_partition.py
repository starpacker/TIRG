"""Exact second/third Gaussian moments of even nu3 potential; Jensen-Taylor lower partition."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from collections import defaultdict
from itertools import product
from math import factorial as fac
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'mass_score_response'))
from form_moments import fh,hd,ur,fmt
from reference_overlap_price import mgf,sq,exlo,elow,up,R
# reference polynomial H_even=Q-W4/24, W4=∫:Y^4:
q=hd.q;K=fh.vectors
a={k:(hd.e1+fh.P(k,(k,)))/2 for k in K}
assert all(a[k]==a[fh.neg(k)] for k in K)
C2=defaultdict(F);DC=defaultdict(F)
for i in K:
 for j in K:
  p=tuple(x+y for x,y in zip(i,j));C2[p]+=1/(q[i]*q[j]);DC[p]+=a[i]/(q[i]*q[i]*q[j])
Q2=2*sum((a[i]/q[i])**2 for i in K)
W2=24*sum(z*z for z in C2.values())
Q3=8*sum((a[i]/q[i])**3 for i in K)
QQW=24*sum(a[i]/q[i]**2 for i in K)**2
QWW=192*sum(C2[p]*DC[p]for p in C2)
WWW=1728*sum(z**3 for z in C2.values())
H2=Q2+W2/24**2
H3=Q3-F(3,24)*QQW+F(3,24**2)*QWW-WWW/24**3
H4norm=3*sq(Q2)+F(9,24)*sq(W2)
# φ(s)=10.25[z³/3+Rz²/2], use z ≤s, φ≤10.25*s*z²/2 for z>=0.
# Eγ φ^p ≤ (10.25/2)^p R^p e^{-tR²}M(t) max_z z^{2p} exp[-(2tR−p/R)z].
def tail(p,t):
 L=F('10.25');v=2*t*R-F(p)/R
 return (L/2)**p*R**p/exlo(t*R*R)*(F(2*p)/(elow*v))**(2*p)*mgf(t)
ts=[F(5),F('5.25'),F('5.5'),F('5.75'),F('5.85')]
E={p:min(tail(p,t)for t in ts)for p in(1,2,3,4)}
# Minkowski φ_even moment ≤φ original moment by Gaussian sign symmetry.
F2lo=H2-2*sq(H2)*sq(E[2])
F3lo=H3-3*H4norm**2*sq(E[2])-3*sq(H2)*sq(E[4])-E[3]
Zlo=1-E[1]+F2lo/2+F3lo/6
Zhi=F('1.028258800444136230504');assert 0<Zlo<=Zhi
Href2=2*(1-Zlo/Zhi)
J=(sq(Href2)+2*sq(F('.000122430')))**2
out=dict(scope='exact original centered nu3 even partition lower via cubic Taylor global lower; actual sign overlap via entropy triangle',gamma_Q2=fmt(Q2,24),gamma_W2=fmt(W2,24),gamma_H2=fmt(H2,24),gamma_H3_lower=str(H3.numerator)+'/'+str(H3.denominator),gamma_H3_display=float(H3),Q3=up(Q3),QQW=up(QQW),QWW=up(QWW),WWW=up(WWW),radial_moments={str(k):up(v)for k,v in E.items()},Zeven_lower=str(Zlo.numerator//1)+' '+str(Zlo.numerator%Zlo.denominator)+'/'+str(Zlo.denominator) if False else str(F(Zlo*10**24//1,10**24)),Zplus_upper=str(Zhi),reference_Hellinger2_upper=up(Href2),actual_static_J_upper=up(J),actual_forward_full_path_sign_J_upper=up(J+F('.024216085512361')),display=dict(Zeven_lower=float(Zlo),reference_Hellinger2=float(Href2),static_J=float(J)))
print(json.dumps(out,indent=2));(here/'reference_even_partition.json').write_text(json.dumps(out,indent=2)+'\n')
