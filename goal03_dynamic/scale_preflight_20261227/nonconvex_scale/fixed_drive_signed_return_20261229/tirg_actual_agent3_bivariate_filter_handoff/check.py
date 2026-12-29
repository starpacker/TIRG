from fractions import Fraction as Q
from math import sqrt
import json
h=Q(1,250);r=Q(1,5);a=4*(r+Q(25,12))
# e^.08 upper via positive Taylor and geometric tail
x=Q(2,25);terms=[Q(1)]
for n in range(1,25):terms.append(terms[-1]*x/n)
ex=sum(terms)+terms[-1]*x/25/(1-x/26)
C=2*(h*ex)**3*(a+(a-1)*(ex-1))
assert C<Q('1.597e-6')
Bpp=C*20**3;Bp=C*20**4/4
k=Bp/60;dk=Bpp/120+Bp/3600
assert k<Q('.001065') and dk<Q('.000125')
print(json.dumps({'omega':50,'h':'1/250','band':[30,70],'C_abs_Bpp_cubic':float(C),'abs_Bprime_upper':float(Bp),'abs_Bsecond_upper':float(Bpp),'k_entry_bound':float(k),'k_one_argument_divdiff_bound':float(dk),'scope':'finite passive spectral entries only; not global operator norm, no physical evaluation'},indent=2))
