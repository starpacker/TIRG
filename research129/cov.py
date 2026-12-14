from pathlib import Path
import math
root=Path(__file__).resolve().parents[1]
s=(root/'research118/cov.py').read_text().replace('.684','.601').replace('.587','.528')
pairs=[]
for i in range(665,781,5):
 g=i/1000
 l=.05
 while any(z*math.log1p(1/l)*(1+(2*(1+l)*math.log1p(1/l))**(-r))>=g*8/3 for z,r in ((.601,31/32),(.528,.8))):l+=.0001
 r=.07
 while math.sqrt(1-r)-r*math.atanh(math.sqrt(1-r))>=g:r+=.0001
 pairs.append(tuple('%.5f'%x for x in (g,l,r)))
s=s[:s.index('in [(')]+'in '+str(pairs)+s[s.index(']:',s.index('in [('))+1:]
exec(s)
