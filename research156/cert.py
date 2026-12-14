from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'research133'))
s=(here.parent/'research133/cert.py').read_text()
for l,c in [(35,372),(45,373),(55,403)]:
 exec(s.replace('skew.npz',f'skew{l}.npz').replace('Q(441,1000)',f'Q({c},1000)').replace('(3*f*f+h*h)/4',f'({l}*f*f+{100-l}*h*h)/100').replace('(3*f*a+h*b)/4',f'({l}*f*a+{100-l}*h*b)/100'))
 assert var<{35:3647,45:3833,55:4020}[l]
