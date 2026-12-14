from pathlib import Path
here=Path(__file__).resolve().parent
s=(here.parent/'research155/grad.py').read_text().split('assert L+')[0]
for l in (35,45,55):
 exec(s.replace('(3*u[0]*v[0]+u[1]*v[1])*R(1,4)',f'({l}*u[0]*v[0]+{100-l}*u[1]*v[1])*R(1,100)'))
 assert L+H/2<{35:29039,45:31374,55:33914}[l]
