"""Float diagnostic only. Check the same signed combination as in gap/curvature.md."""
from math import exp
from pathlib import Path
sets=Path(__file__).with_name('checked.txt').read_text().split('charged dimension ')[1:]
assert len(sets)==2
h=.004
for group in sets:
    lines=group.splitlines()
    curvature=float(lines[1].split()[-1])
    f=[0]+[float(z.split()[1]) for z in lines[3:7]]
    print('dimension',lines[0].split()[0])
    for r in [0,.2,.4]:
        d2=[35,-104,114,-56,11]
        d1=[-25,48,-36,16,-3]
        estimate=sum(exp(r*i)*(a-2*r*b)*v for i,(a,b,v) in enumerate(zip(d2,d1,f)))/(12*h*h)
        print('omega',int(r/h),'estimated curvature %.7f residual %.7f'%(estimate,curvature-estimate))
