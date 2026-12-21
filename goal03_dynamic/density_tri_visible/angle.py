"""One-column stationary correction for a diagonal linear field against J."""
from proof import *
def bounds():
    h=z.canon(bytes.fromhex(read('density_tri_visible/marked')['orientation']))
    c=z.column(h)
    b=z.rate(h)*(z.B//500)
    c[h]+=b
    sigma=F(read('density_mark_center/mass_checked')['sigma'])
    a=F(c[b''],b)
    d=sigma*sqrt(sum(variance(c,b).values()))
    return dict(center=[lo(a),high(a)],cost=high(d),limits=[lo(a-d),high(a+d)])
if __name__=='__main__':
    res=bounds()
    if '--store'in sys.argv:
        with (here/'angle.json').open('x')as t:json.dump(res,t,indent=1);t.write('\n')
    else:assert res==read('density_tri_visible/angle')
    print(res)
