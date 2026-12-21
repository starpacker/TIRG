"""Price the first derivative bound for prediction of the uncentered second moment."""
from reduce import *
from math import isqrt
def cb(x):
    a=0;z=1
    u=(x*10**72)//1
    while z**3<=u:z*=2
    while z>a+1:
        v=(z+a)//2
        if v**3<=u:a=v
        else:z=v
    assert a**3<=u<z**3
    return F(z,10**24)
def run():
    base=json.loads((here/'checked.json').read_bytes())
    hist=json.loads((here.parent/'density_hist_combine/movie.json').read_bytes())
    table={}
    with native('reduce.c')as a:
        for c in 'AB':
            prices={}
            for s in (1,-1):
                g=reduction(c,s,a)
                h=base[tag(c,s)]
                assert g<=F(h['gamma12'])
                d=F(h['gamma6'])+F('.4251917227372341')*M.ur(g)
                prices[s]=d
                table[tag(c,s)]=dict(gamma12=M.out(g),mu6=M.out(d))
            slope=cb(prices[1]*prices[-1]**2)/2
            cap=F(hist['matrix'][c]['minus']['actual_fourth'])
            table[c]=dict(per_time=M.out(slope),at_end=M.out(slope*F(2,125)),
                  ratio_to_fourth=M.out(slope*F(2,125)/cap))
    return table
if __name__=='__main__':
    v=run()
    p=here/'step.json'
    if p.exists():assert json.loads(p.read_bytes())==v
    print(json.dumps(v,indent=1))
