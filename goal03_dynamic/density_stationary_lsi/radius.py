"""Independent radius-five variant. These are different comparison laws."""
from strong import *
def penalty(r,L=F('10.25')):
    z=R('1.1807880010842570')
    t=R('5.75')
    a=rr(r)
    return rr(L)*2/t*iv.exp((iv.log(z)+trace(F('5.75'))-t*a*a)/4-1+1/(t*a*a))
def result():
    assert F(block()['combined'])<F('.112113')
    assert F('10.25')>=82*F('.112113')
    T=R('0.073597125451382012016')
    outv={}
    for tag in ('3.8','4','4.5','5','6','8'):
        r=F(tag)
        a=penalty(r)
        beta=1-r*F('.112113')
        assert beta>0
        I=(T+a)**2
        outv[tag]=dict(curvature_K=out(beta,12,-1),extra_score=out(a,42),
                       fisher=out(I),kl=out(I/2))
    return outv
if __name__=='__main__':
    assert __debug__
    obj=result()
    path=here/'radius.json'
    if sys.argv[1:]==['--write']:
        with path.open('x',encoding='ascii')as f:json.dump(obj,f,indent=2);f.write('\n')
    else:assert obj==json.loads(path.read_bytes())
    print(json.dumps(obj,indent=2))
