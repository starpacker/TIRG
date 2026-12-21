"""Cost barrier for a specified four-marginal one-sided likelihood relaxation."""
from charge_ball import *
def price():
    m=F('1.054842')
    u=moment(3,-m)+sigma*upper_root(moment(6,-m))
    mat=load('sensor_row/gram')
    assert all(F(row['price']['8'])<F('5.50') and F(row['price']['12'])<F('8.07') for row in mat.values())
    M=F('5.51')**6+sigma*F('8.08')**6
    h=F('.016')
    data=load('density_tail_visible/moments')
    A=F(load('density_hodge_product/checked')['Q'])
    P=F(load('density_hodge_second/checked')['P']['mu4'])
    Md=h**3*upper_root(u*M)/4
    caps=[min(F(data[c]['mu_upper']['3']['raw'])for c in 'AB'),P,A*A,Md]
    event=F(1,200000)
    vals=[F(v) for v in ('3.58','3.10','7.11','5.16')]
    for v,d,c in zip(vals,[6,4,2,3],caps):assert event*v**d<=c,(float(v),float(c))
    s=sum(vals)
    t=F(isqrt(int(s*s*10**32/125)),10**16)
    assert 125*t*t<=s*s
    lower=event*(heat(F('.33'),t)-F(2,10**32))
    assert lower>F('.00108')
    return dict(sixth_full=text(u),sixth_gradient=text(M),cubic_displacement=text(Md),
                fees=list(map(text,caps)),delta=str(event),amplitudes=list(map(str,vals)),
                lower=text(lower,False))
if __name__=='__main__':
    z=price();print(json.dumps(z,indent=1))
    f=here/'relax.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(z,fp,indent=1);fp.write('\n')
    else:assert json.loads(f.read_bytes())==z
