"""Independent rational receipt plus an optional martingale-mean sharpening."""
from fractions import Fraction as F
from math import factorial
import hashlib,json,sys
from pathlib import Path
base=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(base/'tangent_higher'))
from audit import histories, rhs

def pay():
    here=base/'gate_source'
    frozen=(here/'freeze.md').read_text('utf8')
    for file in ['engine.py','launch.py','field.c','bounds.py']:
        raw=(here/file).read_bytes().replace(b'\r\n',b'\n')
        assert hashlib.sha256(raw).hexdigest().upper() in frozen
    tab=[json.loads(t) for t in (here/'integral.jsonl').read_text('ascii').splitlines()]
    assert len(tab)==256==len({t['sha'] for t in tab})
    assert [t['j'] for t in tab]==list(range(256))
    c=list(map(F,'6e-6 6e-8 8e-5 8e-7'.split()))
    w=F('1.717')
    cap=[i*rhs(w,2) for i in c]+[i*i for i in c]+[c[0]**2,c[2]**2,w]
    la=list(map(F,'.08 .12 .08 .25 .9 .9 .9 .9 .9 .9 .99'.split()))
    assert all(len(t['total'])==11 for t in tab)
    out=[]
    print('bad',sum(t['bad'] for t in tab))
    for j in range(11):
        v=-sum(t['total'][j] for t in tab)
        assert v>0 and type(v)==int
        x=(F(v,2**44)+F('11.5'))/2**24
        p=sum((-1)**(i+1)*x**i/factorial(i) for i in range(1,8))
        q=p*cap[j]/la[j]/F('.62632568')
        print('stat',j,-v,fmt(q))
        out.append(q)
    risk=F(11)/sum(F('11.5')**i/factorial(i) for i in range(56))
    assert risk<F('.00011144')
    print('new event risk',fmt(risk))
    return out

def fmt(x,k=18):
    a=-(-x.numerator*10**k//x.denominator)
    return f'{a//10**k}.{a%10**k:0{k}d}'
def combine(z,b,sharp):
    g=F('.55')/32
    TV=F(0)
    D=[F(0)]*6
    shifts=[F('8e-8'),F(0),F('1e-6'),F(0)]
    for m in z:
        def rare(j):
            return min(rhs(m[n][j]*b[-1]**(n-1),n) for n in m)
        TV+=(rhs(g/(1-g*g/6),2)*rare(-1)+rhs(g*g/(2-g*g/6),2)*rare(0))/2
        row=[]
        for j,t in enumerate(shifts):
            i=0 if j%2 else -1
            m2,m4=m[2][i],m[4][i]
            x=rhs(b[j+4]*m4,2)
            if t:x=min(x,t*m2+rhs(b[8+j//2]*m4,2))
            if sharp and i==0:
                # Requires the affine-start divergence event EV²<8.548457e−6.
                l=F('.9941')
                assert (1-rhs(F('.000008548457'),2))**2>=l
                if b[j]**2*m4<l*l*b[j+4]:
                    x=min(x,l*b[j]+rhs((m4-l*l)*(b[j+4]-b[j]**2),2))
            row.append(x)
        inc=row+[(rhs(row[j],2)+rhs(row[j+1],2))**2 for j in (0,2)]
        D=[x+y for x,y in zip(D,inc)]
    total=D[-2]+D[-1]
    print('martingale-sharpened' if sharp else 'original')
    print('4 fees, A, R, sum, RMS, TV')
    print(*map(fmt,D+[total,rhs(total,2),TV]))
    return total,TV
if __name__=='__main__':
    assert __debug__
    b=pay()
    z,_,_=histories()
    first,t=combine(z,b,False)
    second,v=combine(z,b,True)
    assert second<=first and v==t
