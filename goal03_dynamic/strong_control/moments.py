"""Projected solenoidal flow, needed for a uniform horizon bound."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'feedback_op'))
import linear as lin
from linear import F,S,K,o,pairs,neg,q,U,B,prod,fac,Counter,lower,up,show,read,json
assert __debug__

def gauss(O):
    # Unrounded fourth cumulants from explicit symmetric kernels.
    sq=F()
    second=Counter()
    terms=Counter()
    for k in O:
        for i,j in pairs[k]:
            a=U(i,j)**2/(q(i)*q(j))
            sq+=2*a
            second[i]+=4*a
            for z,v in pairs[k]:
                terms[tuple(sorted((i,j,neg(z),neg(v))))]+=U(i,j)*U(z,v)
    fourth=sum(t*t*prod(fac(m) for m in Counter(word).values())/prod(q(i) for i in word)
               for word,t in terms.items())
    return up(sq*sq+2*sum(t*t for t in second.values())+fourth,4)

def matrix(O):
    z=F('.02')
    d={i:z+(lower(K(i),3) if i!=o else 0) for i in S}
    row={k:[] for k in O}
    col={i:[] for i in S}
    for k in O:
        for i,j in pairs[k]:
            a=lin.trim(4*U(i,j)**2/(d[i]*q(j)))
            row[k].append(a)
            col[i].append(a)
    a=max(map(sum,row.values()))
    b=max(map(sum,col.values()))
    v4,v6=[lin.dir_moment(6,j,z) for j in (4,6)]
    prices=[]
    for h in (12,16,18,24,30,36,42,48,54,60,72,84,96):
        y=up(prod((a+2*j*b)*F(6+2*j,1+2*j) for j in range(h//2)),h)
        frac=1-F(12,h)
        assert F(1,h)+frac/4+(1-frac)/6==F(1,4)
        prices.append(y*up(v4**frac.numerator*v6**(frac.denominator-frac.numerator),frac.denominator))
    return min(prices)

def quad(O):
    d=sum(max(U(i,j)**2/lower(K(i)*K(j),4) for i,j in pairs[k] if o not in (i,j)) for k in O)
    return up(d)*up(B[8],4)+2*max(abs(U(o,i)) for i in O)*lin.mixed_du(0,4)

def projected(O):
    assert len(O)==6 and set(O)==set(map(neg,O)) and o not in O
    v=[gauss(O),matrix(O),quad(O)]
    return dict(diag=list(map(show,v)),upper=show(sum(v)))

def run():
    return {s:projected(list(map(tuple,z['visible']))) for s,z in read('sensor_row/price.json').items()}
if __name__=='__main__':print(json.dumps(run(),indent=1))
