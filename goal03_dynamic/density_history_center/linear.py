"""Add a fixed linear visible term after subtracting all purely visible Wick terms."""
import center as m
from fractions import Fraction as F
def a(sign):
    return F(20-3*sign,40)
def calculate(c):
    plus,minus=(m.cert(c,s,'all',a(s)) for s in (1,-1))
    rate=m.budget(c,plus,minus)
    ref=m.json.loads((m.base/'center.json').read_bytes())[c+'_all']
    assert F(rate['JS_times_four_rate'])<F(ref['JS_times_four_rate'])
    return dict(plus=plus,minus=minus,**rate)
def main():
    m.M.m.verify_projection()
    data={}
    for c in 'AB':
        row=calculate(c)
        print(c,row['JS_times_four_rate'],row['KL'],row['norm4sq'],flush=True)
        data[c]=row
    dest=m.base/'linear.json'
    if '--write' in m.sys.argv:
        with dest.open('x',encoding='ascii')as f:m.json.dump(data,f,indent=2);f.write('\n')
    else:assert data==m.json.loads(dest.read_bytes())
if __name__=='__main__':main()
