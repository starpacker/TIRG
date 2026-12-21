"""Load the joint .25,24 prices or combine the certified split columns for arbitrary weights."""
from pathlib import Path
from fractions import Fraction as F
import json
here=Path(__file__).resolve().parent
def prices(s=F(1,4),rho=24):
    x=json.loads((here/'checked.json').read_bytes())
    s,rho=F(s),F(rho)
    assert 0<s<=1 and rho>=0
    ans={}
    for n,h in zip(['2','4','6'],'UVW'):
        t=s*s*F(x['full'][n][-1])
        q=x['nonzero']
        y=(1-s*s)*F(q['flat'][n][-1])+rho*F(q['axis'][n][-1])
        old=min((1-s*s)/(F(15,16)),rho/24)
        rem=(1-s*s-old*F(15,16))*F(q['flat'][n][-1])+(rho-24*old)*F(q['axis'][n][-1])
        out=t+min(y,rem+old*F(q['joint'][n][-1]))
        if s==F(1,4)and rho==24:out=min(out,F(x['tight'][h]))
        ans[h]=out
    return ans
if __name__=='__main__':
    assert __debug__
    rows=json.loads((here/'checked.json').read_bytes())
    for s,rho in [(F(1,4),24),(F(1,5),24),(F(3,10),24),(F(1,4),8),(F(1,4),48),(F(3,10),48)]:
        t=prices(s,rho)
        print(s,rho,*map(float,t.values()))
        if s==F(1,4) and rho==24:assert all(t[h]<=F(rows['tight'][h])for h in t)
