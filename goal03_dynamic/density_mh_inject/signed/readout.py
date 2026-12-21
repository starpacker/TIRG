"""Self-contained rational interpolation. No statistical selection of the coefficients."""
from pathlib import Path
from fractions import Fraction as F
import json
here=Path(__file__).resolve().parent
def prices(s=F(1,4),rho=24,camera='both'):
    assert camera in ('both','A','B')
    s,rho=F(s),F(rho)
    assert 0<s<=1 and rho>=0
    receipts=json.loads((here/'checked.json').read_bytes())
    older=json.loads((here.parent/'checked.json').read_bytes())
    out={}
    def intercept(f,g,u):
        t=min(f/u,g)
        return t,f-t*u,g-t
    def blend(f,g,row):
        u={'joint':F(1),'shared':F(15,16)}
        a,b=F(row['flat']),F(row['axis24'])
        c=[a*f+b*g]
        for k,r in u.items():
            t,x,y=intercept(f,g,r)
            c.append(t*F(row[k])+x*a+y*b)
        z=16*(g-f)
        if 0<=z<=g:c.append((g-z)*F(row['joint'])+z*F(row['shared']))
        return min(c)
    for n,key in zip(('2','4','6'),'UVW'):
        x=older['nonzero']
        a,b=(F(x[k][n][-1])for k in ('flat','axis'))
        t,j,g=intercept(1-s*s,rho/24,F(15,16))
        out[key]=F(older['full'][n][-1])*s*s+min(a*(1-s*s)+rho*b,t*F(x['joint'][n][-1])+a*j+24*b*g)
        if (s,rho)==(F(1,4),24):out[key]=min(out[key],F(older['tight'][key]))
        if key=='W':continue
        r=receipts[key]
        upper=F()
        for name in (['*'] if n=='2' else (['A','B'] if camera=='both' else [camera])):
            effective=[F(),s*s,1-rho/24,1-F(15,16)*rho/24]
            upper=max(upper,min((s*s-t)*F(r['zero'])+t*F(r['all'])+blend(1-t,rho/24,r[name])for t in effective if 0<=t<=s*s))
        out[key]=min(out[key],upper)
        if (s,rho)==(F(1,4),24):assert out[key]<=F(r['both'])
    return out
if __name__=='__main__':
    assert __debug__
    for s,rho in [(F(1,4),24),(F(1,4),8),(F(1,5),24),(F(3,10),48)]:
        for camera in ('A','B','both'):
            print(camera,s,rho,*map(float,prices(s,rho,camera).values()))
