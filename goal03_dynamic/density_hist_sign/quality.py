"""Mass of the four sign classes and two leading graph examples."""
from sign2 import *
from math import prod
def ratios(cam,s):
    h,v,e=next(a for i,a in enumerate(low.inputs(cam,s))if i==5)
    def term(v,e):
        v=int(v);e=int(e)
        return max(-v-e,0)**2,max(-v+e,0)**2,max(abs(v)-e,0)**2,(abs(v)+e)**2
    a=b=c=d=0
    for w,x,y in zip(h,v,e):
        m=prod(fac(i)for i in Counter(w).values())
        p,q,r,t=term(x,y)
        a+=m*p;b+=m*q;c+=m*r;d+=m*t
    fmt=G['up']
    return [fmt(F(a,d)-F(1,10**21)),fmt(F(b,c))]
if __name__=='__main__':
    result={}
    for s,k in [(-1,'minus'),(1,'plus')]:
        z=ratios('A',s)
        signed=json.loads((base/'checked.json').read_bytes())['A'][k]
        result[k]=dict(five_negative_ratio=z)
        for n,key in [(8,((1,2),((2,2),(2,2)))),(9,((1,1),((2,2),(2,3))))]:
            x=part('A',k,n,False)[key]
            old=G['up'](F(x,3*10**32))
            new=signed[('eight'if n==8 else 'nine')+'_key']
            result[k][str(n)]=[old,new]
        print(k,result[k],flush=True)
    f=base/'quality.json'
    if f.exists():assert result==json.loads(f.read_bytes())
    else:
        with f.open('x')as g:json.dump(result,g,indent=1);g.write('\n')
