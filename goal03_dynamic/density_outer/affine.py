"""Affine normalization on the signed metric. No repeated band assembly."""
from signed import *
def empty(space):
    d=F('2.88')
    y=rt(1/d)
    c=[0]*ncol
    k=0
    for key,i,v in SM.iter_unpack((space/'p0').read_bytes()):
        if not any(key):
            assert i<0
            c[-i-1]+=y*v
            k+=1
    assert k==182
    return c
def margin():
    floor=F(1,4096)-F(exact['row_max'],exact['denominator'])
    assert floor>F(1,8192)
    return floor
def upper(quad,err):
    return (sqrt(quad)+err/sqrt(margin()))**2
def ebound(raw,sz):
    return sqrt(F(meta['entries']))*sqrt(raw)/Q+sqrt(F(meta['norm2']))*sqrt(F(sz))/(P*Q)
def affine(space,solve=False):
    c=empty(space)
    x=propose(space,[c])[0] if solve else read('density_outer/empty')
    y=exact_mv(space,[x])[0]
    l2=F(sum((a*X-b*P)**2 for a,b in zip(c,y)),(P*Q*X)**2)
    quad=F(sum(a*b for a,b in zip(x,y)),Q*X**2)
    diag=F(1)/F('2.88')
    err=sqrt(l2)+ebound(diag,1)
    cost=diag+upper(quad,err)
    return dict(raw=up(diag),quad=up(quad),err=up(err),norm=up(cost),credit=str((10**15//cost)/F(10**15))),x
if __name__=='__main__':
    result,x=affine(Path(sys.argv[1]),'--solve'in sys.argv)
    print(result)
    if '--write'in sys.argv:
        for name,d in [('empty',x),('credit',result)]:
            with (here/(name+'.json')).open('x',encoding='ascii')as f:json.dump(d,f);f.write('\n')
    else:assert result==read('density_outer/credit')
