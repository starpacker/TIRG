"""Recheck each linear residual via symmetric triangular action, in 80-digit decimals.
This is an independent diagnostic, not the proof of matrix positivity."""
from rows import *
from decimal import Decimal as D,getcontext
getcontext().prec=80
def f(v):
    a=F(v)
    return D(a.numerator)/a.denominator
def check(space):
    trial=read('density_hist_band/trial')
    old=read('density_hist_radius/357')
    forms=read('density_hist_radius/357_forms')
    result=read('density_hist_band/checked')
    words,I,J,A=band(space)
    sy=read('density_hist_band/rows')
    assert len(sy)==7959 and all(h.hex()==z[0]for h,z in zip(words,sy))
    choose=[i for i,h in enumerate(words)if len(h)<=12]
    m=np.memmap(space/'mat',mode='r',dtype='i8',shape=(7959,7959))
    Q=D(2)**40
    v=[D(1)]+[D(t)/10**12 for t in old['point']]
    out=[]
    for c in 'AB':
        for tag in ('plus','minus'):
            x=trial[c][tag]
            y=np.zeros(7959,dtype='int64')
            y[choose]=x['y']
            b=[0]*7959
            for i,j,a in zip(I.tolist(),J.tolist(),A.tolist()):
                b[j]+=int(y[i])*a
            p=[sum(u*a for u,a in zip(v,row))+t for t,row in zip(b,zip(*forms['rhs']))]
            p=[z/(Q*10**12)for z in p]
            cost=f(old['raw'])
            for z,h in zip(y,sy):
                l=D(int(z))/10**12
                cost-=(l-D(h[2])/10**20)**2-(D(h[2])/10**20)**2
            a=result[c][tag]
            assert abs(cost-D(a['direct']))<D('1e-16')
            out.append((p,np.array(x['x'],dtype='int64'),a))
    # Radix 2^15 per limb, bottom triangle compressed into full blocks as needed.
    N=1<<15
    values=np.array([v for _,v,_ in out],dtype='int64').T.copy()
    pieces=[]
    for _ in range(4):pieces.append(values%N);values//=N
    pieces.append(values)
    assert max(abs(values.ravel()))<N
    diff=[D()for _ in out];quad=diff.copy()
    for i in range(0,len(m),128):
        step=min(len(m)-i,128)
        rows=m[i:i+step].copy()
        for j,row in enumerate(rows):
            row[i+j+1:]=m[i+j+1:,i+j]
        products=np.zeros((step,len(out)),dtype=object)
        for j in range(4):
            limb=rows%N if j!=3 else rows
            assert limb.min()>-N and limb.max()<N
            for z,piece in enumerate(pieces):products+=(limb@piece).astype(object)*N**(j+z)
            if j!=3:rows//=N
        for k,(p,x,_)in enumerate(out):
            for j,a in enumerate(products[:,k].tolist(),i):
                q=D(a)/(Q*10**18)
                diff[k]+=(p[j]-q)**2
                quad[k]+=q*int(x[j])/10**18
    for k,(_,_,result)in enumerate(out):
        assert abs(D(result['quad'])-quad[k])<=D('1e-24')
        assert diff[k].sqrt()<=D(result['defect'])
        print(k,round(quad[k],10),round(diff[k].sqrt(),13))
if __name__=='__main__':check(Path(sys.argv[1]))
