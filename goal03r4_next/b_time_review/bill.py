"""Independent scalar orientation, layer cake, support-function and ledger check."""
from pathlib import Path
import os,json,hashlib
os.environ['OPENBLAS_NUM_THREADS']='1'
from mpmath import mp
import numpy as np
mp.dps=65
R=mp.mpf
sq=mp.sqrt
def out(*x):print(*[mp.nstr(y,18) if isinstance(y,R) else y for y in x],flush=True)
src=Path(__file__).resolve().parents[1]/'b_time'
root=src.parents[1]
def log():
    md=(src/'freeze.md').read_text(encoding='utf8')
    for name in ('formal','fiber'):
        code=(src/(name+'.py')).read_bytes().replace(b'\r\n',b'\n')
        assert hashlib.sha256(code).hexdigest().upper() in md
    rows=[json.loads(x) for x in (src/'formal.jsonl').read_text().splitlines()]
    assert [x['i'] for x in rows]==list(range(128)) and all(x['size']==16384 for x in rows)
    assert len(set(x['sha'] for x in rows))==128
    n=sum(x['size'] for x in rows)
    assert n==2**21
    total=sum(x['total'] for x in rows)
    assert sum(x['coins']+x['fallback'] for x in rows)==0
    assert 10*2**43*2**14<2**63
    u=(R('8.2')-R(total)/2**43)/(R('.18')*n)
    b=R('.0026')-(u+8*R('1.722529e-7')+R('5.273331e-6'))/R('1.2929168')
    out('rows, integer sum, risk, cap, primary',n,total,mp.exp(-R('8.2')),u,b)
    return b
def layers():
    # Integrate over probability, not over the value axis used by leg_price.py.
    top=np.load(root/'goal03r3/bridge/leg.npz')['top']
    rr=[R(j)/16 for j in range(20)]+[R(j)/8 for j in range(10,24)]+[R(j)/4 for j in range(12,20)]+[R(j)/2 for j in range(10,17)]
    assert len(rr)==top.shape[-1] and rr[-1]==8
    q=list(map(R,('4.475328','4.370336','4.184421','3.912308','3.617226')))
    def tail(x):return mp.erfc(x/sq(2))/2
    for z,k in zip(q,(1,5,25,125,500)):
        # Direct high-precision binomial terms at the printed rational knots.
        u=tail(z);n=4194304
        prob=mp.fsum(mp.binomial(n,j)*u**j*(1-u)**(n-j) for j in range(k))
        assert prob<mp.exp(-16)
    probs=[[tail(z+r) for r in rr] for z in q]
    def cost(axis,pow,th):
        knots=[];rays=[]
        for i,z in enumerate(q):
            for j,r in enumerate(rr):
                a,b=[R(float(x))**pow for x in top[i,:,axis,j]]
                p=probs[i][j]
                knots.append((p,min(max(a-th,0),b)))
                if r==8:
                    knots.append((p,b))
                    exponent=18*pow
                    rays.append((b,b*p*exponent/(8*(8+z)+1-exponent)))
        def val(ceiling,payment):
            x=R(0);bound=ceiling;v=payment
            for p,h in sorted(knots):
                v+=bound*(p-x)
                bound=min(h,bound)
                x=p
            return v+(1-x)*bound
        return min(val(*pair) for pair in rays)
    v=R('2.13')*cost(2,1,R(324)/213)+R('.08')*cost(0,1,R(76)/8)
    a,d=[cost(axis,4,0) for axis in (2,0)]
    rho=mp.exp(-R('.34')*132)/R('.32')**21
    outside=rho**R('.75')*(R('3.31')*sq(sq(a))+R('.13')*sq(sq(d)))
    inside=4*(R('.8')*mp.exp(-R('40.5'))/9+mp.exp(-R('.368')*160)/R('.264')**21/(R('.368')*160))
    total=v+outside+inside
    out('two old fourth bounds',a,d)
    out('inside clip, split, excluded, total',inside,v,outside,total)
    assert total<R('5.273331e-6')
def gradient():
    n=[6,12,24];q=[10,19,46]
    d=list(map(R,['.474314','.455066','.435090']))
    g=list(map(R,['.069011','.084499','.119186']))
    a=[1-R('.000975')*(R('1.67')+x) for x in q]
    b=[a[j-1]*a[(j+1)%3] for j in range(3)]
    delta=[u**4-v**4 for u,v in zip(a,b)]
    c0,c2=R('-.115'),R('-.92')
    c=[c0,-(c0*delta[0]+c2*delta[2])/delta[1],c2]
    def S(r,j):
        return [t*x**(3-j)*y**r for u,v in ((a,b),(b,a)) for t,x,y in zip(c,u,v)]
    vals={(r,j):S(r,j) for r in range(3) for j in range(r+1,4)}
    assert sum(3-r for r,j in vals)==14
    av=[sum((3-r)*row[i] for (r,j),row in vals.items())/14 for i in range(6)]
    def T(i,j):return sq(R(n[i]*n[j])/48)*d[i]*sq(sq(1+R(2)/n[j]))/sq(q[j])
    cost=R(0)
    for r,j,num in ((0,2,1003),(0,3,1051),(1,3,1018)):
        x=R(num)/1000
        u=[abs(v-x*w) for v,w in zip(vals[r,j],av)]
        e=R(0)
        for i in range(3):
            y,z=sorted({0,1,2}-{i})
            e+=(u[y]*T(y,z)+u[z]*T(z,y)+u[3+i]*g[i])**2/n[i]
        cost+=(2-r)*(x*R('.021594')+sq(e))**2/14
    out('signed coefficients, retained gradient',*c,sq(cost))
    assert sq(cost)<R('.013576229')
    assert sq(sum(x*x for x in c)/12)<R('.277')
def net(primary):
    # Upstream interval values of time forms and lag tensors are inputs here.
    # Rebuild the maximization in angular coordinates and common Z scaling.
    z=mp.exp(R('.55')/32)
    U,J,d=map(R,('0.06368865311212564','0.014156647935583409','0.022060126117690117'))
    m,y=R('0.0012760432541778271'),R('0.000841508532907499')
    same,near,far=map(R,('6.233646936371267e-05','9.36618187208777e-06','6.711709512238709e-05'))
    tau=sq(sq(R('1.273945')/R('1.2929168')))
    cw=4**4*R('2.559')**5/(5**5*8**4)
    ct=cw*mp.exp(45*R('.55')/64)
    sameclip=tau**2*cw*mp.hypot(R('.002307456'),R('.002315679'))
    a=d+ct*sq(R(22)/3)
    b=z*sq((U-J)*2/3)
    angle=min(mp.atan2(b,a),mp.asin(y*sq(R('1.5'))/m))
    edge=m*(a*mp.cos(angle)+b*mp.sin(angle))
    lag=R('.001')*R('41.47')**2/sq(3)
    drop=R('.475')*sq(sum(v**2 for v in coeff())/12)
    base=lag+sq(R('.002'))*sq(sq(R(5)/3))*R('39.15')
    add=(R('39.15')*R('.103204')+(2*base+lag/2)*drop)/1000
    zero=z*sq(2*J/3)*sq(R('.002'))*R('.051')*(3*m+add)
    mart=tau*sq(56)*(edge+zero)/16
    net=primary-same-sameclip-near-far-mart-R('1.899925e-6')
    mean=net*R('.004')
    lower=2*mean**2/R('5.5142135985e-6')
    out('clip, martingale, net, mean and KL',sameclip,mart,net,mean,lower)
    assert abs(lower-R('2.9480683412966774e-5'))<R('1e-18')
def coeff():
    a=[1-R('.000975')*(R('1.67')+x) for x in (10,19,46)]
    b=[a[j-1]*a[(j+1)%3] for j in range(3)]
    diff=[u**4-v**4 for u,v in zip(a,b)]
    return R('-.115'),(R('.92')*diff[2]+R('.115')*diff[0])/diff[1],R('-.92')
if __name__=='__main__':
    assert __debug__
    layers();gradient();net(log())
