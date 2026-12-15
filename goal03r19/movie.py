"""B five-frame observation lower bound at the original interval, continuous startup."""
from mpmath import iv
R=iv.mpf
iv.dps=45
def edge():
    w=list(map(R,['-.115','-.195','-.92']))
    q=list(map(R,[11,20,47]))
    n=R('.001') # common upper for the three independent complex noise variances
    # Increasing independent noise only increases the squared norm
    v=[1/x+n for x in q]
    r=[iv.exp(-x/250)/x/u for x,u in zip(q,v)]
    M=sum(w[i]*w[j]*(1-r[0]*r[1]*r[2] if i==j else r[i]*r[j]-r[3-i-j]) for i in range(3) for j in range(3))
    variance=M*v[0]*v[1]*v[2]
    H=R('11.276')
    upper=(H+R('.289')*iv.sqrt(12*H))*variance
    z=R('6.2')
    # Noiseless product plus readout corrections in the conditional second moment
    B=z**3/(4*iv.sqrt(2))
    price=(2*sum(map(abs,w)))**2*(B**2+3*n*(z/iv.sqrt(2))**4+3*n**2*(z/iv.sqrt(2))**2+n**3)
    cost=R('2.113e-10')**(1-R(6)/160)*price
    print('single Gaussian, stopped, hit, total edge second moment',*(float(x.b) for x in (variance,upper,cost,upper+cost)))
    return upper+cost
def certify(f,b,e):
    # f Gibbs center lower, b odd RMS bound, e even sd bound
    data=[('.199','.443','.225','.468','7.89e-9'),('.258','.508','.289','.535','2.077e-5')]
    prices=[]
    for a,v,c,d,hit in data:
        first=f-R(a)*e-R(v)*b
        likelihood=iv.sqrt(1+R(c)**2+R(d)**2)
        second=R('.002')*likelihood*iv.sqrt(R('4.741')*(R('.068')**2+R('.00001')))
        margin=first-second-R(hit)-R('1e-17')
        print('first second hit margin',*(float(z) for z in [first.a,second.b,R(hit).b,margin.a]))
        prices.append(margin)
    mean=sum(prices)/500
    assert mean>0
    kl=2*mean**2/edge()
    print('observable mean and KL lower',float(mean.a),float(kl.a))
    return mean,kl
if __name__=='__main__':edge()
