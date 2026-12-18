"""Exploratory deterministic prices, no population assertions."""
from probe import w,m,np,excess
from scipy.special import ndtr
def value(k,l,N=.021):
    y=np.r_[np.arange(.01,18,.01),np.arange(18,90,.1)]
    s=np.sqrt(2*l)
    a=(np.log(y)-k+l)/s
    G=y*((s*a-1)*ndtr(a)+s*np.exp(-a*a/2)/np.sqrt(2*np.pi))+np.exp(k)*ndtr(a-s)
    best=(9,)
    for beta in np.arange(.115,.54,.02)*np.exp(-k)*np.exp(2*l):
        v=np.max(G[:,None]-beta*(w[None]-y[:,None])**2,0).clip(min=0)@m
        if v+beta*N*N<best[0]:best=(v+beta*N*N,beta,v)
    S=excess(l*4)/4
    diff=.225-l
    # Need per-time RMS 48..63, not the pre bound. Pilot only.
    fee=2.559*diff**.1*S**.9+.035*np.sqrt(diff*S)
    return np.array([k,l,*best,S,fee,best[0]+fee])
if __name__=='__main__':
    print('illustrative only')
    for k in [1.15,1.22,1.3,1.4,1.62,1.75,2.,2.5,2.9]:
        for l in [.065,.075,.085,.10,.125]:
            print(value(k,l))
