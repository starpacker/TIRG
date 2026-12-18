"""Only the 512 development fields and published old prices. No formal data scan."""
from rows import *
import pair
def pilot():
    pair.verify()
    src=base/'research162/state.py'
    g={'__file__':str(src)}
    exec(src.read_text().split('for j in range(96):')[0],g)
    g['params']['workers']=1
    Z=np.load(base/'research051/dev.npy')
    fields=g['vals'](Z).T
    l,r=ranges(*fields[8:10])
    print('development fields by class, ambiguous',np.bincount(l,minlength=len(prices)),sum(l!=r))
    calc.ctx['prepare']()
    import scipy.fft as f
    x=f.fftn(f.irfftn(Z,s=(13,)*3,axes=(1,2,3),norm='forward'),axes=(1,2,3),norm='forward')
    l,r,v,err=direct(np.ascontiguousarray(x[(slice(None),*calc.force.wave.T)]))
    print('direct class counts, ambiguous, rel err',np.bincount(l,minlength=len(prices)),sum(l!=r),err)
    print('mean and maximum charge',*[f(np.array([prices[i][0] for i in r])/1000) for f in (np.mean,np.max)])
    for u in (.38,.42,.47):
        # Published log lower sums for 24,30,36 old products, approximated by the dominant term.
        for c,logloss,tail in [(24,40.3,2.272e-6),(30,32.2,1.636e-6),(36,26.9,1.239e-6)]:
            v=(3.019*(u*logloss/.628+16)/393216+.99*7.44e-6)*c/1000
            print('illustration, charge, scale, static product, dynamic',u,c,v,.0001183+16*(v+tail))
if __name__=='__main__':pilot()
