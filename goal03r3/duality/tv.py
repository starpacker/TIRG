"""Diagnostics for a locally capped comparison, preserving the target exactly after fees."""
from transfer import *
def price():
    grid=np.arange(65,301,1)
    z=-ndtri(np.array([float(probability(F(int(i),100)))/2 for i in grid]))
    for i,c in enumerate(grid[:80]/100):
        shift=np.sqrt(2*c*np.arange(64)/64)[:,None]
        p=ndtr(shift-z)+ndtr(-shift-z)
        f=np.sqrt(grid/6400/np.pi)
        t=p[:,i:-1]@np.diff(f[i:])+p[:,-1]
        if i%4==3:print(c,1e6*t[:48].sum(),1e6*t.sum(),1e6*t[-1])
if __name__=='__main__':price()
