from project import *
def screen():
    data=setup(4096)
    Q={int(k):int(v)*1.e-30 for k,v in csv.reader((root/'research338/excess.csv').open())}
    guard,fn=compilefn()
    for D,b,k in [(.12,.090,480),(.10,.09,470),(.08,.09,460),(.06,.090,440),(.095,.115,450),(.12,.12,460)]:
        for p in (1.5,1.75):
            for tau in (.75,.80,.85,.89):
                cost=3*D*np.exp(-.00096*k)/b*Q[k]
                z=report(data,make(fn,tau,p,g=4.6,D=D,k=k,b=b))
                ratio=round(cost+z[3]+tau*(223 if p==1.5 else 219))
                print('static',D,b,k,tau,p,'art',z[3],round(cost,1),'full',ratio,flush=True)
if __name__=='__main__':screen()
