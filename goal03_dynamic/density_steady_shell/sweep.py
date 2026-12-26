from pilot_shell import *
import json
def run():
    x=X()
    eng=experiment.Ex('../density_steady_shell/sweep.c')
    d=eng.d
    d.debit.argtypes=d.cost.argtypes
    d.debit.restype=None
    steps=[0,.125,.25,.375,.5,.625,.75,1,1.25,1.5,2]
    f=[];result=[]
    for L,C in [(160,16),(220,32)]:
        for m,k,rho in [(8,2,0.),(6,3,.45),(6,4,.30),(8,3,.06),(8,4,.04),(8,4,.02),(8,4,.01)]:
            f.extend([[L,np.log(C)-1.e-12,.03125,r,m,k,rho]for r in steps])
            result.append(dict(L=L,C=C,tau=.03125,m=m,k=k,rho=rho))
    f=np.ascontiguousarray(f,dtype='d')
    a=np.empty((len(x),len(f),3))
    try:d.debit(eng.tab,eng.shift,eng.quad,len(x),x.ctypes.data,len(f),f.ctypes.data,a.ctypes.data)
    finally:eng.clean()
    a=a.reshape(len(x),len(result),len(steps),3)
    print('max of two centers')
    for rec,z in zip(result,a.transpose(1,0,2,3)):
        print(rec['L'],rec['m'],rec['k'],rec['rho'],*['%.3g'%v for v in z.max((0,2))])
        rec.update(cost=z.tolist())
    return dict(steps=steps,cases=result)
if __name__=='__main__':
    answer=run()
    if '--write' in sys.argv:
        with (here/'sweep.json').open('x')as f:json.dump(answer,f,indent=2)
