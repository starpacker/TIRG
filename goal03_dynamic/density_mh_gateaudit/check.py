"""Audit fixed analytic curves, both original camera arms, no random draws."""
from dense import *
from fractions import Fraction as Fr
from mpmath import mp
def analytic():
    mp.dps=60
    phi=lambda t:mp.exp(-t*t/2)/mp.sqrt(2*mp.pi)
    constants=['.398942280402','.197796557402','.083315470589','.029306793764',
               '.008490702618','.002004137181','.000382154319']
    slacks=[]
    for i,j in enumerate(constants):
        u=mp.mpf(i)/2
        slacks.append(mp.mpf(j)-phi(u)+u*mp.erfc(u/mp.sqrt(2))/2)
    assert min(slacks)>0 and mp.sqrt(mp.mpf(7)/12)<mp.mpf('.763762616')
    assert phi(1)/2<mp.mpf('.120985363')and phi(0)/2<mp.mpf('.199471141')
    assert mp.exp('.54')/mp.mpf('.62632568')<mp.mpf('2.74') and mp.exp('.54')<mp.mpf('1.717')
    assert sum(Fr(str(v))for v in W)==1
    r=Fr(1,16)
    U=r*Fr('.004071410')+(1-r)*Fr('.000209423')+24*Fr('.0000034031')
    assert U<Fr('.000532472')
    return dict(hinge_min_slack=mp.nstr(min(slacks),16),gibbs_max=mp.nstr(mp.exp('.54'),16),
               ratio=mp.nstr(mp.exp('.54')/mp.mpf('.62632568'),16),U=str(U))
def run():
    lib,done=space.gcc(base/'bridge.c')
    tri=shells()
    p=ct.c_void_p; f=ct.c_double; i=ct.c_int
    lib.eval_one.argtypes=[p,p,i,p,f,f,f,f,p,p,p,i,p,p]
    lib.eval_batch.argtypes=[p,i,p,p,f,f,f,f,p,i,p,p]
    lib.eval_batch.restype=i
    lib.copy10.argtypes=[p];lib.copy10.restype=None
    lib.matrix.argtypes=[p,p,p,p];lib.matrix.restype=None
    plan=ct.create_string_buffer(space.data())
    assert lib.plan_size()==len(space.data())
    x=np.arange(1,n+1,dtype=float)
    cases=[]
    for j in range(4):
        vals=np.cos(2*x**2/(j+4))+np.sin(3*x/(1+j))
        vals[0]=(-1)**j*2
        if j==2:vals*=np.where(q==82,1,.3)
        if j==3:vals*=np.where(q<=19,.5,1)
        cases.append(vals*(1.1+.26*j)/norm(vals))
    data=np.ascontiguousarray(cases)
    grid=np.array([.01,.05,.08,.12,.18,.25,.5,1.,2.,4.,8.])
    errs=Counter();passed=0
    def err(k,x,y):
        a=np.max(abs(np.array(x)-np.array(y)))
        errs[k]=max(float(a),errs[k]);assert a<2e-10,(k,a,x,y)
    try:
        weight=np.zeros(len(data))
        ind=np.full((len(data),2),-1,'i4')
        boxes=np.zeros((len(data),12))
        assert lib.eval_batch(plan,len(data),data.ctypes.data,W.ctypes.data,5.,10.,.25,24.,
            grid.ctypes.data,len(grid),boxes.ctypes.data,ind.ctypes.data)
        weight=boxes[:,0]
        for j,v in enumerate(data):
            e=np.empty(N);T=np.empty((n,n))
            lib.matrix(plan,v.ctypes.data,e.ctypes.data,T.ctypes.data)
            err('synthesis',e,E@v);err('multiplication',T,mat((E@v)**2))
            raw,local=terms(v,tri)
            for arm in (0,1):
                obs=np.empty(16);a=np.empty(10)
                mat0=np.empty((117,117));vec=np.empty((8,117))
                ok=np.empty(len(grid),'i4')
                success=lib.eval_one(plan,v.ctypes.data,arm,W.ctypes.data,5.,10.,.25,24.,
                        obs.ctypes.data,ok.ctypes.data,grid.ctypes.data,len(grid),mat0.ctypes.data,vec.ctypes.data)
                assert success==1,(j,arm)
                lib.copy10(a.ctypes.data)
                err('gate_inputs',raw,a)
                scalars,shared,t=local(arm,obs[1:8])
                err('gibbs_and_cross',np.r_[obs[0],obs[8]],np.asarray(scalars)[[0,2]])
                err('shared',mat0,shared);err('columns',vec,t)
                top=max(np.linalg.eigvalsh(shared+t[i:i+2].T@t[i:i+2])[-1]for i in range(0,8,2))
                assert np.min(abs(grid-top))>1e-5
                assert np.array_equal(grid>top,ok)
                rank=np.flatnonzero(ok)
                assert ind[j,arm]==(int(rank[0])if len(rank)else -1)
                err('batch_weight',weight[j],scalars[0])
                passed+=len(grid)
                print(j,arm,'R S',obs[1],obs[2],'peak',top,flush=True)
    finally:done()
    return dict(constants=analytic(),fields=len(cases),Schur_tests=passed,max_errors=dict(errs))
if __name__=="__main__":
    out=run()
    print(json.dumps(out,indent=1))
    target=base/'fast.json'
    if target.exists():
        a=json.loads(target.read_bytes())
        assert a['constants']==out['constants']and a['Schur_tests']==out['Schur_tests']
    elif '--save'in sys.argv:
        with target.open('x')as fp:json.dump(out,fp,indent=1);fp.write('\n')
