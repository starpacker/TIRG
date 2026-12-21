"""Pilot hidden lift for conditional covariance."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_lag_lift'))
from compact import *
from math import factorial
work=Path(__file__).resolve().parent
def rec(L):
    return b''.join(struct.pack('<B3s4xq',len(T),bytes(fh.index[i]for i in T),co.ir(x))for T,x in L.items())
def mul(T):return prod(fac(i)for i in Counter(T).values())
@contextmanager
def engine(source='charges.c'):
    with tempfile.TemporaryDirectory(prefix='tirg-cond-')as td:
        f=Path(td);lib=f/('hs.dll' if os.name=='nt'else'hs.so')
        zig=f.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(work/source),'-o',str(lib)],cwd=td,check=True)
        dll=ct.CDLL(str(lib));v=ct.c_void_p;t=ct.c_int
        dll.init.argtypes=[v]*3;dll.extra.argtypes=[t,v];dll.frame.argtypes=[t,v,t,v,t,ct.c_int64]
        dll.shift.argtypes=[t,v]
        dll.result.argtypes=[t,v,v];dll.rawrow.argtypes=[v,t,v]
        assert not dll.init(co.ip(co.encode(h)for h in co.vectors),co.ip(int(500*q[h])for h in co.vectors),b''.join(g[:123]for g in co.group))
        try:
            from itertools import combinations_with_replacement as cw
            C={():H.e0}
            for x in q:C[x,]=H.e1
            for i,j in cw(q,2):
                k=diff(i,neg(j))
                if k in K:C[i,j]=H.g(k,i,j)
            for i,j,l in cw(q,3):
                k=diff(diff(i,neg(j)),neg(l))
                if k in K:C[i,j,l]=F(-1,6)
            rc=dll.extra(len(C),rec(C));assert not rc,rc
            del C
            yield dll
        finally:
            dll.release()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(dll._handle)
def pol(cam,s,k,no0=False):
    visible={i for j in view(cam)for i in (j,neg(j))}
    if no0:visible.add(H.O)
    M,G={},{}
    for T,x in defect(k,s).items():
        if not x:continue
        d=len(T)
        Q=sum(q[j]for j in T if j not in visible)
        a=x*mul(T)/fac(d-1)
        for i in set(T)-visible:
            p=T.index(i)
            W=T[:p]+T[p+1:]
            assert W not in G
            G[W]=a
            M[W]=a/Q
    return M,G
def bank0(dll,M,G,t,a=F()):
    z=co.encode(t)
    rc=dll.frame(len(M),rec(M),len(G),rec(G),z,co.ir(a));assert not rc,rc
    B={}
    for d in range(0,5 if G else 6):
        dst=ct.create_string_buffer(24*50000);used=(ct.c_int64*2)()
        rc=dll.result(d,dst,used);assert not rc,rc
        if not used[0]:continue
        data=[{}for i in range(d+1)]
        for l,r,u,v in struct.iter_unpack('<iiQQ',dst.raw[:24*used[1]]):
            assert r not in data[l]
            data[l][r]=F(u+(v<<64),2**104*comb(d,l))
        assert len({sum(r.values())for r in data})==1 and set(data[0])=={0}and set(data[-1])=={z}
        B[d]=data
    return B
def trial(dll,cam,s):
    O=view(cam)
    F0=O+[neg(k)for k in O]
    R={k:pol(cam,s,k,'--no0'in sys.argv)for k in F0}
    norm4=cost=charge=0
    factor=F(17 if s==1 else 23,40)
    for k in O:
        M=R[k][0]
        if '--linear'in sys.argv:
            M={T:y for T,y in M.items()if len(T)==1}
            r={T:x*mul(T)/6 for T,x in defect(k,s).items()if len(T)==3 and set(T)-set(F0)}
            assert not dll.shift(len(r),rec(r))
        nn=moments({(H.O,)*d:F()for d in (2,3)}|M)
        cost+=2*float(nn['L4'])**2
        B=bank0(dll,M,{},k)
        e=[fac(d)*u[0][0]for d,u in B.items()]
        u=sum(e)
        four=p.walk(B)
        eight=fock.rbound(B)
        norm4+=2*float(four+sigma*sq(eight))**.5
        print('MC',k,'rms-4',float(four+sigma*sq(eight))**.25,'M4',nn['L4'],'gamma',[float(j)**.5 for j in e],flush=True)
        for l in F0:
            T=bank0(dll,M,R[l][1],diff(k,neg(l)))
            u=sum(fac(d)*h[0][0]for d,h in T.items())
            four=p.walk(T)
            score=u+sigma*sq(four-u*u)
            charge+=2*float(score)
            print('IF',k,l,float(u)**.5,float(score)**.5,flush=True)
    print('total',cam,s,'MC4',norm4**.5,'M4',cost**.5,'prod',charge**.5,'break-even', (1.4-charge**.5)/1.4**.5)
if __name__=='__main__':
    with engine()as dll:
        trial(dll,sys.argv[1],int(sys.argv[2]))
