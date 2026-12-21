"""Check <g,Zg> by contracting g with g first, then high words by labelled slots."""
from camera import *
def contractions(g):
    raw={v:a for H,a in g.items()for v in ce.orbit(H)}
    @prefix.cache
    def extensions(s,p):
        block=((h,0)for h in raw if len(h)==4)if s==4 else c.replacement(p,s)
        return [(h,bytes(122-i for i in h),F(500**s,c.mul(h)*prefix.prod(c.q[i]for i in h)))for h,r in block]
    def coeff(H):
        v=F()
        for A,B in prefix.blocks(len(H)):
            I=bytes(H[i]for i in A)
            J=bytes(H[i]for i in B)
            for s in range(5-max(len(A),len(B))):
                for u,b,w in extensions(s,-sum(c.w[i]for i in I)):
                    v+=raw[bytes(sorted(I+u))]*raw[bytes(sorted(J+b))]*w
        return v/(T*T)
    return {H:coeff(H)for H in g},raw
def verify(camera,g,gg,raw):
    tab=read('density_mark_center/'+('camera'if camera else'fixed'))
    z={H:prefix.Z(H)for H in g}
    if not camera:assert z[b'']==F(read('density_current/verified')['weighted_U'])
    N=F()
    for H,t in gg.items():
        r=sum(prefix.xi[i]*prefix.q[i]for i in H)
        N+=(z[H]*t+r*F(g[H]**2,T*T))*F(c.orbit(H),c.mul(H)*prefix.prod(prefix.q[i]for i in H))
    assert up(N)==tab['N_g']
    zr={v:a for H,a in z.items()for v in ce.orbit(H)}
    tests=[]
    for n in (6,7,8):
        for m in range(n-4,5):
            a=[v for v in g if len(v)==m]
            b=[v for v in g if len(v)==n-m]
            for t in range(24):tests.append(bytes(sorted(a[(7*t)%len(a)]+b[(5+37*t)%len(b)])))
    for h in list(g)[66::31]:
        for i in range(4):
            for j in range(i+1,4):
                a=bytes(sorted((h[:i]+h[i+1:])+bytes(122-k for l,k in enumerate(h)if l!=i)))
                tests.append(a)
                break
    with accelerated()as api:
        ce.setup(api,[b''],g,[0])
        zlist=ce.expand({H:round(v*weight*10**15)for H,v in z.items()})
        data=b''.join(v.ljust(4,b'\0')+bytes([len(v)])for v,u in zlist)
        api.polar.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int]
        assert api.polar(data,struct.pack(f'<{len(zlist)}q',*(u for v,u in zlist)),len(zlist))==0
        api.polar_probe.argtypes=[ct.c_void_p,ct.c_int]
        api.polar_probe.restype=ct.c_int64
        err=F()
        for H in tests:
            y=F()
            for A,B in prefix.blocks(len(H)):
                I=bytes(H[i]for i in A)
                J=bytes(H[i]for i in B)
                if I in zr:y+=zr[I]*raw[J]
                if len(I)==len(J)==3:
                    p=c.ix.get(sum(c.w[i]for i in I))
                    if p is not None:
                        y+=zr[bytes(sorted(I+bytes([122-p])))]*raw[bytes(sorted(J+bytes([p])))]/prefix.q[p]
            err=max(err,abs(weight*y-api.polar_probe(H,len(H))))
    assert err<40
    return dict(camera=camera,tests=len(tests),N_g=up(N),polar_error_grids=up(err))
if __name__=='__main__':
    g={bytes.fromhex(x[0]):round(x[2]*T)for x in read('density_adjoint4/g')}
    gg,raw=contractions(g)
    ans=[verify(False,g,gg,raw)]
    prefix.xi=[v if prefix.q[i]-prefix.q[61] in (9,18,45) else F()for i,v in enumerate(prefix.xi)]
    ans.append(verify(True,g,gg,raw))
    print(json.dumps(ans,indent=1))
    if '--store'in sys.argv:
        with (here/'audit.json').open('x',encoding='ascii')as f:json.dump(ans,f,indent=1);f.write('\n')
    else:assert ans==read('density_mark_center/audit')
