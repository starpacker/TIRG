"""Exact fixed-trial replay with independent positive and negative diagonal factors."""
from data import *
from functools import cache
output=base.out
root=base.ur
X=10**18
L=10**20
@cache
def profile(p):
    assert p!=0
    h=F(p,500)
    dp=h+alpha*(h+144)*(p>0)
    v=isqrt((dp**2*L**2/abs(h))//1)
    return (v if p>0 else -v),dp/abs(h)
def test(f,y,entry,E,x,t,u,center,r7,other,only=False):
    assert all(type(v)is int and abs(v)<9*X for v in y+x+[t]) and len(y)==len(entry)and len(x)==len(u)==7959
    tau=F(t,D)
    assert tau>0
    rhs,gap=(a.copy()for a in base.reference())
    for i,j,r in struct.iter_unpack('<iiq',E):
        n=y[i]
        rhs[j]+=n*D*r
        gap[j]+=abs(n)*D
    defect=root(F(sum((abs(p-v*(D**2//X))+g)**2 for p,v,g in zip(rhs,u,gap,strict=True)),(P*D**2)**2))
    quad=F(sum(i*j for i,j in zip(x,u,strict=True)),P*X*X)
    inverse=(root(quad)+root(F(8192))*defect)**2
    direct=F(base.B0['raw'])
    diag=Counter()
    cross=0;res=[0,0,0]
    assert L%FG==0
    for i,((p,z,e),wi,(val,er)) in enumerate(zip(entry,y,f,strict=True)):
        assert e>=0 and er>=0
        cross+=z*wi+abs(wi)*e
        diag[p]+=wi*wi
        scale,_=profile(p)
        idx=0 if p<0 else 1 if i<6051+176058 else 2
        res[idx]+=(abs(t*val*(L//FG)-wi*scale)+t*er*(L//FG)+abs(wi))**2
    signed=sum(profile(p)[1]*m for p,m in diag.items())/D**2
    direct+=signed+F(2*cross,D*Y)
    known=[F(i,(D*L)**2)for i in res]
    band=(direct+inverse)/(4*k*tau)
    rest=sum(known)/(4*d*tau)
    outside=tau*(r7+other)/(4*d)
    total=center+band+rest+outside
    obj=dict(direct=output(direct),inverse=output(inverse),defect=output(defect),quad=output(quad),
        signed_diag=output(signed),cross=output(F(2*cross,D*Y)),known_squares=list(map(output,known)),
        center=output(center),band=output(band),known=output(rest),remaining7=output(r7),
        remaining8_12=output(other),outside=output(outside),tau=str(tau))
    if not only:obj['actual_fourth']=output(total)
    else:obj['density_distance']=output(root((direct+inverse)/(4*k*d)+sum(known)/(4*d*d)))
    return obj
def proof(work,space,files):
    sys.path.insert(0,str(home.parent/'density_outer'))
    import signed as s
    assert F(1,4096)-F(s.exact['row_max'],s.exact['denominator'])>F(1,8192)
    E=edges(work)
    info=setting(work).tolist()
    keys=[*records(),('null','')]
    vs=[]
    for c,t in keys:
        blob=gzip.decompress((files/(c+t+'.gz')).read_bytes())
        vec=np.frombuffer(blob,'<i8')
        assert len(vec)==299369+7960
        vs.append(vec.tolist())
    products=s.exact_mv(space,[v[-7960:-1]for v in vs])
    out={j:{}for j in 'AB'}
    for (c,tag),v,u in zip(keys,vs,products,strict=True):
        if c=='null':
            center=r7=rest=F()
            f=[(0,0)]*len(info)
        else:
            center,r7,rest,f=target(work,c,tag)
            f=f.tolist()
        obj=test(f,v[:-7960],info,E,v[-7960:-1],v[-1],u,center,r7,rest,c=='null')
        if c=='null':out['null']=obj
        else:out[c][tag]=obj
        print(c,tag,obj.get('actual_fourth'),obj.get('density_distance'),flush=True)
    return out
if __name__=='__main__':
    work,space=map(Path,sys.argv[1:3])
    dest=work if '--save'in sys.argv else home
    o=proof(work,space,dest)
    f=dest/'checked.json'
    if f.is_file():assert json.loads(f.read_bytes())==o
    elif '--save'in sys.argv:
        with f.open('x')as fp:json.dump(o,fp,indent=1);fp.write('\n')
    for p in ('words.bin','basis.bin','edges.bin','affine.bin','A.json.gz','B.json.gz'):
        data=(work/p).read_bytes()
        print(p,sha256(gzip.decompress(data)if p.endswith('.gz')else data).hexdigest())
