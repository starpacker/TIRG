"""Fifth chaos alone, sparse ordered support and direct low-rank control."""
from close import *
import gzip,struct
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import gmres

def table():
    raw=gzip.decompress((home.parent/'density_patch/operator.gz').read_bytes())
    n,=struct.unpack_from('<Q',raw)
    den,H,c=json.loads(raw[8:8+n])
    keys=[bytes.fromhex(s)for s in H]
    ptr=np.frombuffer(raw,'<u4',len(H),8+n)
    count=int(ptr[-1]);off=8+n+4*len(H)
    ind=np.frombuffer(raw,'<u2',count,off)
    code=np.frombuffer(raw,'<u4',count,off+2*count)
    assert len(keys)==11593 and count==2509761
    M=csc_matrix((np.asarray([x/den for x in c])[code],ind,ptr),shape=(len(keys),len(keys)-1))
    return keys,M
def index5(keys):
    tab=np.zeros((1<<20,2),np.int32)
    n=0
    for i,H in enumerate(keys[848:]):
        assert len(H)==5
        for key in {word(canon(g[list(H)])[:-1])for g in sym}:
            h=((key*2654435761)&0xffffffff)>>12
            while tab[h,0]:h=(h+1)&1048575
            tab[h]=(key,i)
            n+=1
    assert n<2**19
    return tab
def get_rows(keys):
    orbit=index5(keys)
    ops=raw()
    g=np.zeros(1)
    result={}
    with library(True)as apply:
        for E in sorted(groups(),key=len):
            name=code(E)
            dest,note=paths(E)
            info=json.loads(note.read_bytes())
            src=np.fromfile(dest,hdtype)
            assert sha256(src.tobytes()).hexdigest()==info['sha256']
            row=np.zeros(10745)
            _,calls=contract(apply,E,g,ops,src,orbit,row)
            print(name,calls,np.linalg.norm(row),flush=True)
            result[name]=row
    return result
def predict(keys,M,rows):
    W=[];rates=[]
    for H in keys:
        R=tuple(f.ms[i]for i in H)
        o=len({bytes(sorted(g[list(H)]))for g in sym})
        W.append(sqrt(f.nu(R)/o))
        rates.append(sum(f.q(j)for j in R))
    rates=np.asarray(rates)
    W=np.asarray(W)
    # Ensure orbit size uses integer lists. NumPy uint8 elements occupy one byte.
    a=json.loads((home/'low.json').read_bytes())
    w=sum(np.array(k)for k in a['pre_by_group'].values())
    np.testing.assert_allclose(w*W[:848],a['normalized'],rtol=1e-9,atol=1e-14)
    c=np.r_[w,sum(rows.values())]
    v=c*W
    B=(-M[1:]).multiply(W[1:,None]).multiply(1/(W[1:]*rates[1:])[None,:]).tocsr()
    y,info=gmres(B,v[1:],rtol=2e-13,atol=0.,restart=35,maxiter=12)
    assert info==0
    psi=y/(W[1:]*rates[1:])
    final=(c+M@psi)*W
    assert np.linalg.norm(final[1:])<2e-9
    n2=(v[848:]**2).sum()
    neg2=(v[848:]**2/rates[848:]).sum()
    print('fifth L2^2, negative2',n2,neg2,'source',final[0],'residual',np.linalg.norm(final[1:]),flush=True)
    return dict(fifth=c[848:].tolist(),psi=psi.tolist(),center=float(final[0]),
                norm2=float(n2),negative2=float(neg2),residual_l2=float(np.linalg.norm(final[1:])))
def main():
    dest=home/'five.json'
    keys,M=table()
    if '--fast'in sys.argv:rows={'all':np.asarray(json.loads(dest.read_bytes())['fifth'])}
    else:rows=get_rows(keys)
    data=predict(keys,M,rows)
    if '--store'in sys.argv:
        with dest.open('x',encoding='ascii') as g:json.dump(data,g,indent=1);g.write('\n')
    else:
        old=json.loads(dest.read_bytes())
        for k in ('center','norm2','negative2','fifth','psi'):
            np.testing.assert_allclose(old[k],data[k],rtol=1e-7,atol=1e-7)
if __name__=='__main__':main()
