"""Directed checks of context headers, orbit labels and repeated-pair multiplicities."""
from independent import *

def contexts(w):
    B=config('density_oct/basis')
    S=json.loads((here/'totals.json').read_bytes())
    assert (w/'b6').stat().st_size==8*S['contexts']
    assert digest(w/'b6')==B['b6']
    R=np.memmap(w/'b6',mode='r',dtype='u1',shape=(S['contexts'],8))
    n=len(R)
    pick={0,1,n-2,n-1,*[n*j//11 for j in range(1,11)]}
    pick.update((int(R[:,7].argmax()),int(R[:,7].argmin())))
    prefix=0;prev=0;mass=0;answer={}
    for j in sorted(pick|{n}):
        prefix+=int(R[prev:j,7].sum())
        for r in range(prev,j,250000):
            a=R[r:min(r+250000,j)]
            mass+=int((a[:,6].astype(np.int32)*a[:,7]).sum())
        if j<n:answer[j]=(j+prefix,bytes(R[j]))
        prev=j
    assert prefix==S['edges'] and mass==B['oriented_edges']
    return answer
def mult(H,A):
    return sum(bytes(t)==bytes(A)for t in combinations(sorted(H),len(A)))
def run(w):
    S=json.loads((here/'totals.json').read_bytes())
    E=config('density_oct/edges')
    assert all(E[k]==S[k]for k in ('edges','sevens','weighted','weighted7','mass48'))
    assert (w/'edges8').stat().st_size==8*(S['contexts']+S['edges'])
    assert digest(w/'out7')==config('density_seven/checked')['sha256']
    if '--hash'in sys.argv:assert digest(w/'edges8')==E['sha256']
    C=contexts(w)
    records=[]
    with (w/'edges8').open('rb')as f,(w/'b8').open('rb')as g,(w/'out7').open('rb')as h:
        for j,(offset,b)in C.items():
            H=b[:6]
            r=orbit(H)
            assert min(r)==H and len(r)==b[6]
            p=opp(total(H))
            A=pair()[p]
            assert len(A)==b[7]
            f.seek(8*offset)
            hdr=struct.unpack('<Q',f.read(8))[0]
            expect=len(A)+128*len(r)
            if p in num:
                u=num[p]
                word=H+bytes([u])
                m=mult(word,(u,))
                R=orbit(word)
                a=(hdr>>13)&((1<<22)-1)
                assert 1<=a<=2361188
                h.seek(40*(a-1))
                assert h.read(7)==min(R)
                expect+=a*2**13+m*2**35+(48//len(R))*2**38+u*2**44
            assert hdr==expect
            for u,v in A:
                x=struct.unpack('<Q',f.read(8))[0]
                k=x%(1<<25)
                assert k<31142228
                word=H+bytes([u,v])
                R=orbit(word)
                g.seek(16*k)
                assert g.read(8)==min(R)
                m=mult(word,(u,v))
                K=sum(mag(V[t])for t in word)
                assert x==k+m*2**25+u*2**30+v*2**37+K*2**44+(48//len(R))*2**51
            records.append([j,offset,H.hex(),len(r),len(A),p in num])
    return dict(checked_contexts=len(records),checked_pairs=sum(row[4]for row in records),
                checked_sevens=sum(row[5]for row in records),rows=records)
if __name__=='__main__':receipt('edges',run(Path(sys.argv[1])))
