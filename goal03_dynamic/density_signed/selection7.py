"""Build the unrounded support of the third cycle's signed seventh-order input."""
from select8 import *
import math
def stream(work):
    blob=(work/'source7').read_bytes()
    assert hashlib.sha256(blob).hexdigest()==json.loads((here/'sources.json').read_bytes())[1]['sha256']
    old={h[:7]:int.from_bytes(z,'little',signed=True)for h,z in record.iter_unpack(blob)}
    hashes=[hashlib.sha256()for i in range(3)]
    files=[work/key for key in ('out7','ans7_7','ans7b')]
    hist=[0]*49
    with files[0].open('rb')as f,files[1].open('rb')as u,files[2].open('rb')as v,(work/'signed7').open('xb')as dest:
        while buf:=f.read(40*32768):
            a,d=u.read(len(buf)),v.read(len(buf))
            for h,x in zip(hashes,(buf,a,d)):h.update(x)
            for (H,*_),(x,*_),(y,*_)in zip(row7.iter_unpack(buf),pair.iter_unpack(a),pair.iter_unpack(d),strict=True):
                k=c.rate(H)
                w=old.pop(H,0)+500*(int.from_bytes(x,'little',signed=True)+int.from_bytes(y,'little',signed=True))//k
                m=c.mul(H);o=c.orbit(H)
                sq=(w/S)**2*m*k*500**6/(o*prod(c.q[i]for i in H))
                level=min(48,max(0,math.ceil(-math.log2(10*sq))))if sq else 48
                hist[level]+=1
                dest.write(struct.pack('<7sxiHBB16s',H,k,m,o,level,w.to_bytes(16,'little',signed=True)))
        assert not u.read(1)and not v.read(1)and not old
    for h,p in zip(hashes,('density_seven','density_pair7','density_cycle')):
        assert h.hexdigest()==json.loads((folder8.parent/p/'checked.json').read_bytes())['sha256']
    return dict(sha256=digest(work/'signed7'),counts=hist)
if __name__=='__main__':print(json.dumps(stream(Path(sys.argv[1])),indent=1))
