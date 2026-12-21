"""Read the complete eighth trial once, keeping all links of selected new targets."""
from reverse import *
from math import ceil

def view(work,n):
    path=work/f'candidate8_{n}'
    chosen=pick(work)
    images.cache_clear()
    a=data(work,chosen,path)
    with path.open('rb') as f:
        sha=digest(iter(lambda:f.read(1024*1024),b''))
    record=here.parent/'density_oct'/f'action{n}.json'
    if record.is_file():
        assert json.loads(record.read_bytes())['sha256']==sha
    rows=[]
    for H in chosen:
        l=u=F()
        for k,c in inward(H,True).items():
            x,y=a.get(k,(0,0))
            l+=c*(x if c>=0 else y)
            u+=c*(y if c>=0 else x)
        assert l<=u
        rows.append([H.hex(),l//1,ceil(u)])
    stats=apply(chosen,a,True)
    return dict(trial=sha,unit='1e-18 micro',stats=stats,rows=rows)
def load_rows(n=3):
    for h,x,y in json.loads((here/f'candidate{n}.json').read_bytes())['rows']:
        yield bytes.fromhex(h),F(x),F(y)
if __name__=='__main__':
    n=int(sys.argv[2])
    s=view(Path(sys.argv[1]),n)
    print(s['stats'],s['trial'])
    dump(s,f'candidate{n}.json')
    print(hashlib.sha256((here/f'candidate{n}.json').read_bytes()).hexdigest())
