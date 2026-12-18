"""Read only completed frozen ledgers. Each circuit has independent auxiliary centres."""
from pathlib import Path
import re,json,sys,os,hashlib,argparse
from mpmath import iv
iv.dps=50
R=iv.mpf
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
src=Path(__file__).resolve().parents[1]/'gauge'
sys.path.insert(0,str(src))
def hashcheck():
    frozen=(src/'freeze-gate.md').read_text('utf-8').lower()
    for fn in ('device.py','testing.py','fullgate.py','nodes.py','orient.c','aligned.py'):
        data=(src/fn).read_bytes().replace(b'\r\n',b'\n')
        check=hashlib.sha256(data).hexdigest()
        if fn in ('device.py','testing.py','fullgate.py'):assert check in frozen
        print('LF SHA256',fn,check)
def read(name,n):
    rows=[json.loads(k) for k in (src/(name+'.jsonl')).read_text().splitlines()]
    assert [r['j'] for r in rows]==list(range(n))
    assert all(re.fullmatch('[0-9a-f]{64}',r['sha256']) for r in rows)
    assert len(set(r['sha256'] for r in rows))==n
    assert all(type(r['total'])==int for r in rows)
    total=sum(r['total'] for r in rows)
    print('ledger',name,'shards',n,'integer sum',total)
    return rows,R(total)*2**-44
def gate():
    rows,v=read('fullgate',512)
    n=512*32*4096
    alpha=R('.999')/2070
    assert all(x['total']<0 for x in rows)
    print('rows, over, max',n,sum(x['over'] for x in rows),max(x['maximum'] for x in rows))
    price=(R('8.6')-v)/(alpha*n)
    print('upper before excess, upper with excess',price.b,(price+R('.00004')).b)
def aligned(blocks):
    rows,v=read('aligned',128)
    n=128*8*128
    assert all(x['total']>0 and x['low']>1e-9 for x in rows)
    print('rows, N cap hits, least orthogonal norm',n,sum(x['clipped'] for x in rows),min(x['low'] for x in rows))
    print('lower including shifted log test',((v-R('8.6'))/(3*n)).a)
    print('optional exact inversion on same event',((iv.exp((v-R('8.6'))/n)-1)/3).a)
    if blocks:
        import aligned
        fn=aligned.prepare()
        try:
            for j in blocks:
                y=aligned.part(j,fn)
                assert all(y[k]==rows[j][k] for k in ['j','total','sha256','clipped'])
                print('CPU replay SHA matched',j,y['clipped'],y['sha256'],flush=True)
        finally:fn[0]()
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--fullgate',action='store_true')
    parser.add_argument('--aligned',action='store_true')
    parser.add_argument('--replay',nargs='+',type=int)
    a=parser.parse_args()
    assert __debug__
    hashcheck()
    print('risk per product test',iv.exp(R('-8.6')).b)
    if a.fullgate:gate()
    if a.aligned or a.replay:aligned(a.replay)
