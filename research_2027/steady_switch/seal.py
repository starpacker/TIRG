"""Source and private randomization. No predictions are made in this module."""
from pathlib import Path
import hashlib, json, secrets, random, io, zipfile, re, sys
import numpy as np
from scipy.io import loadmat

D=Path('data')
P=Path('private')
FIELD=D/'B1_CL4_20.csv'
LAB=D/'S3.zip'
TAB=D/'S3.xlsx'
MD5={FIELD:'38c6d4e7f776c4a30fac0778ee246526', LAB:'506a45b3e72e719cabc2e58d361cf905', TAB:'346c532ee0f52b3b08f769bb84d89f04'}

def digest(f, algo='sha256'):
    with open(f,'rb') as stream:
        return hashlib.file_digest(stream,algo).hexdigest()

def check(f):
    assert digest(f,'md5')==MD5[f],f

def dump(f,o):
    Path(f).write_text(json.dumps(o,sort_keys=True,ensure_ascii=False,indent=1,allow_nan=False)+'\n')

def order(kind,n):
    P.mkdir(exist_ok=True)
    k=P/(kind+'_keys.json')
    if not k.exists():
        dump(k,dict(n=n,coins=secrets.token_hex(n),shuffle=secrets.token_hex(32)))
    key=json.loads(k.read_text())
    assert n==key['n']
    idx=list(range(n))
    random.Random(int(key['shuffle'],16)).shuffle(idx)
    return idx,np.array([1-2*(v&1) for v in bytes.fromhex(key['coins'])],int)

def write(kind,a,**details):
    blind=P/kind
    blind.mkdir(exist_ok=True)
    f=blind/'input.npy'
    np.save(f,a,allow_pickle=False)
    dump(kind+'_commit.json',dict(n=len(a),sha256_inputs=digest(f),
         sha256_secret=digest(P/(kind+'_keys.json')),**details))

def field_starts(t):
    cuts=np.flatnonzero(~(np.abs(np.diff(t)-.05)<=.01))+1
    ends=np.r_[0,cuts,len(t)]
    no_drop=np.concatenate([np.arange(i,j-1199,1200,dtype=int) for i,j in zip(ends,ends[1:]) if j-i>=1200])
    return no_drop,len(cuts)

def field():
    import pandas as pd
    check(FIELD)
    z=pd.read_csv(FIELD,usecols=['Time','B1Pos'])
    assert list(z)==['Time','B1Pos']
    t,v=z.to_numpy(float).T
    starts,cuts=field_starts(t)
    u=np.remainder(v[starts[:,None]+np.arange(1200)]/360.,1.)
    valid=np.isfinite(u).all(1)
    u=u[valid]
    np.save(P/'field_starts.npy',starts[valid])
    idx,sign=order('field',len(u))
    bits=np.stack([(u<.36)|((u>=.45)&(u<.56)),u<.47],axis=1)[idx]
    bits[sign<0]=bits[sign<0,:,::-1]
    write('field',np.packbits(bits,axis=2),rows=len(v),breaks=cuts,bad_angles=int(sum(~valid)),
          tails=len(v)-1200*len(starts),md5=MD5[FIELD])

def cohort():
    with zipfile.ZipFile(LAB) as a:
        names={}
        for f in a.namelist():
            m=re.search(r'(?:^|/)(20230928_[0-9]{6})\.mat$',f,re.I)
            if not m: continue
            h=m[1][-6:]
            if '095229'<=h<='100156' or '100911'<=h<='130207':
                assert m[1] not in names
                names[m[1]]=f
    return dict(sorted(names.items()))

def mat(a,f,keys):
    with io.BytesIO(a.read(f)) as s:
        d=loadmat(s,variable_names=keys,squeeze_me=True)
    return [np.asarray(d[k],float).ravel() for k in keys]

def lab():
    check(LAB)
    names=cohort()
    assert names
    rows=[]
    with zipfile.ZipFile(LAB) as a:
        for name,f in names.items():
            x=mat(a,f,['Hotwire1'])[0][:120000]
            assert len(x)==120000 and np.isfinite(x).all()
            rows.append(x)
    idx,sign=order('lab',len(rows))
    x=np.stack(rows)[idx]
    x[sign<0,60000:]=x[sign<0,-1:59999:-1]
    write('lab',x,md5=MD5[LAB])

if __name__=='__main__':
    P.mkdir(exist_ok=True)
    {'field':field,'lab':lab}[sys.argv[1]]()
