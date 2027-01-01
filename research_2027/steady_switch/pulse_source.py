"""15. Anonymous bit readout. Separate optional current scalar per trial."""
from seal import D,P,LAB,order,write,check,mat,digest
import numpy as np
import pandas as pd
import zipfile,sys,re
S1=D/'S1.zip'
S1TAB=D/'S1.xlsx'

def cohort(kind):
    if kind in ['middle','early']:
        archive=S1 if kind=='early' else D/'S2.zip'
        assert digest(archive,'md5')==('d35b5073e7f9706c18b7e8ca870df6f2' if kind=='early' else 'fcd263d853298e3c6562c6e8a3bbb874')
        with zipfile.ZipFile(archive) as z:
            entries=[(m[1],f) for f in z.namelist() if (m:=re.search(r'(?:^|/)(\d{8}_\d{6})\.mat$',f,re.I))]
            names=dict(entries)
            assert len(names)==len(entries)>0
            return archive,dict(sorted(names.items()))
    if kind=='remaining':
        from seal import cohort as smooth
        _,used=cohort('pulse')
        known=set(used)|set(smooth())
        with zipfile.ZipFile(LAB) as z:
            out={f[:-4]:f for f in z.namelist() if re.fullmatch(r'\d{8}_\d{6}\.mat',f)
                and f[:-4] not in known and not '20230927_093855'<=f[:-4]<='20230927_111858'}
        assert len(out)==76
        return LAB,dict(sorted(out.items()))
    assert kind=='pulse'
    from seal import TAB
    check(LAB)
    check(TAB)
    q=pd.read_excel(TAB,usecols=['Date','Inverter'])
    q['stamp']=q.Date.astype(str).str.extract(r'(\d{8}_\d{6})')
    t=q[q.stamp.between('20230927_152547','20230928_093941')]
    stamps=sorted(x for _,g in t.groupby('Inverter') if len(g)==8 for x in g.stamp)
    assert len(stamps)==32
    return LAB,{s:s+'.mat' for s in stamps}

def prepare(kind):
    src,names=cohort(kind)
    rows=[]
    current=[]
    with zipfile.ZipFile(src) as z:
        for f in names.values():
            x,i=mat(z,f,['RPM','Current'])
            assert len(x)>=120000 and np.isfinite(x[:120000]).all()
            rows.append(x[:120000]<2.5)
            current.append(i[:120000].mean())
    idx,sign=order(kind,len(rows))
    b=np.stack(rows)[idx]
    b[sign<0]=b[sign<0,::-1]
    aux=np.asarray(current)[idx]
    assert np.isfinite(aux).all()
    write(kind,np.packbits(b,axis=1))
    np.save(P/kind/'amps.npy',aux)
    import json
    from seal import dump
    k=kind+'_commit.json'
    q=json.load(open(k))
    q['sha256_amps']=digest(P/kind/'amps.npy')
    dump(k,q)
if __name__=='__main__':prepare(sys.argv[1])
