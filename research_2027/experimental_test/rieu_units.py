"""Raw optical unit audit. Does not import or run the hypothesis tests."""
from pathlib import Path
import argparse, json
from nptdms import TdmsFile
import io,hashlib,struct,urllib.request,zipfile,zlib,time
import numpy as np

URL='https://zenodo.org/api/records/20088460/files/data%20(2).zip/content'
SIZE=34248442053
CACHE=Path('raw_units')
DATA=Path('TIRG/research_2027/experimental_test/data')
NAMES=[f'DeltaMotAB_Motor{i}' for i in range(1,5)]
RAW='data/Data/main_motors/raw/'
PHI='data/Data/main_motors/phi_unwrapped/'
def sha(raw):
    return hashlib.sha256(raw).hexdigest()
def read_central(blob):
    n=blob.count(b'PK\x01\x02')
    footer=struct.pack('<4s4H2LH',b'PK\x05\x06',0,0,n,n,len(blob),0,0)
    with zipfile.ZipFile(io.BytesIO(blob + footer)) as archive:
        return {e.filename:e for e in archive.infolist()}

def data_range(start,n):
    end=start+n-1
    req=urllib.request.Request(URL,headers={'Range':f'bytes={start}-{end}'})
    for trial in range(5):
        try:
            with urllib.request.urlopen(req,timeout=120) as r:
                if r.status!=206 or r.headers['Content-Range']!=f'bytes {start}-{end}/{SIZE}':
                    raise ValueError(str((r.status,r.headers['Content-Range'])))
                raw=r.read()
                assert len(raw)==n
                return raw
        except Exception:
            if trial==4:raise
            time.sleep(2**trial)

def get(entry,n):
    path=CACHE/(entry.filename.replace('/','_')+str(n))
    if not path.is_file():
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(data_range(entry.header_offset,n))
    data=path.read_bytes()
    assert data[:4]==b'PK\x03\x04' and struct.unpack_from('<H',data,8)[0]==8
    l,e=struct.unpack_from('<HH',data,26)
    assert data[30:30+l].decode()==entry.filename
    d=zlib.decompressobj(-15)
    raw=d.decompress(data[30+l+e:30+l+e+entry.compress_size])
    if entry.compress_size<1024:
        assert d.eof
    if d.eof:
        assert len(raw)==entry.file_size and zlib.crc32(raw)==entry.CRC
    return raw

REV='282fe4056109546413a07ad8cc6256d8ed3a0ef3'
FILES={
    'analysis_kimograph_dynamics':'5230c816b7274e61e98b2a4676d3d07007e190631c36d1c5ae05eacc43ca6880',
    'analysis_motor_segment_transitions':'14080e35f1aa342f6896eecd99ec677acbe8da0f51db7998a6ea3084e1eae02a',
    'preprocessing_and_angle_extraction':'9ee6f6a4a21cb3088fa7b59dde32f6864eabca411cdaa17b4e68178f408dc401'}
N=2_000_000
STEP=4e-6
CD_SHA='be0e22eca8320052d39e997f2d982eb3b7b71a116641c542c23fdd82f26cf7d4'

def verify_source():
    # Check identity only. Never execute downloaded source.
    for module,expected in FILES.items():
        path=CACHE/(module+'.py')
        if not path.is_file():
            url=f'https://raw.githubusercontent.com/Mriv31/gold-nanorod-polarization-analysis/{REV}/src/{module}.py'
            with urllib.request.urlopen(url, timeout=60) as response:
                path.write_bytes(response.read())
        if sha(path.read_bytes())!=expected:
            raise ValueError('source hash changed: '+module)

def read_phi(entries,name):
    path=DATA/(name+'.npy30')
    if name=='Stuck_Rod' and (DATA/'Stuck_Rod.npy').exists(): path=DATA/'Stuck_Rod.npy'
    stuck=(name=='Stuck_Rod')
    if path.is_file():
        with path.open('rb') as handle:
            p=handle.read((104 if stuck else 32)*2**20)
    else:
        p=get(entries[PHI+name+'.npy'],(104 if stuck else 32)*2**20)
    stream=io.BytesIO(p)
    assert np.lib.format.read_magic(stream)==(1,0)
    shape,order,dtype=np.lib.format.read_array_header_1_0(stream)
    assert dtype==np.dtype('<f8') and not order
    begin=stream.tell()
    if stuck:
        assert shape[0]==2 and shape[1]>=N
        end=begin+(shape[1]+N)*8
        times=np.frombuffer(p,dtype=dtype,offset=begin,count=N)
        y=np.frombuffer(p,dtype=dtype,offset=begin+shape[1]*8,count=N)
    else:
        assert shape[1]==2 and shape[0]>=N
        end=begin+N*16
        times,y=np.frombuffer(p,dtype=dtype,offset=begin,count=2*N).reshape(-1,2).T
    assert np.isfinite(y).all() and np.allclose(np.diff(times),STEP,rtol=1e-6,atol=1e-12)
    lag=int(round(times[0]/STEP))
    assert abs(times[0]-lag*STEP)<1e-12
    dif=np.abs(np.diff(y))
    return y.copy(),dict(shape=shape,phi_sha256=sha(p[:end]),phi_bytes=end,
        lag_samples=lag,max_stored_step=float(dif.max()),
        steps_above_pi_over_two=int(np.sum(dif>np.pi/2)))

def channels(raw,n):
    t=TdmsFile.read(io.BytesIO(raw))
    ch=[v for g in t.groups() for v in g.channels()]
    assert len(ch)==4 and min(len(u) for u in ch)>=n
    assert all(v.name.endswith('ai'+str(i)) for i,v in enumerate(ch))
    return np.stack([u.data[:n] for u in ch])

def optics():
    # T_Icor_Matrix coefficients in M. Rieu's public preprocessing code.
    alpha,beta=.455,.009
    m=np.zeros((4,4))
    m[0,0],m[1,1]=.152,.148
    for j,c in enumerate((.741,.757)):
        m[2+j,:2]=c*alpha*beta*np.array([-1,1])
        m[2+j,2+j]=c*alpha**2
        m[2+j,3-j]=c*beta**2
    return np.linalg.inv(m)/8

def fourkas(ch,cal,pre):
    # ai0,ai1,ai2,ai3 = 90,45,135,0 degrees, respectively.
    order=[3,0,1,2]
    if pre:
        v=optics()@((ch*cal[:,None])[order])
    else:
        # Reproduce the paper companion script's example order.
        assert cal[-1]==1.
        v=(optics()@ch[order])*cal[order,None]
    phi=.5*np.arctan2(v[2]-v[3],v[0]-v[1])
    return np.unwrap(phi,period=np.pi)

def metrics(phi,y):
    def rms(a):
        return float(np.sqrt(np.mean(a*a)))
    def wrap(a):
        return (a+np.pi/2)%np.pi-np.pi/2
    return dict(
        angular_span_ratio=float(np.ptp(y)/np.ptp(phi)),
        increment_rms_ratio=rms(np.diff(y))/rms(np.diff(phi)),
        increment_correlation=float(np.corrcoef(np.diff(phi),np.diff(y))[0,1]),
        degree_hypothesis_axial_rmse_rad=rms(wrap(np.deg2rad(y)-phi)),
        radian_hypothesis_axial_rmse_rad=rms(wrap(y-phi)),
        rms_angle_error_deg=rms(np.rad2deg(phi)-y))

def interpolate(reference,target):
    # Diagnostic only. Even-index reference samples fit one scalar calibration.
    # Odd-index target samples are never used to fit. No extrapolation.
    v,y=reference
    x,z=target
    j=np.argsort(v[::2])*2
    keep=(x[1::2]>v[j[0]])&(x[1::2]<v[j[-1]])
    e=np.abs(z[1::2][keep]-np.interp(x[1::2][keep],v[j],y[j]))
    return dict(covered=int(len(e)),total=int(len(x)//2),median=float(np.median(e)),
                q99=float(np.quantile(e,.99)),max=float(e.max()))

def motor(entries,name):
    p=get(entries[RAW+name+'.tdms'],16*2**20)
    c=get(entries[RAW+name+'_cor.npy'],1024)
    cal=np.load(io.BytesIO(c),allow_pickle=False)
    y,meta=read_phi(entries,name)
    lag=meta['lag_samples']
    # Ignore the final partial TDMS segment.
    j=0
    while p[j:j+4]==b'TDSm' and j+28<=len(p):
        end=j+28+struct.unpack_from('<Q',p,j+12)[0]
        if end>len(p):break
        j=end
    ch=channels(p[:j],lag+N)[:,lag:]
    v=fourkas(ch,cal,True)
    post=fourkas(ch,cal,False)
    meta.update(raw_offset=entries[RAW+name+'.tdms'].header_offset,complete_tdms_bytes=j,
        tdms_sha256=sha(p[:j]),cal_sha256=sha(c),cal=cal.tolist(),
        calibration_before_matrix=metrics(v,y),calibration_after_matrix=metrics(post,y),
        before_holdout=interpolate((v,y),(v,y)),after_holdout=interpolate((post,y),(post,y)))
    return meta,(v,y)

def screen_fixed(entries,y):
    # The archive has no Stuck_Rod.tdms. Only screen six fixed-rod prefixes.
    # nptdms can ignore incomplete suffixes, only the first 20,002 points used.
    result=[]
    for i in range(1,7):
        path=f'data/Data/fixed_rods/{i}'
        p=get(entries[path+'.tdms'],2**18)
        c=get(entries[path+'_cor.npy'],1024)
        ch=channels(p,20002)
        v=fourkas(ch,np.load(io.BytesIO(c),allow_pickle=False),True)
        vals=[float(np.corrcoef(v[k:k+20000],y[:20000])[0,1]) for k in range(3)]
        result.append(dict(id=i,raw_sha256=sha(p),cal_sha256=sha(c),corr_lags_0_1_2=vals))
    return result

def main():
    global DATA,CACHE
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',type=Path,default=Path('data') if Path('data').is_dir() else DATA)
    ap.add_argument('--cache',type=Path,default=CACHE)
    ap.add_argument('--screen-fixed',action='store_true')
    ap.add_argument('--verify-source',action='store_true')
    args=ap.parse_args()
    DATA=args.data
    CACHE=args.cache
    CACHE.mkdir(exist_ok=True,parents=True)
    if args.verify_source:
        verify_source()
    path=DATA/'central.dir'
    cd=path.read_bytes() if path.is_file() else data_range(34248403666,38289)
    assert sha(cd)==CD_SHA
    entries=read_central(cd)
    result=dict(n=N,step_seconds=STEP,source_revision=REV,central_sha256=sha(cd))
    data={}
    for name in NAMES:
        result[name],data[name]=motor(entries,name)
    result['cross_1_to_3']=interpolate(data[NAMES[0]],data[NAMES[2]])
    result['cross_3_to_1']=interpolate(data[NAMES[2]],data[NAMES[0]])
    y,result['Stuck_Rod']=read_phi(entries,'Stuck_Rod')
    if args.screen_fixed:
        result['screen_fixed']=screen_fixed(entries,y)
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':
    main()
