"""Independent arithmetic audit of frozen Nord predictions, offline only.
Run from workspace root with python -B motor_audit.py. Optional first argument
is the experimental_test directory. Optional second argument is the published
Fig. 1 JPEG, used only for a descriptive post-hoc overlay. The archive reader
is the sole analysis dependency reused from the original run.
"""
from fractions import Fraction
from pathlib import Path
from itertools import product
import hashlib
import json
import math
import sys
import numpy as np

from motor_reader import load_motor

DEFAULT = Path(__file__).resolve().parent
if (DEFAULT/'TIRG').is_dir():
    DEFAULT = DEFAULT/'TIRG'/'research_2027'/'experimental_test'
FAMILY = (2*(1+200+200) + 3*2) * 2_000_001**2 * 200 * 2
CUTOFF = math.log(FAMILY*100)
LIMIT = Fraction(1,500)
LOGS = [math.log(3/5), math.log(8/5), math.log(1/10)]


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


def label(x, y):
    # Determine sectors by two signed cross products, no arctan or modulus.
    origin = [min(10**6, max(-10**6, int(np.rint(v.mean(dtype=np.longdouble)*100))))
              for v in (x,y)]
    dx = x - origin[0]/100
    dy = y - origin[1]/100
    inside = np.zeros(len(dx), dtype=bool)
    for angle in (0,14,28,42):
        start, stop = angle*math.tau/100, (angle+10)*math.tau/100
        lo = math.cos(start)*dy - math.sin(start)*dx
        hi = math.cos(stop)*dy - math.sin(stop)*dx
        inside |= (lo >= 0) & (hi < 0)
    inside |= (dx==0)&(dy==0)
    return origin, inside


def pair(z, n, h, p):
    m = n-h
    mask = (1<<m)-1
    first, last = z & mask, z>>h
    both = (first & last).bit_count()
    right, left = last.bit_count()-both, first.bit_count()-both
    counts = [m-left-right-both, right, left, both]
    crossing = Fraction(left+right, 2*m)
    r = 1 - crossing/(p*(1-p))
    # TV explicitly against all four *directed*, unwrapped-window entries.
    fitted = [1-p-crossing,crossing,crossing,p-crossing]
    tv = sum(abs(Fraction(obs,m)-fit) for obs,fit in zip(counts,fitted))/2
    return r, tv, counts


def count(z, n, h, sep):
    # Little endian bit positions are chronological. A bit can participate
    # only if the complete triplet / quadruplet lies inside the same window.
    c = z>>h
    c &= c>>sep
    end = z>>(2*h+sep)
    c &= (1<<(n-2*h-sep))-1
    return [(c&z&end).bit_count(), (c&(z^end)).bit_count(),
            (c&~(z|end)).bit_count()]


def at_lag(z, n, h, p):
    r, t, first = pair(z,n,h,p)
    s, u, second = pair(z,n,2*h,p)
    if not 0<r<1 or not r*r<=s<r or max(t,u)>LIMIT:
        return None
    T = count(z,n,h,0)
    B = count(z,n,h,1)
    tl = math.fsum(a*b for a,b in zip(T,LOGS))/h
    bl = math.fsum(a*b for a,b in zip(B,LOGS))/(h+1)
    return dict(k=h, r1=float(r), r2=float(s), p=float(p), tv=float(max(t,u)),
                a=float((r-s)/(1-r)), b=float((s-r*r)/(1-2*r+s)),
                T_counts=T, B_counts=B, T=tl, B=bl, L=min(tl,bl),
                pairs=(first,second), tvs=[float(t),float(u)])


def scan(x,y):
    origin, bits = label(x,y)
    high = int(bits.sum())
    n = len(bits)
    rows = []
    if 0<high<n:
        z = int.from_bytes(np.packbits(bits,bitorder="little"), "little")
        p = Fraction(high,n)
        for h in range(1,201):
            r = at_lag(z,n,h,p)
            if r is not None:
                rows.append(r)
    best = max(rows,key=lambda r:r['L'],default=None)
    passing = [r['k'] for r in rows if r['L']>=CUTOFF]
    return dict(n=n, center_hundredths=origin, high=high, eligible=len(rows),
                passed=bool(passing), passing=passing, best=best)


def uncompressed_check(x, y, report):
    # Third implementation for the strongest window: explicitly enumerate
    # the chronological words with scalar atan2 and count them, no bit masks.
    from collections import Counter
    t = [(math.atan2(yy-.03, xx+.32)/math.tau) % 1 for xx,yy in zip(x,y)]
    b = [int(any(a/100<=u<(a+10)/100 for a in (0,14,28,42))) for u in t]
    words = {}
    for name,offsets in [('T',(0,63,126)),('B',(0,63,64,127))]:
        c = Counter(zip(*(b[i:] for i in offsets)))
        tab = {''.join(map(str,w)): c[w] for w in product([0,1],repeat=len(offsets))}
        counts = [0]*3
        for w,v in c.items():
            if all(w[1:-1]):
                counts[2-w[0]-w[-1]] += v
        check(counts == report['best'][name+'_counts'], (name,counts))
        print(name, 'chronological words', tab)
        words[name]=tab
    t = words['T']
    denom = sum(v for key,v in t.items() if key[1]=='1')
    left = t['010']+t['011']
    right = t['010']+t['110']
    f = (left+right)/(2*denom)
    print('n_center_bright / dark_left / dark_right / P_both / f / f^2 / P_both-f^2',
          denom,left,right,t['010']/denom,f,f**2,t['010']/denom-f**2)
    print('family tail bound',FAMILY*math.exp(-report['best']['L']))


def compare(row, reference):
    for key in ('n','center_hundredths','high','eligible','passed','passing'):
        check(row[key]==reference[key],(key,row[key],reference[key]))
    for key,v in reference['best'].items():
        found = row['best'][key]
        check(math.isclose(found,v,abs_tol=1e-10,rel_tol=1e-12) if isinstance(v,float)
              else found==v,(key,v,found))


def diagnostics(x,y):
    # Descriptive post-hoc diagnostics only, no change to any frozen labels.
    for j in range(len(x)//100000):
        a,b = x[j*100000:(j+1)*100000], y[j*100000:(j+1)*100000]
        zz = (a-a.mean())+1j*(b-b.mean())
        turns = np.angle(zz[1:]*zz[:-1].conjugate()).sum()/math.tau
        print('D',j*10, 'xy center %.4f %.4f'% (a.mean(),b.mean()),
              'net turns %.3f'%turns,'median radius %.4f'%np.median(abs(zz)))


def figure_check(records, image):
    # Approximate digitization of Fig. 1h only, retrospective, not a test.
    from PIL import Image
    print("Figure 1 sha256",hashlib.sha256(image.read_bytes()).hexdigest())
    a = np.asarray(Image.open(image).convert('RGB')).astype(float)
    check(a.shape==(998,747,3),'use original PMC article JPEG')
    region = a[796:966,75:263]
    mask = (np.ptp(region,axis=2)>=45) & (np.min(region,axis=2)<185)
    points = np.nanmedian(np.where(mask,(952-np.arange(796,966))[:,None]/25.7,np.nan),axis=0)
    times = np.arange(len(points))/1.007
    for key,(x,y,fps) in records.items():
        phi = np.unwrap(np.angle((x-x[300000:1800000].mean())+
                                 1j*(y-y[300000:1800000].mean())))/math.tau
        errors = []
        for offset in np.arange(0,min(100,len(x)/fps-max(times))-1,0.1):
            idx = np.rint((times+offset)*fps).astype(int)
            turns = phi[idx+int(fps)]-phi[idx]
            rmse = np.sqrt(np.nanmean((points-turns)**2))
            corr = np.corrcoef(points[5:-5],turns[5:-5])[0,1]
            errors.append((float(rmse),float(offset),float(corr)))
        print("Fig1h",key,"best RMS Hz, time offset s, trimmed correlation", min(errors))


def run(base, figure=None):
    expected = json.loads((base/'out/nord.json').read_text())
    fn = base/'data/file2000res.npy.7z'
    sha = hashlib.sha256(fn.read_bytes()).hexdigest()
    check(sha == expected['sha256'], 'SHA-256 mismatch')
    check(FAMILY==expected['M'] and abs(CUTOFF-expected['cut'])<1e-12,'family')
    print('sha256',sha,'family',FAMILY,'cut',CUTOFF)
    records = load_motor(fn)
    check({r['id'] for r in expected['records']}=={20,29},'record coverage')
    if figure is not None:
        figure_check(records,figure)
    for prior in expected['records']:
        key = prior['id']
        x,y,hz = records[key]
        check(hz==10000 and np.isfinite(x).all() and np.isfinite(y).all(),'input')
        full = scan(x,y)
        compare(full,prior['full'])
        print('record',key,'full',full)
        local = []
        for length in (10000,100000):
            nwin = min(200,len(x)//length)
            top = -math.inf
            for start in range(0,nwin*length,length):
                a,b = x[start:start+length], y[start:start+length]
                row = scan(a,b)
                if row['best']:
                    top = max(top,row['best']['L'])
                if row['passed']:
                    local.append([length,start,row['best']['k'],row['best']['L']])
                    print('hit',key,'offset',start, 'origin',row['center_hundredths'],
                          'k',row['best']['k'],'T',row['best']['T'],'B',row['best']['B'],
                          'n-passing',len(row['passing']))
                if key==20 and start==3300000 and length==100000:
                    compare(row,prior['example'])
                    print('detailed',row)
                    uncompressed_check(a,b,row)
            print('scan',key,length,'windows',nwin,'peak',top)
        check(len(local)==prior['n_local']==len(prior['hits']),'local count')
        for obs,ref in zip(local,prior['hits']):
            check(obs[:3]==ref[:3] and abs(obs[3]-ref[3])<1e-10,(obs,ref))
        diagnostics(x,y)
    print('PASS: archive, multiplicity, both full records, local hits, best word counts')


if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT,
        Path(sys.argv[2]) if len(sys.argv)>2 else None)
