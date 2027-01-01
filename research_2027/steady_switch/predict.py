"""Anonymous signal-only functions. No imports from acquisition or scoring."""
import sys
import csv
import numpy as np

def field_bit(x,edges):
    n=len(x)
    flips=np.count_nonzero(x[1:]!=x[:-1])
    r=1200*flips/edges/(n-1)
    k=max(1,round(.135*1200/r)) if r>=10 else 1
    # Check shift-orbit identity and Fourier magnitudes for both cameras
    w=np.bincount(4*x+2*np.roll(x,-k)+np.roll(x,-2*k),minlength=8)
    assert w[1]==w[4] and w[3]==w[6]
    assert np.max(abs(abs(np.fft.rfft(x))-abs(np.fft.rfft(x[::-1]))))<1e-8
    words=8*x[:-3*k]+4*x[k:-2*k]+2*x[2*k:-k]+x[3*k:]
    d=np.count_nonzero(words==13)-np.count_nonzero(words==11)
    return [flips,k,d if r>=10 else 0]

def field(row):
    main,mirror=np.unpackbits(row,axis=1)
    return dict(zip(('C','k','D','C0','k0','D0'),field_bit(main,4)+field_bit(mirror,2)))

I=np.arange(15,451)
J=np.r_[np.arange(-15,-4),np.arange(5,16)]
def spectrum(rows):
    w=rows.reshape(2,6,10000)
    X=np.fft.rfft(np.hanning(10000)*(w-w.mean(axis=2,keepdims=True)))
    s=(np.abs(X)**2).mean(axis=(0,1))
    floor=np.median(s[I[:,None]+J],axis=1)+1e-12*s.max()
    L=np.divide(s[I],floor,out=np.zeros(len(I)),where=floor>0)
    x=X[:,:,I]
    y=X[:,:,2*I]
    u=(x*x*y.conj()).sum(axis=1)
    v=np.sqrt((abs(x)**4).sum(axis=1)*(abs(y)**2).sum(axis=1))
    z=np.divide(u,v,out=np.zeros_like(u),where=v>0)
    b=abs(z).min(axis=0)
    A=L*(1+2*b*b)
    h=int(A.argmax())
    d=int(np.sign(z[0,h].imag*z[1,h].imag))
    p=int(L.argmax())
    return dict(top=int(I[s[I].argmax()]),line=int(I[p]),L=float(L[p]),
                tri=int(I[h]),A=float(A[h]),arrow=d,
                b=float(b[h]),im1=float(z[0,h].imag),im2=float(z[1,h].imag))

def increments(x):
    out=[]
    for k in [1,4,16,64,256]:
        v=x[k:]-x[:-k]
        sd=v.std()
        out.append(float(np.mean(((v-v.mean())/sd)**3)) if sd else 0.)
    return np.array(out)

def electric(row):
    v,i=row.mean(axis=1)
    return dict(on=int(abs(v)>.5),VI=format(abs(v*i),'.13g'))

def comb(y):
    w=y.reshape(12,10000)
    S=(abs(np.fft.rfft((w-w.mean(1,keepdims=True))*np.hanning(10000)))**2).mean(0)
    grid=I[:,None]*np.arange(1,9)
    rad=np.maximum(1,(3*grid+999)//1000)
    top=S[grid]
    for j in range(1,int(rad.max())+1):
        top=np.maximum(top,np.where(rad>=j,np.maximum(S[grid-j],S[grid+j]),0))
    adj=np.stack([S[grid+sign*(rad+j)] for sign in [1,-1] for j in range(2,13)])
    back=np.median(adj,axis=0)+1e-12*S.max()
    ratios=np.divide(top,back,out=np.zeros_like(top),where=back>0)
    logs=np.minimum(5,np.log(np.maximum(1,ratios)))
    scores=logs.sum(1)+logs[:,0]
    h=int(scores.argmax())
    return dict(harm=int(I[h]),harm_count=int((ratios[h]>=10).sum()),harm_score=format(scores[h],'.13g'))

def lab(row):
    x=row.reshape(2,-1)
    y=(x>np.median(x,axis=1,keepdims=True)).astype(float)
    out=dict(inc=int(np.sign(increments(x[0])@increments(x[1]))))
    out.update(comb(y))
    for prefix,signals in [('bit',y),('raw',x)]:
        for k,v in spectrum(signals).items():
            out[prefix+'_'+k]=v if isinstance(v,int) else format(v,'.13g')
    return out

def predict(kind):
    a=np.load('input.npy',allow_pickle=False,mmap_mode='r')
    fn={'t4':lab,'t8':lab,'sound':lab,'pitot':lab,'electric':electric,'field':field}[kind]
    with open('pred.csv','w',newline='') as f:
        for i,row in enumerate(a):
            result={'id':i,**fn(row)}
            if not i:
                w=csv.DictWriter(f,fieldnames=list(result),lineterminator='\n')
                w.writeheader()
            w.writerow(result)

if __name__=='__main__':
    predict(sys.argv[1])
