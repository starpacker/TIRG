from pathlib import Path
s=Path(__file__).resolve().parents[1]/'research227/static.py'
code=s.read_text().split(' norm=cp.sqrt')[0]
exec(code+''' q=fft(f)[:,1,:3,0]
 w=fft(x*f*f)[:,1,:3,0]
 u=X[:,1,:3,0].conj()
 A=avg(f*a)
 T=(u*q).real*A[:,None]
 V=(u*w).real
 return cp.asnumpy(cp.concatenate((T,V,T/2+V/4),axis=1))''')
x=np.load(here.parent/'research051/dev.npy')
a=np.concatenate([calc(cp.asarray(y)) for y in np.array_split(x,4)])
print(a.mean(0),a.std(0))
