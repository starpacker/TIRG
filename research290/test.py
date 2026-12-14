from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research289/source.py').read_text().split('Y=np.vstack')[0])
t,u,v,z,a=np.load(root/'research289/source.npy').T
r=t+u+v
def triad(X):
 m=inv(X)
 H=ft(m**3/6)
 G=q*X
 M=X-h*G
 D=inv(1j*ks*M[:,None])
 F=ft((D**2).sum(1))
 F[:,0,0,0]+=2*h*((q-1)*n).sum()
 L=G+q*M+.123*M
 S=inv(M)
 U=avg((D*inv(B*ft(S*S+.246)[:,None])).sum(1))
 A=avg(inv(F)*inv(L))+U+J*avg(S)
 R=-h*H
 W=inv(R)
 E=inv(1j*ks*R[:,None])
 P=ft(2*(D*E).sum(1))
 L1=H+(q+.123)*R+ft(S**3/6)
 Z=avg(inv(F)*inv(L1)+inv(P)*inv(L))
 Z+=avg((E*inv(B*ft(S*S+.246)[:,None])+D*inv(B*ft(2*S*W)[:,None])).sum(1))+J*avg(W)
 return np.stack([A,Z],1)
A,Z=np.vstack([triad(x) for x in np.split(X,32)]).T
np.save(root/'research290/test.npy',[A,Z])
for pred in [A,A+Z]:
 d=(r-pred)*1e-5
 print(np.mean(d*d)**.5,np.mean(d**4)**.25,np.max(abs(d)),np.linalg.norm(d)/np.linalg.norm(r*1e-5))
