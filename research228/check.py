from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research087/check.py').read_text())
v=iv.sqrt(R(2))
A=iv.matrix([[t/2,(1+2*b)/2/v],[(1+2*b)/2/v,(t+b)/2]])
N=iv.matrix([[1,(1+b)/v],[(1+b)/v,1+b/2]])
L=iv.matrix([[0,(36+108*b)/v],[0,-36/v]])
F=iv.matrix([9*(1+9*b*b),9*(-1+6*b)/v])
j=H*iv.matrix([(t+(1+2*b)/2)/2,(1+4*b)/4])
w=L.T*j+(H*N+A*A)*F
res=-((36+108*b)/v)*2*(t*w[1]-(1+2*b)/v*w[0])/det/2
print(j,w,res)
assert R('18.49')<res<R('18.50')
times=[48,52,56,60,64]
weights=[sum(i-j-int(k<i)+int(k<j) for k in range(64)) for i,j in zip(times,times[::-1])]
print(weights)
assert weights==[63*(2*i-112) for i in times]
