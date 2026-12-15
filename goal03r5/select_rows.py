from filtering import *
m=2.670105867352688
F=kron([basis(x) for x in m+np.array([9,45,18,18])])
R=calc(m,True).reshape(2,-1).T
Z=calc(m,False).reshape(2,-1).T
B=(F-F[::-1])/2
for n in (2,3,4):
 ids=np.flatnonzero(((time>0)&(time<4)).sum(0)==n)
 A=B[ids]@R;D=B[ids]@(R-Z)
 ii,jj=np.unravel_index(abs(np.outer(A[:,0],A[:,1])-np.outer(A[:,1],A[:,0])).argmax(),(len(A),)*2)
 for i in (ii,jj,abs(D[:,0]).argmax()):print(n,time[:,ids[i]],A[i],D[i])
