"""Exact conditional Fisher and two KL-loss terms for correlated OU fields.
Pure algebra on covariance matrices. No time stepping or physical input.
"""
import sympy as s
checked=0
for V in (1,8,343):
    D=s.Rational(1,V)
    for g in (0,1,5):
        L=s.Matrix([[2,g,0,1],[0,1,g,0],[0,0,3,1],[0,0,0,1]])
        C=L*L.T
        score=-C.inv()
        norm=lambda A: s.trace(A*C*A.T)
        ip=lambda A,B: s.trace(A*C*B.T)
        for amp in (0,1,-3):
            J=amp*s.Matrix([[0,2,4,-1],[-2,0,2,1],[-4,-2,0,1],[1,-1,-1,0]])
            drift=(D*s.eye(4)-J)*score
            v=drift-D*score
            assert drift*C+C*drift.T==-2*D*s.eye(4)
            for n in (1,2,3):
                obs=s.eye(4)[n:,:]
                M=C*obs.T*(obs*C*obs.T).inv()*obs
                P=s.eye(4)-M
                bx,by=drift[:n,:],drift[n:,:]
                sx,sy=score[:n,:],score[n:,:]
                R=ip(bx,sx)
                Fx,Fc=norm(sx),norm(sy*P)
                assert R==-s.trace(bx[:,:n])
                assert ip(by*M,sy*M)==D*norm(sy*M)
                assert ip(by*P,sy*P)==D*(Fx+Fc)-R
                xx,xy,yy=V*norm(v),V*norm(obs*v),V*norm(obs*v*M)
                assert xx>=xy>=yy>=0
                assert xx-xy==V*norm(bx)-2*R+D*Fx
                assert xy-yy==V*norm(by*P)+2*R-2*D*Fx-D*Fc
                checked+=1
print("PASS:",checked,"correlated Gaussian checks of conditional Fisher and both raw KL losses")
