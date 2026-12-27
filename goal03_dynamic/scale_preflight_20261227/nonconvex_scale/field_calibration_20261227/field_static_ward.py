"""Static stationary generator identities for physical conjugate-field calibration.
No arrow information. Use for independent static checks after a candidate is frozen.
"""
from field_strang_validation import *
NAMES=['mean_z','z2','S1','z3','z4','gradient_energy','cubic_mean',
       'z_gradient_energy','z_cubic_mean','shell_active_cross','shell_cubic_cross',
       'field4','field2','zero_drift','zero_quadratic_generator_half','shell_quadratic_generator_half']
def obs(C,X):
    M=C.model;k=M.K;i0=M.i0;shell=k==9;Y,KY=M.field(np.stack([X,X*k]))
    sq,ab,cube=M.modes(np.stack([Y*Y,Y*KY,Y**3]))
    b=ab-.5*k*sq;z=X[:,i0].real
    S1=np.mean(abs(X[:,shell])**2,axis=1)
    G=np.sum(k*abs(X)**2,axis=1);c3=cube[:,i0].real
    b1=np.mean((X[:,shell].conj()*b[:,shell]).real,axis=1)
    c31=np.mean((X[:,shell].conj()*cube[:,shell]).real,axis=1)
    f2=np.mean(Y*Y,axis=(-1,-2,-3));f4=np.mean(Y**4,axis=(-1,-2,-3))
    D0=-C.r*z-M.u*c3/6+M.g*G+C.H
    W0=1+z*D0
    W1=1-(9+C.r)*S1-M.u*c31/6+M.g*b1
    return np.column_stack([z,z*z,S1,z**3,z**4,G,c3,z*G,z*c3,b1,c31,f4,f2,D0,W0,W1])
def audit():
    rng=np.random.default_rng(202612270799);rows=[]
    for R,r,H in [(3,1.8,-2.27),(4,-.17,-4.09),(5,-1.58,-7.77)]:
       C=FieldStrang(R,r,H,.004);M=C.model;X=C.initial(rng,3);o=obs(C,X)
       # Direct untamed physical drift from independently assembled passive and active terms.
       B=(-C.q*X+C.D(X)+C.active(X))
       i=M.i0;s=M.K==9;d0=B[:,i].real
       direct=np.column_stack([d0,1+X[:,i].real*d0,1+np.mean((X[:,s].conj()*B[:,s]).real,axis=1)])
       err=np.max(abs(o[:,-3:]-direct));assert err<1e-10
       parseval=np.max(abs(o[:,12]-np.sum(abs(X)**2,axis=1)));assert parseval<1e-10
       rows.append(dict(R=R,max_generator_difference=float(err),parseval_difference=float(parseval)))
    out=dict(scope='static exact algebra check, not stationary data or arrow acquisition',seed=202612270799,rows=rows)
    (here/'field_static_ward_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':audit()
