"""Synthetic exact weighted hidden filter negative-completion spectral bound."""
import numpy as np,json
from pathlib import Path
def complement(v):
    _,_,vh=np.linalg.svd(v[None],full_matrices=True);return vh[1:].T
def audit():
    P=np.array([[.37,.52,.11],[.11,.37,.52],[.52,.11,.37]])
    Q=P.T;E=np.array([[.7,.2,.1],[.15,.7,.15],[.15,.1,.75]])
    F=P.T;R=Q.T;S=(F+R)/2;A=(F-R)/2
    nodes=[(np.ones(3)/3,np.zeros(3),0.,1.)];rows=[];worst=0.
    for k in range(7):
        new=[];bound=net=naive=0.;maxsig=0.;bad=0
        for a,b,s,prob in nodes:
            ap=(S+s*A)@a+A@b;src=(1-s*s)*A@a;T=S-s*A;bp=src+T@b
            Ui=complement(np.sqrt(a));Uo=complement(np.sqrt(ap))
            L=Uo.T@(T*np.sqrt(a)[None,:]/np.sqrt(ap)[:,None])@Ui
            x=Ui.T@(b/np.sqrt(a));y=Uo.T@(src/np.sqrt(ap));sig=np.linalg.svd(L,compute_uv=False)[0]
            maxsig=max(maxsig,sig)
            val=np.linalg.norm(y+L@x)**2-np.linalg.norm(x)**2
            if sig<1:
                reg=np.eye(len(x))-L.T@L;u=np.linalg.solve(reg,L.T@y);bd=y@y+(L.T@y)@u
                oracle=np.linalg.norm(y+L@u)**2-np.linalg.norm(u)**2
                assert abs(oracle-bd)<1e-11
            else:
                bad+=1;alpha=max(0,sig*sig-1)+.01;reg=(1+alpha)*np.eye(len(x))-L.T@L;bd=alpha*(1-s*s)+y@y+(L.T@y)@np.linalg.solve(reg,L.T@y)
            assert val<=bd+1e-11;worst=max(worst,val-bd)
            net+=prob*val;bound+=prob*bd;naive+=prob*(np.linalg.norm(y)+np.linalg.norm(L@x))**2
            mm=ap@E;ds=(bp@E)/mm
            for j in range(3):
                ay=ap*E[:,j]/mm[j];by=(bp-ds[j]*ap)*E[:,j]/mm[j]
                new.append((ay,by,s+ds[j],prob*mm[j]))
        rows.append(dict(step=k+1,actual_net_injection=net,completed_square_bound=bound,naive_triangle_without_memory_subtraction=naive,max_weighted_singular=maxsig,noncontractive_histories=bad));nodes=new
    out=dict(scope='synthetic three-state cyclic HMM exact weighted spectral completion, no actual physical spectra',rows=rows,max_bound_violation=worst)
    Path('active_filter_signed_spectral_bound_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':audit()
