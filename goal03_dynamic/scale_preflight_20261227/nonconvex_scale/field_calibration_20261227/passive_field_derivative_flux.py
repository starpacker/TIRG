"""Exact field derivative of weak activity current and weighted energy error pricing.
Uses only known passive Gibbs integration, frozen old trial gradients. No physical acquisitions."""
from passive_flux_curl_coefficient import *
import sys
def run(R):
    M=FieldStrang(R,PARAM[R][0],0,H).model;pre=dual_setup(M)
    trial=json.loads((HERE/f'R{R}_passive_gaussian_hodge_flux.json').read_text())['roots']
    gap=json.loads((HERE/f'R{R}_PASSIVE_TWO_SCALE_GAP_CERTIFICATE.json').read_text())['numeric']['gap']
    out=[]
    for k,seed in enumerate(ROOTS):
        X,lw,_=proposal(M,10,seed);d=np.array(trial[k]['dual_beta']);p=np.array([[q['primal_beta']for q in row]for row in trial[k]['results']]);rows=[]
        for i in range(0,len(X),8):
            Y=X[i:i+8];P,_=decompose(M,Y,drift(M,Y));z=Y[:,M.i0].real
            v,pp,dd,_=eval_trial(M,Y,P,pre,p,d)
            fd,gd=dual_eval(M,Y,P,pre);qd=fd-np.einsum('k,nki->ni',d,gd)
            e0=np.zeros_like(Y);e0[:,M.i0]=1
            sd0=dual_S(M,Y,e0,pre)
            rows.append((z[:,None,None]*v,pp,dd,z[:,None,None]**2*pp,z*z*dd,np.sum(abs(z[:,None]*qd-sd0)**2,1),z*z*abs(qd[:,M.i0])**2))
        v,pq,dq,zpq,zdq,zdS,zd0=[np.concatenate([v[k]for v in rows])for k in range(7)];lev=[]
        # exact mean z=0 by even Gibbs density. Do not estimate it from quadrature.
        for n in (512,1024):
            w=np.exp(lw[:n]-logsumexp(lw[:n]));co=np.einsum('n,ncp->cp',w,v[:n]);P=np.sqrt(np.einsum('n,ncp->cp',w,pq[:n]));D=np.sqrt(w@dq[:n]);Pz=np.sqrt(np.einsum('n,ncp->cp',w,zpq[:n]));Dz=np.sqrt(w@zdq[:n]);DzS=np.sqrt(w@zdS[:n]);Dz0=np.sqrt(w@zd0[:n]);Ep=P/np.sqrt(gap);Ed=D/np.sqrt(gap)
            Ap=Pz+2*Ep;B=Dz+2*Ed;Ad=(B+np.sqrt(B*B+8*Ed*Dz0))/2
            err=D*Pz+P*DzS+np.minimum(Ad*P,Ap*D)
            lev.append(dict(nodes=n,derivative=co.tolist(),P=P.tolist(),D=float(D),Pz=Pz.tolist(),Dz=float(Dz),DzS=float(DzS),Ap=Ap.tolist(),Ad=float(Ad),error=err.tolist(),nominal_separate=(abs(co)>err).tolist()))
        print(R,k,lev[-1],flush=True);out.append(dict(held=k,levels=lev))
    (HERE/f'R{R}_passive_field_derivative_flux.json').write_text(json.dumps(dict(R=R,scope='exact mixed field/weak activity derivative error formula; passive zero-H known-density QMC moments nominal; no physical acquisitions',gap=gap,roots=out),indent=2)+'\n')
if __name__=='__main__':
    for R in ([int(sys.argv[1])]if len(sys.argv)>1 else PARAM):run(R)
