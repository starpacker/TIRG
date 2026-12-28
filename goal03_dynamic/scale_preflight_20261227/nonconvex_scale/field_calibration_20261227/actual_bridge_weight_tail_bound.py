"""Actual path RN clipping tail: rigorous structure using previous Lyapunov; conservative display.
No new samples."""
from actual_bridge_shell_reference import *
from fractions import Fraction
def run():
 R=5;M=FieldStrang(R,PARAM[R][0],0,H).model;d=json.loads((HERE/'R5_A_actual_bridge_shell_reference.json').read_text())
 ly=json.loads((HERE/'R5_actual_global_lyapunov_movie_tail.json').read_text());theta=float(Fraction(ly['parameters']['theta']));logM=ly['moments']['log_E_exp_theta_R2_upper'];T=.04+4*GAP;L=100.;out=[]
 for row in d['roots']:
    ar=np.zeros(M.N)
    for K,var,rate,a0 in row['shells']:ar[M.K==K]=a0
    mu=row['mu'];r,H0=PARAM[R];Kmax=M.K.max()
    # ||delta b|| on R=||phi||²≤L, all retained Fourier modes.
    B=float(np.max(abs(ar-M.K-r))*np.sqrt(L)+abs(H0-ar[M.i0]*mu)+M.u/6*M.N*L**1.5+abs(M.g)*np.sqrt(M.K.sum()*Kmax)*L)
    # Under actual P, log RN against OU: log L = M_P + quarter int |delta b|², qv(M_P)<=B²T/2.
    drift=B*B*T/4;vf=B*B*T
    logexit=logM-theta*L*L+np.log1p(theta*T)
    target=-80.;z=drift+np.sqrt(vf*(-target))
    out.append(dict(held=row['held'],L=L,B=B,total_time=T,log_actual_exit_upper=logexit,logRN_drift_upper=drift,log_cutoff_for_exp_minus80_martingale_tail=z,scope='global conservative bound; not a practical clipping threshold'))
 print(out);(HERE/'R5_A_actual_bridge_weight_tail_bound.json').write_text(json.dumps(dict(scope='actual unconditioned path mass bounds plus Gaussian detector M<=1; rigorous inequality structure, displayed constants conservative analytic',roots=out),indent=2)+'\n')
if __name__=='__main__':run()
