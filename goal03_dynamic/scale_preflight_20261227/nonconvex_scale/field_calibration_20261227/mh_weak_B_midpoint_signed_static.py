"""Signed finite-h midpoint-source expectation price using exact Gibbs IBP.
Strict polynomial-moment envelopes, no physical samples."""
from mh_weak_B_midpoint_static_bound import *
def contract_Q(der,k,vector=True):
 # contract one derivative slot against Q x; output derivative tensor of remaining order k-1.
 out=defaultdict(lambda:defaultdict(F))
 for ds,po in der.items():
  for i in set(ds):
   rem=list(ds);rem.remove(i);q=F(int(Q[i])); # derivative directional Qi x_i; remove one slot
   # D^k entries stored as unique sorted derivative indices; exactly one term for each specified remainder & i.
   for t,c in po.items():out[tuple(rem)][tuple(sorted(t+(i,)))]+=c*q
 return out
def scalarize(der):return der[()]
def contract_Hbase(D2):
 # Q:H_T uses conjugate derivative legs.
 out=defaultdict(F)
 for ds,po in D2.items():
  if len(ds)==2 and sum(ds)==122:
   i,j=ds;mul=1 if i==j else 2
   for t,c in po.items():out[t]+=mul*int(Q[i])*c
 return out
def compute(damp):
 T=make_T(damp);D2=derivs(T,2);D3=derivs(T,3);D4=derivs(T,4);p2=lap(T);p4=lap(p2)
 Hs=hs(D2,2);Ts=hs(D3,3);Fs=hs(D4,4);HsTrace=normpoly(p2);TsTrace=hs(derivs(p2,1),1);FsTrace=hs(derivs(p2,2),2);FsTrace2=normpoly(p4)
 H2=lpnorm(Hs,2);H4=lpnorm(Hs,4);H6=lpnorm(Hs,6);T2=lpnorm(Ts,2);T4=lpnorm(Ts,4);F0=iv.sqrt(fi(Fs[0]));Ftr=iv.sqrt(fi(FsTrace[0]));Ftr2=iv.sqrt(fi(FsTrace2[0]));h2tr=lpnorm(HsTrace,2);t2tr=lpnorm(TsTrace,2)
 # Ungated signed expectation: Gibbs IBP exact cancellation at h²,h³,h⁴.
 # E[F]= -h E lapT/4 -h² E H:T2/8+h² lap²T/32
 # +h³ E D³U:T3/8 -h³ E H:trT4/32 -7h⁴[ E T4[H,H]+T4:U4]/128.
 # leading LapT expectation Gaussian comparison exact means and variances; use generic L2 otherwise.
 qH=lpnorm(normpoly(contract_Hbase(D2)),2);mx=cap*fi(3*M*M)
 Hcontract=qH+iv.sqrt(N*mx)*H2/2
 # ∇³U exact L2 via full Fourier triple counts; use a safe coarse bound 123^2*R as count per output.
 D3U=iv.sqrt(cap*fi(M)*N*N)
 trT4=lpnorm(FsTrace,2)
 # HS H upper, adequate for tiny high-order coefficients
 HH=I(int(sum(Q*Q)))**I('.5')+iv.sqrt(N*mx)/2
 J4=I(599011)
 lu=h*h*Hcontract/8+h*h*Ftr2/32
 lu+=h**3*D3U*T2/8+h**3*HH*trT4/32
 lu+=7*h**4/128*(F0*HH*HH+F0*iv.sqrt(J4))
 ung=h*h2tr/4+lu
 # Actual candidate Δ=-hG+σ Z. Tight exact Gaussian contraction of Qx along leading Hessian.
 D2Q=contract_Q(D2,2);D2QQ=contract_Q(D2Q,1);QHG=hs(D2Q,1);QHQQ=normpoly(scalarize(D2QQ))
 Gnl4=Gnlp(4);Gnl8=Gnlp(8)
 HG2=lpnorm(QHG,2)+H4*Gnl4
 HGG2=lpnorm(QHQQ,2)+2*lpnorm(QHG,4)*Gnl4+H4*Gnl8**2
 P2=sig**2*iv.sqrt(h2tr*h2tr+2*H2*H2)+2*h*sig*HG2+h*h*HGG2
 # Higher Taylor terms pay smaller h powers; use exact Gaussian tensor noise moments.
 G4=glp(4);G6=glp(6);G8=glp(8)
 P3=sig**3*iv.sqrt(6*T2*T2+9*t2tr*t2tr)+3*h*sig**2*iv.sqrt(N+2)*T4*G4+3*h*h*sig*T4*G8**2+h**3*lpnorm(Ts,8)*G8**3
 P4=sig**4*iv.sqrt(24*F0*F0+72*Ftr*Ftr+9*Ftr2*Ftr2)+4*h*sig**3*iv.sqrt(6*F0*F0+9*Ftr*Ftr)*G4+6*h*h*sig**2*iv.sqrt(2*F0*F0+Ftr*Ftr)*G4**2+4*h**3*sig*F0*G6**3+h**4*F0*G8**4
 FL2=P2/8+P3/16+7*P4/384
 gate=iv.sqrt(KL)*FL2
 return dict(damped=damp,ungated_signed_abs=up(ung),F_L2_upper=up(FL2),gate_bias_abs=up(gate),midpoint_source_diff_upper=up(ung+gate),tight_HG2=up(HG2),tight_HGG2=up(HGG2))
if __name__=='__main__':
 out=dict(scope='mathematical sample-free actual Gibbs IBP and moment prices, no observation endpoint',rows=[compute(d)for d in(False,True)])
 (Path(__file__).parent/'MH_WEAK_B_MIDPOINT_SIGNED_STATIC.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
