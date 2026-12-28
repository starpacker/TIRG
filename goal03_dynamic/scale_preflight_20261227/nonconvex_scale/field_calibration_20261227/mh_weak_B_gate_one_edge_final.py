"""Directed one-edge sign certificate, original R3 h=.001, frozen damped B witness.
This is not four-step propagation, 48-step preparation, five-frame KL, or Gate D.
Inputs are independently audited analytic/IEEE-guarded bounds, NOT QMC estimates.
"""
import json
from pathlib import Path
from mpmath import iv
from math import nextafter,inf
iv.dps=50;I=iv.mpf
def main():
 cv=I('.673353342');rho=iv.sqrt(1+cv*cv)
 static=I('.0007009045714');cross=I('.0003610415149')
 # Conservative decimal boundaries from same-noise source Wick audit and
 # degree8 charge-block diagonal tightened reference norm. No same-noise
 # mean / independent-noise norm conflation. Actual gate belongs to [0,1].
 mean_nu_lower=I('-.000003358')
 centered_upper=I('.000004675')
 reference_L2_upper=I('.000211432')
 mean_mu_lower=mean_nu_lower-cv*centered_upper
 abs_mu_upper=rho*reference_L2_upper
 gate_ref_lower=(mean_mu_lower-abs_mu_upper)/2
 # Each term is a distinct difference of the actual polynomial T_t from T_l.
 # Native packet already jointly covers Wq×P_ref and all local shift tail etc.
 rows={
 'W1_times_reference_P':I('.000012'),
 'native_packet_Wq_ref_and_local_Pshift_except_W0D5':I('.00005652'),
 'W0_times_D5_first_mean':I('.000000683'),
 'quintic_B3_ref_Wl':I('.00002100339'),
 'quintic_B3_ref_W1':I('.000008839457'),
 'quintic_B3_ref_Wq':I('.000004719187'),
 'true_full_quintic_yshift_all_W':I('.00002091243'),
 'B1_factor_rationalization_guard':I('.000000000001')
 }
 residual=sum(rows.values())
 # no use of QMC, exact reference gate + all actual differences charged once
 price=rho*residual
 gate_total_lower=gate_ref_lower-price
 J_over_h_lower=static-cross+gate_total_lower
 assert J_over_h_lower.a>0
 def lo(z):return nextafter(float(z.a),-inf)
 def up(z):return nextafter(float(z.b),inf)
 result=dict(scope='strict original quartic MH single-edge weak B commutator, reference damping weights only; no actual four-step propagation or Gate D',h=.001,physical_static_accepted_lower=lo(static),physical_cross_abs_upper=up(cross),cv_upper=.673353342,reference_centered_mean_upper=up(centered_upper),reference_gaussian_product_L2_upper=up(reference_L2_upper),reference_gate_lower=lo(gate_ref_lower),gaussian_remainder_components_upper={k:up(v)for k,v in rows.items()},gaussian_remainder_total_upper=up(residual),physical_remainder_total_upper=up(price),actual_gate_derivative_lower=lo(gate_total_lower),J_over_h_lower=lo(J_over_h_lower),J_lower=lo(I('.001')*J_over_h_lower),single_edge_positive=True,full_four_step_pass=False,Gate_D_pass=False)
 print(result);Path('MH_WEAK_B_GATE_ONE_EDGE_FINAL.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
