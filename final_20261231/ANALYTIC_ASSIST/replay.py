"""Run all independent deterministic replays with a standard Python 3.10+."""
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
def main():
    repo = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE.parents[1]
    rows = (HERE/'INPUT_SHA256').read_text(encoding='ascii').splitlines()
    if len(rows)!=20:
        raise RuntimeError('Unexpected input count')
    for row in rows:
        digest, rel = row.split('  ',1)
        if hashlib.sha256((repo/rel).read_bytes()).hexdigest()!=digest:
            raise ValueError('Archived input has changed. Review before replay: '+rel)
    print('SHA256 verified for 20 upstream receipts.', flush=True)
    tests = ['tangent/check_sync_hardy.py','tangent/check_bootstrap.py','drift/check_drift.py',
             'clock/verify_clock.py','clock/verify_geometry.py',
             'response/check_response.py','response/check_weighted_score.py',
             'response/check_adaptive.py','response/check_full.py','audit/test_decide_b.py',
             'audit/gapped_r3.py']
    tests.extend([
        'fixed/check_time.py',
        'fixed_bias/check_angles.py',
        'fixed_bias/check_bias.py',
        'fixed_bias/check_clockgap.py',
        'fixed_bias/check_conditional_taylor.py',
        'fixed_bias/check_current_memory.py',
        'fixed_bias/check_energy.py',
        'fixed_bias/check_feedback.py',
        'fixed_bias/check_leakage.py',
        'fixed_bias/check_local_response.py',
        'fixed_bias/check_orthogonal.py',
        'fixed_bias/check_path.py',
        'fixed_bias/check_projected_ward.py',
        'fixed_bias/check_tensor.py',
        'fixed_bias/check_thermal.py',
        'fixed_bias/check_two_band_ward.py',
        'fixed_test/check_active.py',
        'fixed_test/check_bochner.py',
        'fixed_test/check_conditional.py',
        'fixed_test/check_response_ward.py',
        'fixed_local/check_dilation.py',
        'fixed_local/check_hardy.py',
        'fixed_local/check_subpower.py',
        'fixed_test/check_clock.py',
        'fixed_local/check_polylog.py',
        'fixed/check_reflection.py',
        'joint/check_angle_clock.py',
        'joint/check_backward.py',
        'joint/check_dilation_lag.py',
        'joint/check_drift_clock.py',
        'joint/check_interval.py',
        'joint/check_joint.py',
        'joint/check_lag_current.py',
        'joint/check_levels.py',
        'joint/check_low_high.py',
        'joint/check_polarized.py',
        'joint/check_power_pair.py',
        'joint/check_sign_interval.py',
        'joint/check_tilt.py',
        'joint/check_truncated.py',
        'joint_ward/check_band.py',
        'joint_ward/check_crossing.py',
        'joint_ward/check_cusp.py',
        'joint_ward/check_drift_spectrum.py',
        'joint_ward/check_dynamic.py',
        'joint_ward/check_forecast.py',
        'joint_ward/check_grid.py',
        'joint_ward/check_memory_matrix.py',
        'joint_ward/check_modulation.py',
        'joint_ward/check_overshoot.py',
        'joint_ward/check_residual.py',
        'joint_ward/check_spectral.py',
        'joint_ward/check_time_poly.py',
        'joint_flow/check_centered.py',
        'joint_flow/check_disk.py',
        'joint_flow/check_impulse.py',
        'joint_flow/check_mixed.py',
        'joint_flux/check_cone.py',
        'joint_flux/check_current_power.py',
        'joint_flux/check_dynamic_current.py',
        'joint_flux/check_filtered_current.py',
        'joint_flux/check_gram.py',
        'joint_flux/check_hodge.py',
        'joint_flux/check_schur.py',
        'joint_flux/check_signed.py',
        'joint_flux/check_soft_current.py',
        'joint_flux/check_strict_losses.py',
        'joint_flux/check_two_losses.py',
        'joint_flux/check_zero_current.py',
    ])
    for test in tests:
        path=HERE/test
        print('Running '+test,flush=True)
        args=[str(repo)] if test.endswith('gapped_r3.py') else []
        subprocess.run([sys.executable,'-B',str(path),*args],cwd=path.parent,check=True)
    print('All replay checks passed. This checks the receipts and selected algebra, not Gate D.')
if __name__=='__main__':
    main()

