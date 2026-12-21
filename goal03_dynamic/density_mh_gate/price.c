/* Static four-corner historical-velocity + cross-term Schur evaluator.
 * Combines 13^3 exact trig space (space.h), interval scalar gate (conditions.h),
 * and certified rank-2 four-corner Cholesky (test.h).
 * No fast-math, no FMA contraction. IEEE binary64 round-to-nearest. */
#include "space.h"
#include "conditions.h"
#include "test.h"
#include <stdlib.h>

static const double MASS = 1.858;
static const double H_CONST = 816.942;
static const double TR2 = 408471.0;
static const double TR3 = 28106151.0;
static const double TR4 = 2042004183.0;
static const double K4_CONST = 599011.0;
static const double K3_MAX = 7009.0;
static const double C4_CONST = 3.3302457126178268; /* 123^(1/4), exact binary64 */
static const double SQRT_N = 11.090536506409418;   /* sqrt(123) */
static const double SQRT_HALF = 0.70710678118654752440;
static const double SQRT_2 = 1.41421356237309504880;
static const double SQRT_H2 = 0.022360679774997896964; /* sqrt(h/2) */
static const double INV_S = 22.360679774997896964;     /* 1/sig */

static void k3apply(const Plan *,const double *,double *);
#include "rare.h"

/* top(f) = (n * sum of top k values + g * (k+1)-th largest) / N, k=17, g=106 for N=2197, n=123. */
static double top_field(const double *f, int neg) {
    /* Maintain a min-heap of the top 18 values (k+1 = 18). */
    double top18[18];
    REP(i, 18) top18[i] = -1e300;
    ALL(i) {
        double v = neg ? -f[i] : f[i];
        if (v > top18[0]) {
            top18[0] = v;
            int idx = 0;
            for (;;) {
                int l = 2 * idx + 1, r = l + 1, sm = idx;
                if (l < 18 && top18[l] < top18[sm]) sm = l;
                if (r < 18 && top18[r] < top18[sm]) sm = r;
                if (sm == idx) break;
                double tmp = top18[idx]; top18[idx] = top18[sm]; top18[sm] = tmp;
                idx = sm;
            }
        }
    }
    double minv = top18[0];
    double s17 = 0.0;
    for (int i = 1; i < 18; ++i) s17 += top18[i];
    return (123.0 * s17 + 106.0 * minv) / (double)N;
}

static double mult_norm(const double *f) {
    double a = top_field(f, 0), b = top_field(f, 1);
    return a > b ? a : b;
}

static void k3apply(const Plan *P, const double *x_mode, double *y_field) {
    Mode tmp;
    MODE(i) tmp[i] = P->k3[i] * x_mode[i];
    synth(P, tmp, y_field);
}

/* Compute exact HS^2 of M_f + h^2 (Q M_g + M_g Q) on the 123-mode space via direct real-matrix assembly. */
static double exact_hs2_zero(const Plan *P, const double *f_field, const double *g_field) {
    Map Mf, Mg;
    mult(P, f_field, Mf);
    mult(P, g_field, Mg);
    double s2 = 0.0;
    MODE(i) MODE(j) {
        double val = Mf[i][j] + h * h * (P->Q[i] + P->Q[j]) * Mg[i][j];
        s2 += val * val;
    }
    return s2;
}

/* Compute err_g for zero-mode column (b = 1, w = D0 or J0). */
static double err_g_zero(const Plan *P, const double *m_f, const double *t_f,
                         const double *t4_f, const double *t8_f,
                         const double *f_f, const double *w_mode, const double *w_f,
                         double u4, double u6, double u8) {
    const double cov = h * h * C - h * B;
    const double vf = quad(h) * H_CONST + h * h * B - 2.0 * cub(h) * C;
    Mode Qw_m, r_m;
    Field Qw_f, r_f, mf_wf, wf_t, mw_f;
    scaleQ(P, w_mode, Qw_m);
    synth(P, Qw_m, Qw_f);
    double sum_y = 0.0, sum_wt = 0.0, sum_w4 = 0.0, sum_w4t4 = 0.0, sum_w4t8 = 0.0;
    ALL(i) {
        double wv = w_f[i], rv = h * h * Qw_f[i] - h * (wv - 1.0);
        r_f[i] = rv;
        double a = wv * f_f[i] + m_f[i] * rv;
        mf_wf[i] = a;
        mw_f[i] = m_f[i] * wv;
        sum_y += a * a + vf * wv * wv + B * rv * rv + 2.0 * cov * wv * rv;
        sum_wt += wv * wv * t_f[i];
        double w4 = quad(wv);
        sum_w4 += w4;
        sum_w4t4 += w4 * t4_f[i];
        sum_w4t8 += w4 * t8_f[i];
    }
    double p_bound = 2.0 * h * h * sqrt(TR2) * sqrt(sum_wt / N) + SQRT_N * sqrt(sum_y / N);
    double z4 = pow(sum_w4t4 / N, 0.25);
    double a4 = pow(sum_w4t8 / N, 0.25);
    double pw4 = pow(sum_w4 / N, 0.25);
    double q_bound = h * h * SQRT_N * (z4 * u8 * u8 + C4_CONST * (pw4 * cub(u6) + 3.0 * u4 * a4) / 6.0);

    double amp2 = exact_hs2_zero(P, mf_wf, mw_f);
    double fluct = 0.0;
    MODE(i) {
        double b_i = (i == 0) ? 1.0 : 0.0;
        double W_i = w_mode[i];
        double T_i = h * b_i + (h * h * P->Q[i] - 2.0 * h) * W_i;
        fluct += P->k3[i] * T_i * T_i + 2.0 * h * h * P->l3[i] * W_i * T_i + quad(h) * P->m3[i] * W_i * W_i;
    }
    fluct *= (sig * sig);
    if (fluct < 0.0) fluct = 0.0;
    double fast = sqrt(0.5 * amp2 + fluct / 6.0);
    double base = (p_bound * SQRT_HALF < fast) ? (p_bound * SQRT_HALF) : fast;
    return base + q_bound * SQRT_HALF;
}

PUB int plan_size(void) { return (int)sizeof(Plan); }

typedef struct {
    Map P_mat, Y_mat, YJ_mat, U_mat, Y2, U2;
    Mode YJ2;
    double S_mat[mH][mH], QSQ[mH][mH], M_cand[mH][mH], fixed_ws[mH][mH];
    double out_ws[16][mH];
} ThreadWS;

static int build_point_ts(const Plan *P, const double *x_mode, int arm,
                          const double *W_cross, double kappa,
                          double cr, double sw, double rho,
                          const double *v_grid, int n_grid,
                          double *out_W0, int *out_min_idx,
                          ThreadWS *ws, double *obs) {
    Field x_f, Qx_f, x2_f, x3_f, m_f, Qm_f, t_f, t4_f, t6_f, t8_f, u_f, v_f;
    Field f_f, phi_f, phi2_f, k2t_f, k3m_f, tmp_f, tmp2_f;
    Mode Qx_m, x3_m, Gx_m, m_m, Qm_m, Q2m_m, v_m, c0_m, c6_m, c_m;
    Mode u_dir_m, Hu_m, d0_m, J0_m, D0_m, P0_m, YD0_m, YJ0_m;
    Mode muD_full, muJ_full, YJu_full, axis_full, force_m;

    synth(P, x_mode, x_f);
    scaleQ(P, x_mode, Qx_m);
    synth(P, Qx_m, Qx_f);

    double x4_sum = 0.0;
    ALL(i) {
        double xv = x_f[i], xv2 = xv * xv;
        x2_f[i] = xv2;
        x3_f[i] = xv2 * xv;
        x4_sum += xv2 * xv2;
    }
    double W0 = exp(0.3 * dot(x_mode, x_mode) - x4_sum / (24.0 * N));
    *out_W0 = W0;
    *out_min_idx = -1;
    obs[0]=W0;

    /* Guard against extreme norm fields (matches gate_review ||x||^2 < 35.99). */
    if (!(dot(x_mode, x_mode) < 35.99 && W0 > 0.0 && W0 <= 1.717)) return 0;

    if (!(dot(x_mode,x_mode)<12.999 && norm(Qx_m)<239.99))return 0;
    ALL(i) if(!(fabs(x_f[i])<14.999))return 0;
    proj(P, x3_f, x3_m);
    MODE(i) {
        Gx_m[i] = Qx_m[i] + x3_m[i] / 6.0;
        m_m[i] = x_mode[i] - h * Gx_m[i];
    }
    synth(P, m_m, m_f);
    ALL(i) if(!(fabs(m_f[i])<14.999))return 0;
    scaleQ(P, m_m, Qm_m);
    synth(P, Qm_m, Qm_f);
    scaleQ(P, Qm_m, Q2m_m);

    Mode x2_m, xkin_m;
    proj(P, x2_f, x2_m);
    ALL(i) tmp_f[i] = x_f[i] * (Qx_f[i] - x_f[i]);
    proj(P, tmp_f, xkin_m);
    MODE(i) force_m[i] = 0.01 * (2.0 * xkin_m[i] - (P->Q[i] - 1.0) * x2_m[i]);

    const double cov = h * h * C - h * B;
    const double vf = quad(h) * H_CONST + h * h * B - 2.0 * cub(h) * C;
    double mean_t = 0.0, mean_t4 = 0.0, mean_t6 = 0.0, mean_t8 = 0.0;
    double mean_phi = 0.0, mean_phi2 = 0.0;
    double avg_qu = 0.0, off_val = 0.0;

    ALL(i) {
        double mv = m_f[i], mv2 = mv * mv, xv = x_f[i];
        double tv = mv2 + B;
        double uv = mv * (mv2 + 3.0 * B);
        double t4v = mv2 * mv2 + 6.0 * B * mv2 + 3.0 * B * B;
        double t6v = mv2 * mv2 * mv2 + 15.0 * B * mv2 * mv2 + 45.0 * B * B * mv2 + 15.0 * cub(B);
        double t8v = quad(mv2) + 28.0 * B * mv2 * mv2 * mv2 + 210.0 * B * B * mv2 * mv2 + 420.0 * cub(B) * mv2 + 105.0 * quad(B);
        t_f[i] = tv; u_f[i] = uv; t4_f[i] = t4v; t6_f[i] = t6v; t8_f[i] = t8v;
        mean_t += tv; mean_t4 += t4v; mean_t6 += t6v; mean_t8 += t8v;
        double dm = mv - xv;
        double fv = h * h * Qm_f[i] - h * dm;
        f_f[i] = fv;
        double pv = mv * fv + cov;
        double p2v = tv * (fv * fv + vf) + 4.0 * mv * fv * cov + 2.0 * cov * cov;
        phi_f[i] = pv; phi2_f[i] = p2v;
        mean_phi += pv; mean_phi2 += p2v;
        avg_qu += Qm_f[i] * uv + 3.0 * C * tv;
        off_val += (mv + xv) * cub(dm) + 6.0 * B * mv * dm + 3.0 * B * B;
    }
    mean_t /= N; mean_t4 /= N; mean_t6 /= N; mean_t8 /= N;
    mean_phi /= N; mean_phi2 /= N;
    double u4 = pow(mean_t4, 0.25);
    double u6 = pow(mean_t6, 1.0 / 6.0);
    double u8 = pow(mean_t8, 0.125);
    double h6 = h * h * SQRT_N * (quad(u8) / 4.0 + C4_CONST * u4 * cub(u6) / 6.0);

    proj(P, u_f, v_m);
    synth(P, v_m, v_f);
    k2apply(P, t_f, k2t_f);
    k3apply(P, m_m, k3m_f);

    double mu4 = h * (dot(Qm_m, Qm_m) + H_CONST - dot(Gx_m, Gx_m)) / 4.0
               + h * avg_qu / (12.0 * N) - off_val / (24.0 * N);
    double extra6 = dot(v_m, v_m) + 9.0 * sig * sig * avg(k2t_f, t_f)
                  + 18.0 * quad(sig) * avg(k3m_f, m_f) + 6.0 * quad(sig) * sig * sig * K4_CONST;
    extra6 *= h / 144.0;
    double muD = mu4 + extra6;

    Mode c0_part_m, c6_part_m, Qu_m;
    scaleQ(P, v_m, Qu_m);
    ALL(i) {
        tmp_f[i] = h * (Qm_f[i] * t_f[i] + 2.0 * C * m_f[i]) / 4.0
                 - (2.0 * u_f[i] - 3.0 * x_f[i] * t_f[i] + x3_f[i]) / 12.0;
        tmp2_f[i] = t_f[i] * v_f[i] + 6.0 * sig * sig * m_f[i] * k2t_f[i]
                  + 6.0 * quad(sig) * k3m_f[i];
    }
    proj(P, tmp_f, c0_part_m);
    proj(P, tmp2_f, c6_part_m);
    MODE(i) {
        c0_m[i] = sig * (0.5 * h * Q2m_m[i] + (h / 12.0) * Qu_m[i] + c0_part_m[i]);
        c6_m[i] = sig * (h / 24.0) * c6_part_m[i];
        c_m[i] = c0_m[i] + c6_m[i];
    }
    double a_norm = norm(c_m);
    double d0_norm = norm(c0_m);
    obs[1]=a_norm;obs[2]=d0_norm;
    if (!(a_norm>.03001 && d0_norm>.03001 && a_norm<1.999))return 0;
    MODE(i) {
        u_dir_m[i] = (a_norm > 0.0) ? (c_m[i] / a_norm) : ((i == 0) ? 1.0 : 0.0);
        d0_m[i] = (d0_norm > 1e-13) ? (c0_m[i] / d0_norm) : ((i == 0) ? 1.0 : 0.0);
    }

    double b_part = h * h * sqrt(TR2) * u4 * u4 + sqrt((double)n * mean_phi2);
    double cross_part = h * h * (h * h * TR3 * mean_t + TR2 * mean_phi);
    double beta4 = sqrt(0.5 * (quad(h) * TR4 + 2.0 * cross_part + b_part * b_part));

    double c2 = 0.0, c3 = 0.0, c4 = 0.0;
    if (d0_norm > 1e-13) {
        Field d0_f, Qd0_f;
        Mode Qd0_m;
        synth(P, d0_m, d0_f);
        scaleQ(P, d0_m, Qd0_m);
        synth(P, Qd0_m, Qd0_f);
        double a2_s = 0.0, a3_s = 0.0, a4_s = 0.0;
        ALL(i) {
            double tv = sig * d0_f[i], qtv = sig * Qd0_f[i];
            double mv = m_f[i], qmv = Qm_f[i], xv = x_f[i];
            double tv2 = tv * tv, tv3 = tv2 * tv;
            a2_s += 0.25 * h * qtv * qtv
                  + 0.25 * h * ((qmv * mv + C) * tv2 + qtv * tv * t_f[i])
                  - 0.25 * (t_f[i] - mv * xv) * tv2;
            a3_s += (h * (qmv * tv3 + 3.0 * mv * qtv * tv2) - (2.0 * mv - xv) * tv3) / 12.0;
            a4_s += h * qtv * tv3 / 12.0 - tv2 * tv2 / 24.0;
        }
        c2 = a2_s / N; c3 = a3_s / N; c4 = a4_s / N;
    }

    Field u_dir_f, Qu_dir_f, tw_f, dw_f, k2dw_f, k3w_f;
    Mode Qu_dir_m, Q2u_m, tw_m, Qtw_m, part1_m, part2_m;
    synth(P, u_dir_m, u_dir_f);
    scaleQ(P, u_dir_m, Qu_dir_m);
    synth(P, Qu_dir_m, Qu_dir_f);
    scaleQ(P, Qu_dir_m, Q2u_m);
    ALL(i) tw_f[i] = t_f[i] * u_dir_f[i];
    proj(P, tw_f, tw_m);
    scaleQ(P, tw_m, Qtw_m);
    synth(P, tw_m, tmp2_f);
    ALL(i) dw_f[i] = 2.0 * m_f[i] * u_dir_f[i];
    k2apply(P, dw_f, k2dw_f);
    k3apply(P, u_dir_m, k3w_f);
    ALL(i) {
        double wv = u_dir_f[i];
        tmp_f[i] = 0.5 * h * (0.5 * t_f[i] * Qu_dir_f[i] + (m_f[i] * Qm_f[i] + C) * wv)
                 - 0.5 * (t_f[i] - m_f[i] * x_f[i]) * wv
                 + (h / 24.0) * (dw_f[i] * v_f[i] + 3.0 * t_f[i] * tmp2_f[i]
                                 + 6.0 * sig * sig * (wv * k2t_f[i] + m_f[i] * k2dw_f[i])
                                 + 6.0 * quad(sig) * k3w_f[i]);
    }
    proj(P, tmp_f, part1_m);
    MODE(i) Hu_m[i] = sig * (0.5 * h * (Q2u_m[i] + 0.5 * Qtw_m[i]) + part1_m[i]);

    ALL(i) {
        tmp_f[i] = t4_f[i] - t_f[i] * t_f[i];
        tmp2_f[i] = phi2_f[i] - phi_f[i] * phi_f[i];
    }
    double vt4 = top_field(tmp_f, 0); if (vt4 < 0.0) vt4 = 0.0;
    double vphi = top_field(tmp2_f, 0); if (vphi < 0.0) vphi = 0.0;
    double sd_fl = h * h * 82.0 * sqrt(vt4) + sqrt(vphi);
    double Hu_norm = norm(Hu_m);
    double sd_u = hypot(sig * Hu_norm, sd_fl + h6);

    double gc_in[10] = {mu4, d0_norm, beta4, c2, c3, c4, muD, a_norm, sd_u, h6};
    double gc_out[7];
    if (!gc_box(gc_in, gc_out)) return 0;
    double R = gc_out[0], S = gc_out[1];
    double zlo = gc_out[2], zhi = gc_out[3];
    double ello = gc_out[4], elhi = gc_out[5];
    double w_gate = gc_out[6];

    obs[3]=R;obs[4]=S;obs[5]=zhi;
    if (!(R>.002001))return 0;
    ALL(i) tmp_f[i] = m_f[i] * v_f[i];
    double m_mv = mult_norm(tmp_f);
    double top_t = top_field(t_f, 0);
    double m_p2 = mult_norm(k2t_f);
    ALL(i) tmp_f[i] = m_f[i] * m_f[i];
    double top_m2 = top_field(tmp_f, 0);
    double e6 = h * h * (m_mv / 6.0 + 0.25 * top_t * top_t + 0.5 * sig * sig * m_p2
                         + sig * sig * n * top_m2 + 0.5 * quad(sig) * K3_MAX);

    double shift = 0.5 * h * h * (82.0 * 82.0 + 1.0);
    Mode col_m;
    MODE(i) col_m[i] = sig * Hu_m[i] - shift * u_dir_m[i];
    double col_n = norm(col_m);
    double m_phi = mult_norm(phi_f);
    double op_c = 0.5 * h * h * (82.0 * 82.0 - 1.0) + h * h * 82.0 * top_t + m_phi + e6;
    double lam = (a_norm > 0.0)
        ? fmin(1.0, sqrt(2.0 * (col_n * col_n + op_c * op_c + 2.0 * sq(sd_fl + h6))) / a_norm)
        : 1.0;

    Field Gx_f, c_f, x2c_f, Hu_f, x2Hu_f;
    Mode QGx_m, x2Gx_m, x2c_m, x2Hu_m, gx_m, Jc_m, Dc_m, JHu_m;
    synth(P, Gx_m, Gx_f);
    scaleQ(P, Gx_m, QGx_m);
    ALL(i) tmp_f[i] = x2_f[i] * Gx_f[i];
    proj(P, tmp_f, x2Gx_m);
    ALL(i) tmp_f[i] = (u_f[i] - 3.0 * m_f[i] * x2_f[i] + 2.0 * x3_f[i]) / 12.0;
    proj(P, tmp_f, gx_m);
    MODE(i) gx_m[i] -= 0.5 * h * (QGx_m[i] + 0.5 * x2Gx_m[i]);

    synth(P, c_m, c_f);
    ALL(i) x2c_f[i] = x2_f[i] * c_f[i];
    proj(P, x2c_f, x2c_m);
    MODE(i) {
        Dc_m[i] = c_m[i] * (1.0 - h * (P->Q[i] + MASS));
        Jc_m[i] = c_m[i] - h * (P->Q[i] * c_m[i] + 0.5 * x2c_m[i]);
        muD_full[i] = gx_m[i] + Dc_m[i] * INV_S;
        muJ_full[i] = gx_m[i] + Jc_m[i] * INV_S;
    }

    synth(P, Hu_m, Hu_f);
    ALL(i) x2Hu_f[i] = x2_f[i] * Hu_f[i];
    proj(P, x2Hu_f, x2Hu_m);
    ALL(i) tmp_f[i] = 0.25 * sig * (t_f[i] - x2_f[i]) * u_dir_f[i];
    proj(P, tmp_f, part2_m);
    MODE(i) {
        JHu_m[i] = Hu_m[i] - h * (P->Q[i] * Hu_m[i] + 0.5 * x2Hu_m[i]);
        YJu_full[i] = part2_m[i] + JHu_m[i];
        double qk = P->Q[i];
        axis_full[i] = 0.5 * h * qk * qk * (sq(1.0 - h * qk) - 1.0) * x_mode[i];
    }

    Field D0_f, J0_f;
    MODE(i) {
        D0_m[i] = (i == 0) ? (1.0 - h * (1.0 + MASS)) : 0.0;
        J0_m[i] = ((i == 0) ? (1.0 - h) : 0.0) - 0.5 * h * x2_m[i];
        P0_m[i] = (J0_m[i] - D0_m[i]) * INV_S;
    }
    synth(P, D0_m, D0_f);
    synth(P, J0_m, J0_f);

    for (int which = 0; which < 2; ++which) {
        const double *wm = which ? J0_m : D0_m;
        const double *wf = which ? J0_f : D0_f;
        double *out_m = which ? YJ0_m : YD0_m;
        Mode Qwm, Q2wm, twm, Qtwm, pm;
        Field Qwf, twf, dwf, k2dwf, k3wf, pitwf;
        scaleQ(P, wm, Qwm);
        synth(P, Qwm, Qwf);
        scaleQ(P, Qwm, Q2wm);
        ALL(i) twf[i] = t_f[i] * wf[i];
        proj(P, twf, twm);
        scaleQ(P, twm, Qtwm);
        synth(P, twm, pitwf);
        ALL(i) dwf[i] = 2.0 * m_f[i] * wf[i];
        k2apply(P, dwf, k2dwf);
        k3apply(P, wm, k3wf);
        ALL(i) {
            double wv = wf[i];
            tmp_f[i] = 0.5 * h * (0.5 * t_f[i] * Qwf[i] + (m_f[i] * Qm_f[i] + C) * wv)
                     - 0.5 * (t_f[i] - m_f[i] * x_f[i]) * wv
                     + 0.25 * (t_f[i] - x2_f[i])
                     + (h / 24.0) * (dwf[i] * v_f[i] + 3.0 * t_f[i] * pitwf[i]
                                     + 6.0 * sig * sig * (wv * k2t_f[i] + m_f[i] * k2dwf[i])
                                     + 6.0 * quad(sig) * k3wf[i]);
        }
        proj(P, tmp_f, pm);
        MODE(i) out_m[i] = sig * (0.5 * h * (Q2wm[i] + 0.5 * Qtwm[i]) + pm[i]);
    }
    double BD0 = err_g_zero(P, m_f, t_f, t4_f, t8_f, f_f, D0_m, D0_f, u4, u6, u8);
    double BJ0 = err_g_zero(P, m_f, t_f, t4_f, t8_f, f_f, J0_m, J0_f, u4, u6, u8);

    double top_x2 = top_field(x2_f, 0);
    double opD = 1.0 - h * (10.0 + MASS);
    double opJ = fmax(fabs(1.0 - h * (82.0 + 0.5 * top_x2)), 1.0 - h);
    double opDelta = h * fmax(MASS, 0.5 * top_x2 - MASS);
    double opA = h * h * 82.0 * 82.0 + h * h * 82.0 * top_t + m_phi + e6;
    double UR = e6 * opD * INV_S;

    Field k2rt8_f, k2t2_f, k2m2_f;
    ALL(i) tmp_f[i] = sqrt(t8_f[i]);
    k2apply(P, tmp_f, k2rt8_f);
    ALL(i) tmp2_f[i] = sqrt(t4_f[i]) * k2rt8_f[i];
    double a1 = top_field(tmp2_f, 0); if (a1 < 0.0) a1 = 0.0;

    ALL(i) tmp2_f[i] = t_f[i] * t_f[i];
    k2apply(P, tmp2_f, k2t2_f);
    ALL(i) tmp2_f[i] = m_f[i] * m_f[i];
    k2apply(P, tmp2_f, k2m2_f);
    ALL(i) tmp2_f[i] = v_f[i] * v_f[i] + 9.0 * sig * sig * k2t2_f[i]
                     + 18.0 * quad(sig) * n * k2m2_f[i] + 6.0 * quad(sig) * sig * sig * K4_CONST;
    double a2 = n * top_field(tmp2_f, 0); if (a2 < 0.0) a2 = 0.0;
    double a3 = n * sqrt(n * mean_t4) * top_field(tmp_f, 0); if (a3 < 0.0) a3 = 0.0;
    double h6_op = h * h * SQRT_HALF * (sqrt(a1) + sqrt(a2) / 6.0 + sqrt(a3) / 2.0);

    ALL(i) tmp_f[i] = f_f[i] * f_f[i];
    double top_F2 = top_field(tmp_f, 0); if (top_F2 < 0.0) top_F2 = 0.0;
    double max_opR0 = -1e300, max_cub1 = 0.0, max_cub2 = 0.0;
    MODE(i) {
        double qk = P->Q[i];
        double Dq = 1.0 - h * (qk + MASS);
        double rval = h * h * qk * Dq - h * (Dq - 1.0);
        if (rval > max_opR0) max_opR0 = rval;
        double tk1 = h + (h * h * qk - 2.0 * h) * Dq;
        double c1v = P->k3[i] * tk1 * tk1 + 2.0 * h * h * P->l3[i] * Dq * tk1 + quad(h) * P->m3[i] * Dq * Dq;
        if (c1v > max_cub1) max_cub1 = c1v;
        double tk2 = h * h * qk - 2.0 * h;
        double c2v = P->k3[i] * tk2 * tk2 + 2.0 * h * h * P->l3[i] * tk2 + quad(h) * P->m3[i];
        if (c2v > max_cub2) max_cub2 = c2v;
    }
    double cub_D = sqrt(sig * sig * max_cub1 / 6.0);
    double cub_01 = sqrt(sig * sig * max_cub2 / 6.0);
    double first_D = 2.0 * h * h * sqrt(TR2 * top_m2) * opD
                   + SQRT_N * (sqrt(top_F2) * opD + sqrt(top_m2) * max_opR0);
    double BDh = hypot(first_D * SQRT_HALF, cub_D) + h6_op * opD;
    double first_J = 2.0 * h * h * sqrt(TR2 * top_m2) * opJ
                   + SQRT_N * (sqrt(top_F2) * opJ + sqrt(top_m2) * (max_opR0 + opDelta * (h - h * h)));
    double BJh = hypot(first_J * SQRT_HALF, cub_D + opDelta * cub_01) + h6_op * opJ;

    Map Mx2, Mt, Mphi;
    mult(P, x2_f, Mx2);
    mult(P, t_f, Mt);
    mult(P, phi_f, Mphi);

    // Assemble once in the entire real field, then restrict principal submatrices.
    MODE(i) {
        double qi = P->Q[i];
        MODE(jj) {
            int j = jj;
            double qj = P->Q[j];
            double Pij = SQRT_H2 * ((i == j ? MASS : 0.0) - 0.5 * Mx2[i][j]);
            double Hij = (i == j ? h * h * qi * qi : 0.0)
                       + 0.5 * h * h * (qi + qj) * Mt[i][j] + Mphi[i][j];
            double Yij = (jj == 0) ? YD0_m[i]
                       : (0.25 * sig * (Mt[i][j] - Mx2[i][j]) + (Hij * INV_S) * (1.0 - h * (qj + MASS)));
            ws->P_mat[i][jj] = Pij;
            ws->Y_mat[i][jj] = Yij;
            ws->YJ_mat[i][jj] = (jj == 0) ? YJ0_m[i] : Yij;
            ws->U_mat[i][jj] = Pij - 0.5 * Yij;
        }
    }

    MODE(i){
        double *restrict su=ws->U2[i], *restrict sy=ws->Y2[i];
        for(int j=0;j<=i;++j){su[j]=0.;sy[j]=0.;}
        double yj0=0.;
        MODE(r){
            const double *restrict u=ws->U_mat[r], *restrict y=ws->Y_mat[r];
            const double a=u[i], b=y[i];
            for(int j=0;j<=i;++j){su[j]+=a*u[j];sy[j]+=b*y[j];}
            yj0+=ws->YJ_mat[r][i]*YJ0_m[r];
        }
        ws->YJ2[i]=yj0;
    }
    for (arm=0;arm<2;arm++) {
    const int *hid = P->hid[arm];
    Mode e_vis;
    MODE(i) e_vis[i] = 0.0;
    REP(k, 6) {
        int cidx = P->cam[arm][k];
        e_vis[cidx] = force_m[cidx];
    }
    double e_norm = norm(e_vis);
    if (e_norm > 0.0) MODE(i) e_vis[i] /= e_norm;
    double eta = dot(e_vis, u_dir_m);
    Mode perp; MODE(i)perp[i]=e_vis[i]-eta*u_dir_m[i];
    double m_eta=norm(perp);
    obs[6+arm]=e_norm; if (!(e_norm>.002001))return 0;

    double gap = UR + opA * opDelta * INV_S;
    double sd_c = hypot(opA, sd_fl + h6);
    double eps = SQRT_2 * w_gate;
    if (a_norm > 1e-13 && lam < .99999) {
        double alt = eps * fabs(eta) + 0.5 * m_eta * (lam + sd_c / a_norm);
        if (alt < eps) eps = alt;
    }
    double d_cross = fmin(sqrt(S), zhi * a_norm * fabs(eta) + 0.5 * sd_c);
    double C_cross = d_cross * d_cross / R;

    obs[8+arm]=C_cross;
    obs[10]=sd_c;obs[11]=opA;
    if (!(C_cross<1.999 && sd_c<.24999 && opA<.19999))return 0;
    double mu_v[mH], nu_v[mH], g_v[mH], ax_v[mH], eP_v[mH], eY_v[mH], ap2[mH];
    REP(jj, mH) {
        int j = hid[jj];
        mu_v[jj] = muD_full[j];
        nu_v[jj] = muJ_full[j];
        g_v[jj] = YJu_full[j];
        ax_v[jj] = axis_full[j];
        double qj = P->Q[j];
        double apj = 0.5 * h * qj * qj * (sq(1.0 - h * qj) - 1.0);
        ap2[jj] = apj * apj;
        double sP = 0.0, sY = 0.0;
        MODE(i) {
            sP += e_vis[i] * ws->P_mat[i][j];
            sY += e_vis[i] * ws->YJ_mat[i][j];
        }
        eP_v[jj] = sP;
        eY_v[jj] = sY;
    }

    const double ta = 0.55, da = 0.035, dr = 0.20, sp = 0.25;
    const double alpha_a = (2.0 + ta + 1.0 / ta) / 4.0;
    const double cU = (1.0 + da) * (1.0 + ta);
    const double cY_acc = (1.0 + da) * (1.0 + 1.0 / ta) / 4.0;

    double u_dot_YJ0 = dot(u_dir_m, YJ0_m);
    double perp_YJ0_2 = 0.0;
    MODE(i) { double v = YJ0_m[i] - u_dir_m[i] * u_dot_YJ0; perp_YJ0_2 += v * v; }
    double R0 = BJ0 + lam * sqrt(perp_YJ0_2);
    double Rh = BJh + lam * gap;
    double b_scale = w_gate * w_gate * (1.0 + 1.0 / dr) / R;
    double coeff = 1.0 + kappa * C_cross / W_cross[6];

    double cY_B = coeff * b_scale * (lam * lam / 0.40);
    double cY_Q2 = (kappa / W_cross[2]) * (eps * eps);
    double c_nu_Q1 = (kappa / W_cross[1]) * sq(lam * w_gate * m_eta);
    double c_eP_Q5 = (kappa / W_cross[5]) * (0.25 * sq(S - R));

    double diag0 = alpha_a * (1.0 + sp) * BD0 * BD0
                 + coeff * b_scale * (R0 * R0 / 0.21)
                 + (kappa / W_cross[4]) * 0.25 * 1.75 * BJ0 * BJ0;
    double diagH = alpha_a * ((1.0 + 1.0 / sp) * BDh * BDh + (1.0 + 1.0 / da) * UR * UR)
                 + coeff * b_scale * (Rh * Rh / 0.39)
                 + (kappa / W_cross[3]) * sq((zhi + eps) * gap)
                 + (kappa / W_cross[4]) * 0.25 * (1.0 + 1.0 / 0.75) * BJh * BJh;

    double D_scale[mH], inv_sqrt_D[mH];
    D_scale[0] = sw * sw;
    for (int i = 1; i < mH; ++i) D_scale[i] = ap2[i] * rho + 1.0;
    REP(i, mH) inv_sqrt_D[i] = 1.0 / sqrt(D_scale[i]);

    double cr_fac = cr * (1.0 - S);
    REP(i, mH) {
        REP(j, i + 1) {
            const int ii=hid[i],jj=hid[j];
            double sU=ws->U2[ii][jj],sY=ws->Y2[ii][jj],sYJ=jj?sY:ws->YJ2[ii];
            double val = cU * sU + cY_acc * sY + cY_Q2 * sYJ
                       + alpha_a * mu_v[i] * mu_v[j]
                       + c_nu_Q1 * nu_v[i] * nu_v[j]
                       + c_eP_Q5 * eP_v[i] * eP_v[j]
                       - cr_fac * ax_v[i] * ax_v[j];
            if (i > 0 && j > 0) val += cY_B * sY;
            if (i == j) val += (i == 0) ? diag0 : diagH;
            ws->S_mat[i][j] = val;
        }
    }

    double zs[4] = {zlo, zlo, zhi, zhi};
    double es[4] = {ello, elhi, ello, elhi};
    double s_atom = sqrt((1.0 + dr) * coeff / R);
    double s_core = (kappa > 0.0) ? sqrt(kappa / W_cross[0]) : 0.0;
    double m_rs = 1.0 - 0.5 * (R + S);

    double vec[8][mH];
    REP(cidx, 4) {
        double zc = zs[cidx], ec = es[cidx];
        REP(i, mH) {
            double r_i = zc * nu_v[i] + ec * g_v[i];
            double t_i = m_rs * eP_v[i] - ec * eta * nu_v[i] - zc * eY_v[i];
            vec[2 * cidx][i] = s_atom * r_i * inv_sqrt_D[i];
            vec[2 * cidx + 1][i] = s_core * t_i * inv_sqrt_D[i];
        }
    }

    REP(i, mH) {
        double qi = inv_sqrt_D[i];
        REP(j, i + 1) ws->QSQ[i][j] = qi * ws->S_mat[i][j] * inv_sqrt_D[j];
    }

    int lo=0,hi=n_grid-1,best=-1;
    if(n_grid<0){
        // Any one certified grid price is sufficient for the marked test.
        hi=0;
        while(hi+1 < -n_grid && W0*sq(v_grid[hi+1]+.0021-.175)<7.9999)hi++;
        lo=hi;
    }
    while(lo<=hi){
        int mid=lo==0 ? 0 : (lo+hi)/2;
        double v = v_grid[mid];
        REP(i, mH) {
            REP(j, i) ws->M_cand[i][j] = -ws->QSQ[i][j];
            ws->M_cand[i][i] = v - ws->QSQ[i][i];
        }
        if (gc_test(&ws->M_cand[0][0], &ws->fixed_ws[0][0], &vec[0][0], &ws->out_ws[0][0])) {
            best = mid;
            hi = mid - 1;
        } else {
            lo = mid + 1;
        }
    }
    out_min_idx[arm]=best;
    }
    return 1;
}
PUB int eval_batch(const Plan *P,int count,const double *x_modes,const double *W_cross,
    double kappa,double cr,double sw,double rho,const double *v_grid,int n_grid,double *obs,int *idx){
    ThreadWS *ws=(ThreadWS *)malloc(sizeof(ThreadWS));
    if(!ws)return 0;
    REP(i,count){
        double w;
        build_point_ts(P,x_modes+i*n,0,W_cross,kappa,cr,sw,rho,v_grid,n_grid,&w,idx+2*i,ws,obs+12*i);
    }
    free(ws);
    return 1;
}
