#ifndef gc_test_h
#define gc_test_h
#include <math.h>
#include <string.h>

/* IEEE binary64, round to nearest, no reassociation or contraction.
 * Inputs must occupy disjoint blocks. M is symmetric, lower half authoritative.
 * Inputs M[117][117], vec[8][117] are read only. Workspace fixed[117][117],
 * out[16][117]. Rows of vec alternate within each of four rank-two corners.
 * 1 proves all four decrements have eigenvalues > 1e-7. 0 is undecided.
 */
static int gc_test(double *gc_M, double *gc_fixed, double *gc_vec, double *gc_out)
{
    const int gc_n = 117;
    const double gc_pad = 1.01e-7;
    double *restrict gc_l = gc_fixed;
    double *restrict gc_rhs = gc_out;
    double *restrict gc_col = gc_out + 8 * gc_n;
    double gc_diag[8], gc_sub[4] = {0};
    for (int gc_i = 0; gc_i < gc_n; ++gc_i) {
        const double gc_d = gc_M[gc_n * gc_i + gc_i];
        if (!(gc_d > gc_pad && gc_d <= 128.0)) return 0;
        memcpy(gc_l + gc_n * gc_i, gc_M + gc_n * gc_i, sizeof(double) * gc_i);
        gc_l[gc_n * gc_i + gc_i] = gc_d - gc_pad;
    }
    memcpy(gc_rhs, gc_vec, sizeof(double) * 8 * gc_n);
    for (int gc_i = 0; gc_i < 8; ++gc_i) gc_diag[gc_i] = 1.0 - gc_pad;
    for (int gc_a = 0; gc_a < gc_n; gc_a += 4) {
        const int gc_bnd = gc_a + 4 < gc_n ? gc_a + 4 : gc_n;
        for (int gc_k = gc_a; gc_k < gc_bnd; ++gc_k) {
            double *gc_slot = gc_col + (gc_k - gc_a) * gc_n;
            const double gc_t = gc_l[gc_n * gc_k + gc_k];
            if (!(gc_t > 0x1p-200 && gc_t <= 128.0)) return 0;
            const double gc_p = sqrt(gc_t);
            const double gc_r = 1.0 / gc_p;
            gc_l[gc_n * gc_k + gc_k] = gc_p;
            for (int gc_i = gc_k + 1; gc_i < gc_n; ++gc_i) {
                double *gc_row = gc_l + gc_n * gc_i;
                const double gc_q = gc_row[gc_k] * gc_r;
                gc_slot[gc_i] = gc_row[gc_k] = gc_q;
                for (int gc_j = gc_k + 1; gc_j <= gc_i && gc_j < gc_bnd; ++gc_j)
                    gc_row[gc_j] -= gc_q * gc_slot[gc_j];
            }
            for (int gc_i = 0; gc_i < 8; ++gc_i) {
                double *gc_row = gc_rhs + gc_n * gc_i;
                const double gc_q = gc_row[gc_k] * gc_r;
                gc_row[gc_k] = gc_q;
                gc_diag[gc_i] -= gc_q * gc_q;
                if (gc_i & 1) gc_sub[gc_i/2] -= gc_q * gc_rhs[(gc_i-1)*gc_n + gc_k];
                for (int gc_j = gc_k + 1; gc_j < gc_bnd; ++gc_j)
                    gc_row[gc_j] -= gc_q * gc_slot[gc_j];
            }
        }
        if (gc_bnd == gc_n) break;
        for (int gc_i = gc_bnd; gc_i < gc_n + 8; ++gc_i) {
            double *gc_row = gc_i < gc_n ? gc_l + gc_n * gc_i : gc_rhs + gc_n * (gc_i - gc_n);
            const int gc_end = gc_i < gc_n ? gc_i+1 : gc_n;
            const double gc_q0 = gc_row[gc_a];
            const double gc_q1 = gc_row[gc_a + 1];
            const double gc_q2 = gc_row[gc_a + 2];
            const double gc_q3 = gc_row[gc_a + 3];
            for (int gc_j = gc_bnd; gc_j < gc_end; ++gc_j) {
                double gc_x = gc_row[gc_j];
                gc_x -= gc_q0 * gc_col[gc_j];
                gc_x -= gc_q1 * gc_col[gc_j + gc_n];
                gc_x -= gc_q2 * gc_col[gc_j + 2 * gc_n];
                gc_x -= gc_q3 * gc_col[gc_j + 3 * gc_n];
                gc_row[gc_j] = gc_x;
            }
        }
    }
    for (int gc_i = 0; gc_i < 4; ++gc_i) {
        const double gc_t = gc_diag[2*gc_i];
        if (!(gc_t > 0x1p-200 && gc_t <= 1.0)) return 0;
        const double gc_b = gc_sub[gc_i] / sqrt(gc_t);
        const double gc_z = gc_diag[2*gc_i+1] - gc_b * gc_b;
        if (!(gc_z > 0x1p-200 && gc_z <= 1.0)) return 0;
    }
    return 1;
}
#endif
