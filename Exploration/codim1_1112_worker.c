#define _POSIX_C_SOURCE 200809L

#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>

#define DEG_1112      262144L
#define N_COEFFS_1112 262145L
#define N_PTS_1112    262150L
#define MULT_EXP_1112 131072UL
#define LC_EXP2_1112  174592UL
#define START_D_1112  12UL

static inline ulong red_u128(__uint128_t acc, nmod_t mod) {
    ulong hi = (ulong)(acc >> 64);
    ulong lo = (ulong)acc;
    NMOD_RED(hi, hi, mod);
    ulong res;
    NMOD_RED2(res, hi, lo, mod);
    return res;
}

typedef struct {
    nmod_t mod;
    ulong V_even[4][16][16];
    ulong V_odd[4][16][16];
    ulong M_coeff[4][16];
    ulong binom[16][16];
    nmod_poly_t P_poly, RQ2_poly, RQ2m_poly;
} work_v2_t;

static void work_v2_init(work_v2_t *w, ulong p) {
    nmod_init(&w->mod, p);
    nmod_t mod = w->mod;
    ulong inv2 = (p + 1UL) >> 1;

    memset(w->binom, 0, sizeof(w->binom));
    for (int s = 0; s < 16; s++) {
        w->binom[s][0] = 1;
        for (int j = 1; j <= s; j++) {
            w->binom[s][j] = nmod_add(w->binom[s - 1][j - 1], w->binom[s - 1][j], mod);
        }
    }

    for (int idx = 0; idx < 4; idx++) {
        int d = 2 << idx;
        nmod_mat_t V, Vinv;
        nmod_mat_init(V, d, d, p);
        nmod_mat_init(Vinv, d, d, p);

        for (int r = 0; r < d; r++) {
            ulong k = (ulong)(r + 1);
            ulong z = nmod_mul(k, k, mod);
            ulong zp = 1;
            for (int j = 0; j < d; j++) {
                nmod_mat_entry(V, r, j) = zp;
                zp = nmod_mul(zp, z, mod);
            }
        }
        int ok = nmod_mat_inv(Vinv, V);
        (void)ok;

        for (int r = 0; r < d; r++) {
            ulong k = (ulong)(r + 1);
            ulong inv2k = nmod_mul(inv2, n_invmod(k, p), mod);
            for (int j = 0; j < d; j++) {
                ulong vij = nmod_mat_entry(Vinv, j, r);
                w->V_even[idx][j][r] = nmod_mul(vij, inv2, mod);
                w->V_odd[idx][j][r]  = nmod_mul(vij, inv2k, mod);
            }
        }
        nmod_mat_clear(V);
        nmod_mat_clear(Vinv);

        ulong poly[17];
        memset(poly, 0, sizeof(poly));
        poly[0] = 1;
        for (int k = 1; k <= d; k++) {
            ulong z = nmod_mul((ulong)k, (ulong)k, mod);
            for (int j = k; j >= 1; j--) {
                poly[j] = nmod_sub(poly[j - 1], nmod_mul(poly[j], z, mod), mod);
            }
            poly[0] = nmod_neg(nmod_mul(poly[0], z, mod), mod);
        }
        for (int j = 0; j < d; j++) {
            w->M_coeff[idx][j] = poly[j];
        }
    }

    nmod_poly_init2(w->P_poly, p, 33);
    nmod_poly_init2(w->RQ2_poly, p, 65);
    nmod_poly_init2(w->RQ2m_poly, p, 65);
}

static void work_v2_clear(work_v2_t *w) {
    nmod_poly_clear(w->P_poly);
    nmod_poly_clear(w->RQ2_poly);
    nmod_poly_clear(w->RQ2m_poly);
}

static inline ulong res_monic_quartic(const ulong *P_in, int d, ulong s2, ulong s1, ulong s0, nmod_t mod) {
    ulong p = mod.n;
    ulong rem[17];
    rem[3] = 0;
    for (int i = 0; i <= d; i++) rem[i] = P_in[i];

    for (int i = d; i >= 4; i--) {
        ulong q = rem[i];
        if (q != 0) {
            rem[i - 2] = nmod_add(rem[i - 2], nmod_mul(q, s2, mod), mod);
            rem[i - 3] = nmod_sub(rem[i - 3], nmod_mul(q, s1, mod), mod);
            rem[i - 4] = nmod_add(rem[i - 4], nmod_mul(q, s0, mod), mod);
        }
    }

    ulong m00 = rem[0], m10 = rem[1], m20 = rem[2], m30 = rem[3];

    ulong m01 = nmod_mul(m30, s0, mod);
    ulong m11 = nmod_sub(m00, nmod_mul(m30, s1, mod), mod);
    ulong m21 = nmod_add(m10, nmod_mul(m30, s2, mod), mod);
    ulong m31 = m20;

    ulong m02 = nmod_mul(m31, s0, mod);
    ulong m12 = nmod_sub(m01, nmod_mul(m31, s1, mod), mod);
    ulong m22 = nmod_add(m11, nmod_mul(m31, s2, mod), mod);
    ulong m32 = m21;

    ulong m03 = nmod_mul(m32, s0, mod);
    ulong m13 = nmod_sub(m02, nmod_mul(m32, s1, mod), mod);
    ulong m23 = nmod_add(m12, nmod_mul(m32, s2, mod), mod);
    ulong m33 = m22;

    ulong t01 = red_u128((__uint128_t)m00 * m11 + (__uint128_t)(p - m01) * m10, mod);
    ulong t02 = red_u128((__uint128_t)m00 * m12 + (__uint128_t)(p - m02) * m10, mod);
    ulong t03 = red_u128((__uint128_t)m00 * m13 + (__uint128_t)(p - m03) * m10, mod);
    ulong t12 = red_u128((__uint128_t)m01 * m12 + (__uint128_t)(p - m02) * m11, mod);
    ulong t13 = red_u128((__uint128_t)m01 * m13 + (__uint128_t)(p - m03) * m11, mod);
    ulong t23 = red_u128((__uint128_t)m02 * m13 + (__uint128_t)(p - m03) * m12, mod);

    ulong b01 = red_u128((__uint128_t)m20 * m31 + (__uint128_t)(p - m21) * m30, mod);
    ulong b02 = red_u128((__uint128_t)m20 * m32 + (__uint128_t)(p - m22) * m30, mod);
    ulong b03 = red_u128((__uint128_t)m20 * m33 + (__uint128_t)(p - m23) * m30, mod);
    ulong b12 = red_u128((__uint128_t)m21 * m32 + (__uint128_t)(p - m22) * m31, mod);
    ulong b13 = red_u128((__uint128_t)m21 * m33 + (__uint128_t)(p - m23) * m31, mod);
    ulong b23 = red_u128((__uint128_t)m22 * m33 + (__uint128_t)(p - m23) * m32, mod);

    __uint128_t det = (__uint128_t)t01 * b23
                    + (__uint128_t)(p - t02) * b13
                    + (__uint128_t)t03 * b12
                    + (__uint128_t)t12 * b03
                    + (__uint128_t)(p - t13) * b02
                    + (__uint128_t)t23 * b01;
    return red_u128(det, mod);
}

static int push_via_res4(const ulong *P_in, ulong *P_out, int idx, ulong fourM, ulong c_0, ulong c_2, work_v2_t *w, ulong *rA_out) {
    nmod_t mod = w->mod;
    ulong p = mod.n;
    int d = 2 << idx;

    ulong r0 = 0, r1 = 0;
    for (int j = 0; j <= d; j += 2) {
        if ((j >> 1) & 1) r0 = nmod_sub(r0, P_in[j], mod);
        else              r0 = nmod_add(r0, P_in[j], mod);
    }
    for (int j = 1; j < d; j += 2) {
        if ((j >> 1) & 1) r1 = nmod_sub(r1, P_in[j], mod);
        else              r1 = nmod_add(r1, P_in[j], mod);
    }
    ulong rA = red_u128((__uint128_t)r0 * r0 + (__uint128_t)r1 * r1, mod);
    if (rA == 0) return -1;
    *rA_out = rA;
    ulong inv_rA = n_invmod(rA, p);

    ulong sum_v[16], diff_v[16];
    ulong s1_pos = 0;
    for (int r = 0; r < d; r++) {
        ulong k = (ulong)(r + 1);
        ulong k2 = k * k;
        ulong s2 = nmod_add(k2, c_2, mod);
        ulong s0 = nmod_add(k2, c_0, mod);
        s1_pos = nmod_add(s1_pos, fourM, mod);
        ulong s1_neg = (s1_pos == 0) ? 0 : (p - s1_pos);

        ulong wp = res_monic_quartic(P_in, d, s2, s1_pos, s0, mod);
        ulong wm = res_monic_quartic(P_in, d, s2, s1_neg, s0, mod);
        sum_v[r]  = nmod_add(wp, wm, mod);
        diff_v[r] = nmod_sub(wp, wm, mod);
    }

    for (int j = 0; j < d; j++) {
        __uint128_t acc_e = 0, acc_o = 0;
        const ulong *ve = w->V_even[idx][j];
        const ulong *vo = w->V_odd[idx][j];
        for (int r = 0; r < d; r++) {
            acc_e += (__uint128_t)ve[r] * sum_v[r];
            acc_o += (__uint128_t)vo[r] * diff_v[r];
        }
        ulong e_j = nmod_add(nmod_mul(red_u128(acc_e, mod), inv_rA, mod), w->M_coeff[idx][j], mod);
        ulong o_j = nmod_mul(red_u128(acc_o, mod), inv_rA, mod);
        P_out[2 * j]     = e_j;
        P_out[2 * j + 1] = o_j;
    }
    P_out[2 * d] = 1;
    return 0;
}

static void poly_mul_u128(ulong *out, const ulong *a, int da, const ulong *b, int db, nmod_t mod) {
    int dc = da + db;
    for (int k = 0; k <= dc; k++) {
        int i_lo = (k > db) ? (k - db) : 0;
        int i_hi = (k < da) ? k : da;
        __uint128_t acc = 0;
        for (int i = i_lo; i <= i_hi; i++) {
            acc += (__uint128_t)a[i] * b[k - i];
        }
        out[k] = red_u128(acc, mod);
    }
}

static int back_res_quad_fast(ulong *out, const ulong *G, int g, ulong fourM, ulong c_0, ulong c_2, work_v2_t *w) {
    nmod_t mod = w->mod;
    ulong neg_c0 = nmod_neg(c_0, mod);
    ulong neg_c2 = nmod_neg(c_2, mod);

    ulong u_buf[64], v_buf[64], nu_buf[64], nv_buf[64];
    ulong *u = u_buf, *v = v_buf, *nu = nu_buf, *nv = nv_buf;
    u[0] = G[g];
    v[0] = G[g - 1];
    int du = 0, dv = 0;

    for (int s = 1; s <= g - 1; s++) {
        ulong ck = G[g - 1 - s];
        int d_nu = (dv + 2 > du + 1) ? (dv + 2) : (du + 1);
        for (int i = 0; i <= d_nu; i++) {
            ulong val = (i <= dv) ? v[i] : 0;
            if (i >= 2 && i - 2 <= dv) val = nmod_add(val, v[i - 2], mod);
            if (i >= 1 && i - 1 <= du) val = nmod_add(val, nmod_mul(fourM, u[i - 1], mod), mod);
            nu[i] = val;
        }

        int d_nv = (2 * s > du + 4) ? (2 * s) : (du + 4);
        for (int i = 0; i <= d_nv; i++) {
            ulong val = 0;
            if ((i & 1) == 0 && (i >> 1) <= s) {
                val = nmod_mul(ck, w->binom[s][i >> 1], mod);
            }
            if (i <= du) val = nmod_add(val, nmod_mul(neg_c0, u[i], mod), mod);
            if (i >= 2 && i - 2 <= du) val = nmod_add(val, nmod_mul(neg_c2, u[i - 2], mod), mod);
            if (i >= 4 && i - 4 <= du) val = nmod_add(val, u[i - 4], mod);
            nv[i] = val;
        }

        ulong *tmp = u; u = nu; nu = tmp;
        tmp = v; v = nv; nv = tmp;
        du = d_nu;
        dv = d_nv;
    }

    ulong vv[96], uv[96], uu[96], num[100];
    poly_mul_u128(vv, v, dv, v, dv, mod);
    poly_mul_u128(uv, u, du, v, dv, mod);
    poly_mul_u128(uu, u, du, u, du, mod);

    int d_vv = 2 * dv, d_uv = du + dv, d_uu = 2 * du;
    int d_num = d_vv + 2;
    if (d_uv + 1 > d_num) d_num = d_uv + 1;
    if (d_uu + 4 > d_num) d_num = d_uu + 4;

    for (int i = 0; i <= d_num; i++) {
        ulong val = (i <= d_vv) ? vv[i] : 0;
        if (i >= 2 && i - 2 <= d_vv) val = nmod_add(val, vv[i - 2], mod);
        if (i >= 1 && i - 1 <= d_uv) val = nmod_add(val, nmod_mul(fourM, uv[i - 1], mod), mod);
        if (i <= d_uu)               val = nmod_add(val, nmod_mul(c_0, uu[i], mod), mod);
        if (i >= 2 && i - 2 <= d_uu) val = nmod_add(val, nmod_mul(c_2, uu[i - 2], mod), mod);
        if (i >= 4 && i - 4 <= d_uu) val = nmod_sub(val, uu[i - 4], mod);
        num[i] = val;
    }

    int cur_deg = d_num;
    for (int s = 0; s < g - 1; s++) {
        for (int i = 2; i <= cur_deg; i++) {
            num[i] = nmod_sub(num[i], num[i - 2], mod);
        }
        if (num[cur_deg] != 0 || num[cur_deg - 1] != 0) return -1;
        cur_deg -= 2;
    }
    memcpy(out, num, (size_t)(cur_deg + 1) * sizeof(ulong));
    return cur_deg;
}

static void set_nmod_poly_from_arr(nmod_poly_t poly, const ulong *arr, int deg) {
    nmod_poly_fit_length(poly, deg + 1);
    memcpy(poly->coeffs, arr, (size_t)(deg + 1) * sizeof(ulong));
    poly->length = deg + 1;
    _nmod_poly_normalise(poly);
}

static int eval_1112_point_v2(ulong d_c, ulong exp_s, ulong s2, work_v2_t *w, ulong *val_out) {
    nmod_t mod = w->mod;
    ulong p = mod.n;
    ulong one_p_D = nmod_add(1, d_c, mod);
    ulong one_p_2D = nmod_add(one_p_D, d_c, mod);
    if (d_c == 0 || one_p_D == 0 || one_p_2D == 0) return 0;

    if (n_jacobi((slong)one_p_D, p) != 1) return 0;
    if (n_jacobi((slong)d_c, p) != 1) return 0;

    ulong r1 = n_powmod2_ui_preinv(one_p_D, exp_s, p, mod.ninv);
    if (nmod_mul(r1, r1, mod) != one_p_D) return 0;
    ulong rD = n_powmod2_ui_preinv(d_c, exp_s, p, mod.ninv);
    if (nmod_mul(rD, rD, mod) != d_c) return 0;

    ulong M = n_invmod(r1, p);
    ulong M2 = nmod_mul(M, M, mod);
    ulong denom = nmod_sub(2, M2, mod);
    if (denom == 0) return 0;
    ulong inv_denom = n_invmod(denom, p);
    ulong c1 = nmod_mul(M, rD, mod);

    ulong fourM = nmod_mul(4, M, mod);
    ulong neg4M = nmod_neg(fourM, mod);
    ulong c_0 = nmod_sub(M2, 1, mod);
    ulong c_2 = nmod_add(2, M2, mod);

    ulong prod_v = 1;
    ulong branches[2] = { s2, p - s2 };
    ulong P_a[33], P_b[33];
    ulong Q_plus[5], R_Q1[17], R_Q2[65], R_Q2m[65];

    for (int bi = 0; bi < 2; bi++) {
        ulong r_cur = nmod_mul(branches[bi], M, mod);
        ulong c2 = nmod_mul(nmod_mul(nmod_mul(M, nmod_add(2, r_cur, mod), mod), inv_denom, mod), c1, mod);
        ulong y0 = nmod_sub(r_cur, 1, mod);
        ulong y2 = nmod_mul(y0, y0, mod);

        Q_plus[0] = nmod_add(y2, c_0, mod);
        Q_plus[1] = nmod_mul(neg4M, y0, mod);
        Q_plus[2] = nmod_add(y2, c_2, mod);
        Q_plus[3] = 0;
        Q_plus[4] = p - 1;

        ulong c2_sq = nmod_mul(c2, c2, mod);
        ulong rA0 = nmod_add(1, c2_sq, mod);
        if (rA0 == 0) return 0;
        ulong inv_rA0 = n_invmod(rA0, p);
        ulong b_val = nmod_mul(nmod_mul(neg4M, c2, mod), inv_rA0, mod);
        ulong c2_4 = nmod_mul(c2_sq, c2_sq, mod);
        ulong C_c2 = nmod_sub(nmod_add(c_0, nmod_mul(c_2, c2_sq, mod), mod), c2_4, mod);
        ulong c_val = nmod_mul(C_c2, inv_rA0, mod);

        P_a[0] = c_val;
        P_a[1] = b_val;
        P_a[2] = 1;
        ulong ell = rA0;

        ulong *curP = P_a, *nxtP = P_b;
        for (int idx = 0; idx < 4; idx++) {
            ulong rA_j = 0;
            if (push_via_res4(curP, nxtP, idx, fourM, c_0, c_2, w, &rA_j) != 0) return 0;
            ulong ell2 = nmod_mul(ell, ell, mod);
            ell = nmod_mul(nmod_mul(ell2, ell2, mod), rA_j, mod);
            ulong *tmp = curP; curP = nxtP; nxtP = tmp;
        }

        int d1 = back_res_quad_fast(R_Q1, Q_plus, 4, fourM, c_0, c_2, w);
        if (d1 != 16) return 0;
        int d2 = back_res_quad_fast(R_Q2, R_Q1, 16, fourM, c_0, c_2, w);
        if (d2 != 64) return 0;

        for (int j = 0; j <= 64; j++) {
            R_Q2m[j] = ((j & 1) && R_Q2[j] != 0) ? (p - R_Q2[j]) : R_Q2[j];
        }

        set_nmod_poly_from_arr(w->P_poly, curP, 32);
        set_nmod_poly_from_arr(w->RQ2_poly, R_Q2, 64);
        set_nmod_poly_from_arr(w->RQ2m_poly, R_Q2m, 64);

        ulong r_p = nmod_poly_resultant(w->P_poly, w->RQ2_poly);
        ulong r_m = nmod_poly_resultant(w->P_poly, w->RQ2m_poly);
        ulong ell128 = n_powmod2_ui_preinv(ell, 128UL, p, mod.ninv);
        prod_v = nmod_mul(nmod_mul(nmod_mul(prod_v, ell128, mod), r_p, mod), r_m, mod);
    }

    ulong base = nmod_mul(one_p_D, one_p_2D, mod);
    ulong mult = n_powmod2_ui_preinv(base, MULT_EXP_1112, p, mod.ninv);
    *val_out = nmod_mul(prod_v, mult, mod);
    return 1;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/*
 * Single-prime worker:
 *   0: PASS (all 262,145 normalized coeffs written to out_coeffs)
 *  -1: bad prime, -2: alloc fail, -3: deg mismatch, -4: fresh 5pt fail,
 *  -5: c0 == 0, -6: lc mismatch, -7: not square-free
 */
int solve_prime_1112_v2(uint64_t modp_u64, uint64_t *out_coeffs, double *eval_s_out, double *interp_s_out) {
    ulong p = (ulong)modp_u64;
    if ((p & 7UL) != 7UL || p >= (1UL << 60)) return -1;

    double t0 = now_sec();
    work_v2_t w;
    work_v2_init(&w, p);

    ulong exp_s = (p + 1UL) >> 2;
    ulong s2 = n_powmod2_ui_preinv(2UL, exp_s, p, w.mod.ninv);
    if (nmod_mul(s2, s2, w.mod) != 2UL) {
        work_v2_clear(&w);
        return -1;
    }

    ulong *xs = (ulong *)malloc((size_t)N_PTS_1112 * sizeof(ulong));
    ulong *ys = (ulong *)malloc((size_t)N_PTS_1112 * sizeof(ulong));
    if (!xs || !ys) {
        free(xs);
        free(ys);
        work_v2_clear(&w);
        return -2;
    }

    slong cnt = 0;
    ulong d_c = START_D_1112;
    while (cnt < N_PTS_1112) {
        ulong val = 0;
        if (eval_1112_point_v2(d_c, exp_s, s2, &w, &val)) {
            xs[cnt] = d_c;
            ys[cnt] = val;
            cnt++;
        }
        d_c++;
    }

    ulong fx[5], fy[5];
    int fcnt = 0;
    while (fcnt < 5) {
        ulong val = 0;
        if (eval_1112_point_v2(d_c, exp_s, s2, &w, &val)) {
            fx[fcnt] = d_c;
            fy[fcnt] = val;
            fcnt++;
        }
        d_c++;
    }
    double t_eval = now_sec() - t0;

    double t_ip0 = now_sec();
    nmod_poly_t P_rec, dP, gP;
    nmod_poly_init(P_rec, p);
    nmod_poly_init(dP, p);
    nmod_poly_init(gP, p);

    nmod_poly_interpolate_nmod_vec_fast(P_rec, xs, ys, N_PTS_1112);
    double t_ip = now_sec() - t_ip0;

    free(xs);
    free(ys);

    int rc = 0;
    if (nmod_poly_degree(P_rec) != DEG_1112) {
        rc = -3;
    } else {
        for (int k = 0; k < 5; k++) {
            if (nmod_poly_evaluate_nmod(P_rec, fx[k]) != fy[k]) {
                rc = -4;
                break;
            }
        }
    }

    if (rc == 0) {
        ulong c0 = nmod_poly_get_coeff_ui(P_rec, 0);
        if (c0 == 0) {
            rc = -5;
        } else {
            if (c0 != 1UL) {
                ulong inv_c0 = n_invmod(c0, p);
                nmod_poly_scalar_mul_nmod(P_rec, P_rec, inv_c0);
            }
            ulong expected_lc = n_powmod2_ui_preinv(2UL, LC_EXP2_1112, p, w.mod.ninv);
            if (nmod_poly_get_coeff_ui(P_rec, DEG_1112) != expected_lc) {
                rc = -6;
            } else {
                nmod_poly_derivative(dP, P_rec);
                nmod_poly_gcd(gP, P_rec, dP);
                if (nmod_poly_degree(gP) != 0) {
                    rc = -7;
                } else {
                    for (slong j = 0; j < N_COEFFS_1112; j++) {
                        out_coeffs[j] = (uint64_t)nmod_poly_get_coeff_ui(P_rec, j);
                    }
                }
            }
        }
    }

    nmod_poly_clear(P_rec);
    nmod_poly_clear(dP);
    nmod_poly_clear(gP);
    work_v2_clear(&w);

    if (eval_s_out) *eval_s_out = t_eval;
    if (interp_s_out) *interp_s_out = t_ip;
    return rc;
}

/* -------------------------------------------------------------------------
 * Native C-FLINT balanced-tree multi-CRT (fmpz_comb_t + fmpz_multi_CRT_ui)
 * ------------------------------------------------------------------------- */

typedef struct {
    slong n_primes;
    fmpz_comb_t comb;
    fmpz_comb_temp_t temp;
} crt_ctx_t;

void *crt_ctx_create(const uint64_t *primes_u64, int64_t n_primes) {
    if (n_primes <= 0) return NULL;
    crt_ctx_t *ctx = (crt_ctx_t *)malloc(sizeof(crt_ctx_t));
    if (!ctx) return NULL;
    ulong *primes = (ulong *)malloc((size_t)n_primes * sizeof(ulong));
    if (!primes) {
        free(ctx);
        return NULL;
    }
    for (int64_t i = 0; i < n_primes; i++) primes[i] = (ulong)primes_u64[i];

    ctx->n_primes = (slong)n_primes;
    fmpz_comb_init(ctx->comb, primes, ctx->n_primes);
    fmpz_comb_temp_init(ctx->temp, ctx->comb);
    free(primes);
    return (void *)ctx;
}

void crt_ctx_destroy(void *vctx) {
    if (!vctx) return;
    crt_ctx_t *ctx = (crt_ctx_t *)vctx;
    fmpz_comb_temp_clear(ctx->temp);
    fmpz_comb_clear(ctx->comb);
    free(ctx);
}

char *crt_reconstruct_one_str(void *vctx, const uint64_t *res_u64, int64_t *bits_out) {
    crt_ctx_t *ctx = (crt_ctx_t *)vctx;
    ulong *res = (ulong *)malloc((size_t)ctx->n_primes * sizeof(ulong));
    if (!res) return NULL;
    for (slong i = 0; i < ctx->n_primes; i++) res[i] = (ulong)res_u64[i];

    fmpz_t val;
    fmpz_init(val);
    fmpz_multi_CRT_ui(val, res, ctx->comb, ctx->temp, 1); /* signed centered */
    free(res);

    if (bits_out) *bits_out = (int64_t)fmpz_bits(val);
    char *s = fmpz_get_str(NULL, 10, val);
    fmpz_clear(val);
    return s;
}

void crt_free_str(char *s) {
    if (s) flint_free(s);
}

static int pread_full(int fd, void *buf, size_t nbytes, off_t offset) {
    uint8_t *p = (uint8_t *)buf;
    size_t done = 0;
    while (done < nbytes) {
        ssize_t got = pread(fd, p + done, nbytes - done, offset + (off_t)done);
        if (got <= 0) return -1;
        done += (size_t)got;
    }
    return 0;
}

/*
 * Reconstruct coefficients j0 .. j1-1 from binary checkpoint, verify against
 * n_fresh fresh 60-bit primes in C, and stream JSON array elements to chunk_out_path.
 *
 * fresh_slice_flat layout: fresh_slice_flat[f * (j1 - j0) + k] = coeff_{j0+k} mod fresh_primes[f]
 *
 * Returns:
 *   0 on success
 *  -1 I/O or alloc error
 *  -2 fresh prime mismatch (*mismatch_j_out = j, *mismatch_f_out = f)
 *  -3 c0 != 1 (if j0 == 0)
 *  -4 lc != 2^expected_lc_exp2 (if j1 == expected_n_coeffs)
 */
int crt_reconstruct_chunk_bin(
    void *vctx,
    const char *bin_path,
    int64_t n_records,
    int64_t rec_bytes,
    int64_t header_bytes,
    int64_t j0,
    int64_t j1,
    int64_t expected_n_coeffs,
    int64_t expected_lc_exp2,
    const uint64_t *fresh_primes,
    int n_fresh,
    const uint64_t *fresh_slice_flat,
    const char *chunk_out_path,
    int64_t *max_bits_out,
    int64_t *max_digits_out,
    int64_t *mismatch_j_out,
    int *mismatch_f_out
) {
    crt_ctx_t *ctx = (crt_ctx_t *)vctx;
    int64_t cnt = j1 - j0;
    if (!ctx || cnt <= 0 || n_records != (int64_t)ctx->n_primes) return -1;

    int fd = open(bin_path, O_RDONLY);
    if (fd < 0) return -1;

    uint64_t *row_buf = (uint64_t *)malloc((size_t)cnt * sizeof(uint64_t));
    ulong *cols = (ulong *)malloc((size_t)cnt * (size_t)n_records * sizeof(ulong));
    if (!row_buf || !cols) {
        free(row_buf);
        free(cols);
        close(fd);
        return -1;
    }

    size_t row_bytes = (size_t)cnt * sizeof(uint64_t);
    for (int64_t r = 0; r < n_records; r++) {
        off_t off = (off_t)r * (off_t)rec_bytes + (off_t)header_bytes + (off_t)j0 * 8;
        if (pread_full(fd, row_buf, row_bytes, off) != 0) {
            free(row_buf);
            free(cols);
            close(fd);
            return -1;
        }
        for (int64_t k = 0; k < cnt; k++) {
            cols[(size_t)k * (size_t)n_records + (size_t)r] = (ulong)row_buf[k];
        }
    }
    free(row_buf);
    close(fd);

    FILE *out_fp = fopen(chunk_out_path, "wb");
    if (!out_fp) {
        free(cols);
        return -1;
    }
    setvbuf(out_fp, NULL, _IOFBF, 1 << 20);

    fmpz_t val, expected_lc;
    fmpz_init(val);
    fmpz_init(expected_lc);
    if (j1 == expected_n_coeffs && expected_lc_exp2 >= 0) {
        fmpz_one(expected_lc);
        fmpz_mul_2exp(expected_lc, expected_lc, (ulong)expected_lc_exp2);
    }

    int rc = 0;
    int64_t max_bits = 0, max_digits = 0;
    if (mismatch_j_out) *mismatch_j_out = -1;
    if (mismatch_f_out) *mismatch_f_out = -1;

    for (int64_t k = 0; k < cnt; k++) {
        int64_t j = j0 + k;
        fmpz_multi_CRT_ui(val, &cols[(size_t)k * (size_t)n_records], ctx->comb, ctx->temp, 1);

        if (j == 0 && !fmpz_is_one(val)) {
            rc = -3;
            break;
        }
        if (j == expected_n_coeffs - 1 && expected_lc_exp2 >= 0 && !fmpz_equal(val, expected_lc)) {
            rc = -4;
            break;
        }
        for (int f = 0; f < n_fresh; f++) {
            ulong got = fmpz_fdiv_ui(val, (ulong)fresh_primes[f]);
            ulong want = (ulong)fresh_slice_flat[(size_t)f * (size_t)cnt + (size_t)k];
            if (got != want) {
                if (mismatch_j_out) *mismatch_j_out = j;
                if (mismatch_f_out) *mismatch_f_out = f;
                rc = -2;
                break;
            }
        }
        if (rc != 0) break;

        int64_t bl = (int64_t)fmpz_bits(val);
        if (bl > max_bits) max_bits = bl;

        char *s = fmpz_get_str(NULL, 10, val);
        if (!s) {
            rc = -1;
            break;
        }
        size_t slen = strlen(s);
        int64_t digs = (s[0] == '-') ? (int64_t)(slen - 1) : (int64_t)slen;
        if (digs > max_digits) max_digits = digs;

        if (j > 0) fputc(',', out_fp);
        fputc('"', out_fp);
        if (fwrite(s, 1, slen, out_fp) != slen) {
            flint_free(s);
            rc = -1;
            break;
        }
        fputc('"', out_fp);
        flint_free(s);
    }

    if (fclose(out_fp) != 0 && rc == 0) rc = -1;
    fmpz_clear(val);
    fmpz_clear(expected_lc);
    free(cols);

    if (max_bits_out) *max_bits_out = max_bits;
    if (max_digits_out) *max_digits_out = max_digits;
    return rc;
}
