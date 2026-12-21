#define _POSIX_C_SOURCE 200809L

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#include <flint/flint.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

#define DEG_1213_EXP  1048064L
#define MULT_EXP_1213 524288UL
#define LC_EXP2_1213  699904UL
#define START_D_1213  12UL
#define MAX_ROOTS_LOG 32

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline ulong red_u128(__uint128_t acc, nmod_t mod) {
    ulong hi = (ulong)(acc >> 64);
    ulong lo = (ulong)acc;
    NMOD_RED(hi, hi, mod);
    ulong res;
    NMOD_RED2(res, hi, lo, mod);
    return res;
}

/* -------------------------------------------------------------------------
 * Compact F_{p^2} = F_p[alpha]/(alpha^2 - 2) arithmetic for p == 3, 5 mod 8
 * ------------------------------------------------------------------------- */
typedef struct {
    ulong a;
    ulong b;
} fp2_t;

static inline int fp2_is_zero(fp2_t x) {
    return (x.a == 0UL && x.b == 0UL);
}

static inline fp2_t fp2_add(fp2_t x, fp2_t y, nmod_t mod) {
    fp2_t r = { nmod_add(x.a, y.a, mod), nmod_add(x.b, y.b, mod) };
    return r;
}

static inline fp2_t fp2_sub(fp2_t x, fp2_t y, nmod_t mod) {
    fp2_t r = { nmod_sub(x.a, y.a, mod), nmod_sub(x.b, y.b, mod) };
    return r;
}

static inline fp2_t fp2_neg(fp2_t x, nmod_t mod) {
    fp2_t r = { nmod_neg(x.a, mod), nmod_neg(x.b, mod) };
    return r;
}

static inline fp2_t fp2_mul_sc(fp2_t x, ulong s, nmod_t mod) {
    fp2_t r = { nmod_mul(x.a, s, mod), nmod_mul(x.b, s, mod) };
    return r;
}

static inline fp2_t fp2_mul(fp2_t x, fp2_t y, nmod_t mod) {
    __uint128_t aa = (__uint128_t)x.a * y.a;
    __uint128_t bb = (__uint128_t)x.b * y.b;
    __uint128_t ab = (__uint128_t)x.a * y.b + (__uint128_t)x.b * y.a;
    fp2_t r = { red_u128(aa + bb + bb, mod), red_u128(ab, mod) };
    return r;
}

static inline ulong fp2_norm(fp2_t x, nmod_t mod) {
    ulong a2 = nmod_mul(x.a, x.a, mod);
    ulong b2 = nmod_mul(x.b, x.b, mod);
    return nmod_sub(a2, nmod_add(b2, b2, mod), mod);
}

static inline fp2_t fp2_inv(fp2_t x, nmod_t mod, int *ok) {
    ulong nm = fp2_norm(x, mod);
    if (nm == 0UL) {
        *ok = 0;
        fp2_t z = { 0, 0 };
        return z;
    }
    ulong inv_nm = n_invmod(nm, mod.n);
    *ok = 1;
    fp2_t r = { nmod_mul(x.a, inv_nm, mod), nmod_neg(nmod_mul(x.b, inv_nm, mod), mod) };
    return r;
}

static inline fp2_t fp2_pow_ui(fp2_t base, ulong e, nmod_t mod) {
    fp2_t res = { 1, 0 };
    fp2_t cur = base;
    while (e > 0UL) {
        if (e & 1UL) res = fp2_mul(res, cur, mod);
        e >>= 1;
        if (e > 0UL) cur = fp2_mul(cur, cur, mod);
    }
    return res;
}

/* -------------------------------------------------------------------------
 * Shared per-prime tables & thread-local FLINT scratch
 * ------------------------------------------------------------------------- */
typedef struct {
    nmod_t mod;
    int p_mod8;
    ulong exp_s;
    ulong s2;      /* sqrt(2) mod p when p == 7 mod 8 */
    ulong sqrt_m1; /* sqrt(-1) mod p when p == 5 mod 8 */
    ulong V_even[5][32][32];
    ulong V_odd[5][32][32];
    ulong M_coeff[5][32];
    ulong binom[16][16];
} shared_1213_t;

typedef struct {
    nmod_poly_t P_poly, RQ2_poly, RQ2m_poly;
} thread_1213_t;

static int shared_1213_init(shared_1213_t *sh, ulong p) {
    memset(sh, 0, sizeof(*sh));
    nmod_init(&sh->mod, p);
    nmod_t mod = sh->mod;
    ulong inv2 = (p + 1UL) >> 1;
    sh->p_mod8 = (int)(p & 7UL);

    if (sh->p_mod8 == 7) {
        sh->exp_s = (p + 1UL) >> 2;
        sh->s2 = n_powmod2_ui_preinv(2UL, sh->exp_s, p, mod.ninv);
        if (nmod_mul(sh->s2, sh->s2, mod) != 2UL) return -1;
    } else if (sh->p_mod8 == 3) {
        sh->exp_s = (p + 1UL) >> 2;
        if (n_jacobi(2L, p) != -1) return -1;
    } else if (sh->p_mod8 == 5) {
        sh->exp_s = (p + 3UL) >> 3;
        sh->sqrt_m1 = n_powmod2_ui_preinv(2UL, (p - 1UL) >> 2, p, mod.ninv);
        if (nmod_mul(sh->sqrt_m1, sh->sqrt_m1, mod) != p - 1UL) return -1;
        if (n_jacobi(2L, p) != -1) return -1;
    } else {
        return -1;
    }

    for (int s = 0; s < 16; s++) {
        sh->binom[s][0] = 1;
        for (int j = 1; j <= s; j++) {
            sh->binom[s][j] = nmod_add(sh->binom[s - 1][j - 1], sh->binom[s - 1][j], mod);
        }
    }

    for (int idx = 0; idx < 5; idx++) {
        int d = 2 << idx; /* 2, 4, 8, 16, 32 */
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
        if (!ok) {
            nmod_mat_clear(V);
            nmod_mat_clear(Vinv);
            return -1;
        }

        for (int r = 0; r < d; r++) {
            ulong k = (ulong)(r + 1);
            ulong inv2k = nmod_mul(inv2, n_invmod(k, p), mod);
            for (int j = 0; j < d; j++) {
                ulong vij = nmod_mat_entry(Vinv, j, r);
                sh->V_even[idx][j][r] = nmod_mul(vij, inv2, mod);
                sh->V_odd[idx][j][r]  = nmod_mul(vij, inv2k, mod);
            }
        }
        nmod_mat_clear(V);
        nmod_mat_clear(Vinv);

        ulong poly[33];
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
            sh->M_coeff[idx][j] = poly[j];
        }
    }
    return 0;
}

static inline int sqrt_mod_p(ulong x, const shared_1213_t *sh, ulong *out) {
    nmod_t mod = sh->mod;
    ulong p = mod.n;
    ulong r = n_powmod2_ui_preinv(x, sh->exp_s, p, mod.ninv);
    ulong r2 = nmod_mul(r, r, mod);
    if (r2 == x) {
        *out = r;
        return 1;
    }
    if (sh->p_mod8 == 5 && r2 == nmod_neg(x, mod)) {
        *out = nmod_mul(r, sh->sqrt_m1, mod);
        return 1;
    }
    return 0;
}

static void thread_1213_init(thread_1213_t *th, ulong p) {
    nmod_poly_init2(th->P_poly, p, 65);
    nmod_poly_init2(th->RQ2_poly, p, 65);
    nmod_poly_init2(th->RQ2m_poly, p, 65);
}

static void thread_1213_clear(thread_1213_t *th) {
    nmod_poly_clear(th->P_poly);
    nmod_poly_clear(th->RQ2_poly);
    nmod_poly_clear(th->RQ2m_poly);
}

/* -------------------------------------------------------------------------
 * F_p evaluator (p == 7 mod 8, two conjugate F_p branches)
 * ------------------------------------------------------------------------- */
static inline ulong res_monic_quartic_fp(const ulong *P_in, int d, ulong s2, ulong s1, ulong s0, nmod_t mod) {
    ulong p = mod.n;
    ulong rem[33];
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

static int push_via_res4_fp(const ulong *P_in, ulong *P_out, int idx, ulong fourM, ulong c_0, ulong c_2, const shared_1213_t *sh, ulong *rA_out) {
    nmod_t mod = sh->mod;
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

    ulong sum_v[32], diff_v[32];
    ulong s1_pos = 0;
    for (int r = 0; r < d; r++) {
        ulong k = (ulong)(r + 1);
        ulong k2 = k * k;
        ulong s2 = nmod_add(k2, c_2, mod);
        ulong s0 = nmod_add(k2, c_0, mod);
        s1_pos = nmod_add(s1_pos, fourM, mod);
        ulong s1_neg = (s1_pos == 0) ? 0 : (p - s1_pos);

        ulong wp = res_monic_quartic_fp(P_in, d, s2, s1_pos, s0, mod);
        ulong wm = res_monic_quartic_fp(P_in, d, s2, s1_neg, s0, mod);
        sum_v[r]  = nmod_add(wp, wm, mod);
        diff_v[r] = nmod_sub(wp, wm, mod);
    }

    for (int j = 0; j < d; j++) {
        __uint128_t acc_e = 0, acc_o = 0;
        const ulong *ve = sh->V_even[idx][j];
        const ulong *vo = sh->V_odd[idx][j];
        for (int r = 0; r < d; r++) {
            acc_e += (__uint128_t)ve[r] * sum_v[r];
            acc_o += (__uint128_t)vo[r] * diff_v[r];
        }
        ulong e_j = nmod_add(nmod_mul(red_u128(acc_e, mod), inv_rA, mod), sh->M_coeff[idx][j], mod);
        ulong o_j = nmod_mul(red_u128(acc_o, mod), inv_rA, mod);
        P_out[2 * j]     = e_j;
        P_out[2 * j + 1] = o_j;
    }
    P_out[2 * d] = 1;
    return 0;
}

static void poly_mul_fp(ulong *out, const ulong *a, int da, const ulong *b, int db, nmod_t mod) {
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

static int back_res_quad_fast_fp(ulong *out, const ulong *G, int g, ulong fourM, ulong c_0, ulong c_2, const shared_1213_t *sh) {
    nmod_t mod = sh->mod;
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
                val = nmod_mul(ck, sh->binom[s][i >> 1], mod);
            }
            if (i <= du)               val = nmod_add(val, nmod_mul(neg_c0, u[i], mod), mod);
            if (i >= 2 && i - 2 <= du) val = nmod_add(val, nmod_mul(neg_c2, u[i - 2], mod), mod);
            if (i >= 4 && i - 4 <= du) val = nmod_add(val, u[i - 4], mod);
            nv[i] = val;
        }

        ulong *tmp = u; u = nu; nu = tmp;
        tmp = v; v = nv; nv = tmp;
        du = d_nu;
        dv = d_nv;
    }

    ulong vv[128], uv[128], uu[128], num[128];
    poly_mul_fp(vv, v, dv, v, dv, mod);
    poly_mul_fp(uv, u, du, v, dv, mod);
    poly_mul_fp(uu, u, du, u, du, mod);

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

static int eval_1213_point_fp(ulong d_c, const shared_1213_t *sh, thread_1213_t *th, ulong *val_out) {
    nmod_t mod = sh->mod;
    ulong p = mod.n;
    ulong one_p_D = nmod_add(1, d_c, mod);
    ulong one_p_2D = nmod_add(one_p_D, d_c, mod);
    if (d_c == 0 || one_p_D == 0 || one_p_2D == 0) return 0;

    ulong r1 = 0, rD = 0;
    if (!sqrt_mod_p(one_p_D, sh, &r1)) return 0;
    if (!sqrt_mod_p(d_c, sh, &rD)) return 0;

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
    ulong branches[2] = { sh->s2, p - sh->s2 };
    ulong P_a[65], P_b[65];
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
        for (int idx = 0; idx < 5; idx++) {
            ulong rA_j = 0;
            if (push_via_res4_fp(curP, nxtP, idx, fourM, c_0, c_2, sh, &rA_j) != 0) return 0;
            ulong ell2 = nmod_mul(ell, ell, mod);
            ell = nmod_mul(nmod_mul(ell2, ell2, mod), rA_j, mod);
            ulong *tmp = curP; curP = nxtP; nxtP = tmp;
        }

        int d1 = back_res_quad_fast_fp(R_Q1, Q_plus, 4, fourM, c_0, c_2, sh);
        if (d1 != 16) return 0;
        int d2 = back_res_quad_fast_fp(R_Q2, R_Q1, 16, fourM, c_0, c_2, sh);
        if (d2 != 64 || R_Q2[64] == 0) return 0;

        for (int j = 0; j <= 64; j++) {
            R_Q2m[j] = ((j & 1) && R_Q2[j] != 0) ? (p - R_Q2[j]) : R_Q2[j];
        }

        set_nmod_poly_from_arr(th->P_poly, curP, 64);
        set_nmod_poly_from_arr(th->RQ2_poly, R_Q2, 64);
        set_nmod_poly_from_arr(th->RQ2m_poly, R_Q2m, 64);

        ulong r_p = nmod_poly_resultant(th->P_poly, th->RQ2_poly);
        ulong r_m = nmod_poly_resultant(th->P_poly, th->RQ2m_poly);
        ulong ell128 = n_powmod2_ui_preinv(ell, 128UL, p, mod.ninv);
        prod_v = nmod_mul(nmod_mul(nmod_mul(prod_v, ell128, mod), r_p, mod), r_m, mod);
    }

    ulong base = nmod_mul(one_p_D, one_p_2D, mod);
    ulong mult = n_powmod2_ui_preinv(base, MULT_EXP_1213, p, mod.ninv);
    *val_out = nmod_mul(prod_v, mult, mod);
    return 1;
}

/* -------------------------------------------------------------------------
 * F_{p^2} = F_p(sqrt(2)) single-branch norm evaluator (p == 3, 5 mod 8)
 * ------------------------------------------------------------------------- */
static inline fp2_t fp2_det2(fp2_t a, fp2_t b, fp2_t c, fp2_t d, nmod_t mod) {
    return fp2_sub(fp2_mul(a, d, mod), fp2_mul(b, c, mod), mod);
}

static inline fp2_t res_monic_quartic_fp2(const fp2_t *P_in, int d, ulong s2, ulong s1, ulong s0, nmod_t mod) {
    ulong ra[33], rb[33];
    ra[3] = 0; rb[3] = 0;
    for (int i = 0; i <= d; i++) {
        ra[i] = P_in[i].a;
        rb[i] = P_in[i].b;
    }

    for (int i = d; i >= 4; i--) {
        ulong qa = ra[i], qb = rb[i];
        if (qa != 0) {
            ra[i - 2] = nmod_add(ra[i - 2], nmod_mul(qa, s2, mod), mod);
            ra[i - 3] = nmod_sub(ra[i - 3], nmod_mul(qa, s1, mod), mod);
            ra[i - 4] = nmod_add(ra[i - 4], nmod_mul(qa, s0, mod), mod);
        }
        if (qb != 0) {
            rb[i - 2] = nmod_add(rb[i - 2], nmod_mul(qb, s2, mod), mod);
            rb[i - 3] = nmod_sub(rb[i - 3], nmod_mul(qb, s1, mod), mod);
            rb[i - 4] = nmod_add(rb[i - 4], nmod_mul(qb, s0, mod), mod);
        }
    }

    fp2_t m00 = { ra[0], rb[0] }, m10 = { ra[1], rb[1] }, m20 = { ra[2], rb[2] }, m30 = { ra[3], rb[3] };

    fp2_t m01 = fp2_mul_sc(m30, s0, mod);
    fp2_t m11 = fp2_sub(m00, fp2_mul_sc(m30, s1, mod), mod);
    fp2_t m21 = fp2_add(m10, fp2_mul_sc(m30, s2, mod), mod);
    fp2_t m31 = m20;

    fp2_t m02 = fp2_mul_sc(m31, s0, mod);
    fp2_t m12 = fp2_sub(m01, fp2_mul_sc(m31, s1, mod), mod);
    fp2_t m22 = fp2_add(m11, fp2_mul_sc(m31, s2, mod), mod);
    fp2_t m32 = m21;

    fp2_t m03 = fp2_mul_sc(m32, s0, mod);
    fp2_t m13 = fp2_sub(m02, fp2_mul_sc(m32, s1, mod), mod);
    fp2_t m23 = fp2_add(m12, fp2_mul_sc(m32, s2, mod), mod);
    fp2_t m33 = m22;

    fp2_t t01 = fp2_det2(m00, m01, m10, m11, mod);
    fp2_t t02 = fp2_det2(m00, m02, m10, m12, mod);
    fp2_t t03 = fp2_det2(m00, m03, m10, m13, mod);
    fp2_t t12 = fp2_det2(m01, m02, m11, m12, mod);
    fp2_t t13 = fp2_det2(m01, m03, m11, m13, mod);
    fp2_t t23 = fp2_det2(m02, m03, m12, m13, mod);

    fp2_t b01 = fp2_det2(m20, m21, m30, m31, mod);
    fp2_t b02 = fp2_det2(m20, m22, m30, m32, mod);
    fp2_t b03 = fp2_det2(m20, m23, m30, m33, mod);
    fp2_t b12 = fp2_det2(m21, m22, m31, m32, mod);
    fp2_t b13 = fp2_det2(m21, m23, m31, m33, mod);
    fp2_t b23 = fp2_det2(m22, m23, m32, m33, mod);

    fp2_t pos = fp2_add(
        fp2_add(fp2_mul(t01, b23, mod), fp2_mul(t03, b12, mod), mod),
        fp2_add(fp2_mul(t12, b03, mod), fp2_mul(t23, b01, mod), mod),
        mod
    );
    fp2_t neg = fp2_add(fp2_mul(t02, b13, mod), fp2_mul(t13, b02, mod), mod);
    return fp2_sub(pos, neg, mod);
}

static int push_via_res4_fp2(const fp2_t *P_in, fp2_t *P_out, int idx, ulong fourM, ulong c_0, ulong c_2, const shared_1213_t *sh, fp2_t *rA_out) {
    nmod_t mod = sh->mod;
    ulong p = mod.n;
    int d = 2 << idx;

    fp2_t r0 = { 0, 0 }, r1 = { 0, 0 };
    for (int j = 0; j <= d; j += 2) {
        if ((j >> 1) & 1) r0 = fp2_sub(r0, P_in[j], mod);
        else              r0 = fp2_add(r0, P_in[j], mod);
    }
    for (int j = 1; j < d; j += 2) {
        if ((j >> 1) & 1) r1 = fp2_sub(r1, P_in[j], mod);
        else              r1 = fp2_add(r1, P_in[j], mod);
    }
    fp2_t rA = fp2_add(fp2_mul(r0, r0, mod), fp2_mul(r1, r1, mod), mod);
    int inv_ok = 0;
    fp2_t inv_rA = fp2_inv(rA, mod, &inv_ok);
    if (!inv_ok) return -1;
    *rA_out = rA;

    fp2_t sum_v[32], diff_v[32];
    ulong s1_pos = 0;
    for (int r = 0; r < d; r++) {
        ulong k = (ulong)(r + 1);
        ulong k2 = k * k;
        ulong s2 = nmod_add(k2, c_2, mod);
        ulong s0 = nmod_add(k2, c_0, mod);
        s1_pos = nmod_add(s1_pos, fourM, mod);
        ulong s1_neg = (s1_pos == 0) ? 0 : (p - s1_pos);

        fp2_t wp = res_monic_quartic_fp2(P_in, d, s2, s1_pos, s0, mod);
        fp2_t wm = res_monic_quartic_fp2(P_in, d, s2, s1_neg, s0, mod);
        sum_v[r]  = fp2_add(wp, wm, mod);
        diff_v[r] = fp2_sub(wp, wm, mod);
    }

    for (int j = 0; j < d; j++) {
        __uint128_t acc_ea = 0, acc_eb = 0, acc_oa = 0, acc_ob = 0;
        const ulong *ve = sh->V_even[idx][j];
        const ulong *vo = sh->V_odd[idx][j];
        for (int r = 0; r < d; r++) {
            acc_ea += (__uint128_t)ve[r] * sum_v[r].a;
            acc_eb += (__uint128_t)ve[r] * sum_v[r].b;
            acc_oa += (__uint128_t)vo[r] * diff_v[r].a;
            acc_ob += (__uint128_t)vo[r] * diff_v[r].b;
        }
        fp2_t e_raw = { red_u128(acc_ea, mod), red_u128(acc_eb, mod) };
        fp2_t o_raw = { red_u128(acc_oa, mod), red_u128(acc_ob, mod) };
        fp2_t e_j = fp2_mul(e_raw, inv_rA, mod);
        e_j.a = nmod_add(e_j.a, sh->M_coeff[idx][j], mod);
        fp2_t o_j = fp2_mul(o_raw, inv_rA, mod);
        P_out[2 * j]     = e_j;
        P_out[2 * j + 1] = o_j;
    }
    P_out[2 * d] = (fp2_t){ 1, 0 };
    return 0;
}

static void poly_mul_fp2(fp2_t *out, const fp2_t *a, int da, const fp2_t *b, int db, nmod_t mod) {
    int dc = da + db;
    for (int k = 0; k <= dc; k++) {
        int i_lo = (k > db) ? (k - db) : 0;
        int i_hi = (k < da) ? k : da;
        __uint128_t aa = 0, bb = 0, ab = 0, ba = 0;
        for (int i = i_lo; i <= i_hi; i++) {
            int j = k - i;
            aa += (__uint128_t)a[i].a * b[j].a;
            bb += (__uint128_t)a[i].b * b[j].b;
            ab += (__uint128_t)a[i].a * b[j].b;
            ba += (__uint128_t)a[i].b * b[j].a;
        }
        ulong r_aa = red_u128(aa, mod);
        ulong r_bb = red_u128(bb, mod);
        ulong r_ab = red_u128(ab, mod);
        ulong r_ba = red_u128(ba, mod);
        out[k].a = nmod_add(r_aa, nmod_add(r_bb, r_bb, mod), mod);
        out[k].b = nmod_add(r_ab, r_ba, mod);
    }
}

static int back_res_quad_fast_fp2(fp2_t *out, const fp2_t *G, int g, ulong fourM, ulong c_0, ulong c_2, const shared_1213_t *sh) {
    nmod_t mod = sh->mod;
    ulong neg_c0 = nmod_neg(c_0, mod);
    ulong neg_c2 = nmod_neg(c_2, mod);

    fp2_t u_buf[64], v_buf[64], nu_buf[64], nv_buf[64];
    fp2_t *u = u_buf, *v = v_buf, *nu = nu_buf, *nv = nv_buf;
    u[0] = G[g];
    v[0] = G[g - 1];
    int du = 0, dv = 0;

    for (int s = 1; s <= g - 1; s++) {
        fp2_t ck = G[g - 1 - s];
        int d_nu = (dv + 2 > du + 1) ? (dv + 2) : (du + 1);
        for (int i = 0; i <= d_nu; i++) {
            fp2_t val = (i <= dv) ? v[i] : (fp2_t){ 0, 0 };
            if (i >= 2 && i - 2 <= dv) val = fp2_add(val, v[i - 2], mod);
            if (i >= 1 && i - 1 <= du) val = fp2_add(val, fp2_mul_sc(u[i - 1], fourM, mod), mod);
            nu[i] = val;
        }

        int d_nv = (2 * s > du + 4) ? (2 * s) : (du + 4);
        for (int i = 0; i <= d_nv; i++) {
            fp2_t val = { 0, 0 };
            if ((i & 1) == 0 && (i >> 1) <= s) {
                val = fp2_mul_sc(ck, sh->binom[s][i >> 1], mod);
            }
            if (i <= du)               val = fp2_add(val, fp2_mul_sc(u[i], neg_c0, mod), mod);
            if (i >= 2 && i - 2 <= du) val = fp2_add(val, fp2_mul_sc(u[i - 2], neg_c2, mod), mod);
            if (i >= 4 && i - 4 <= du) val = fp2_add(val, u[i - 4], mod);
            nv[i] = val;
        }

        fp2_t *tmp = u; u = nu; nu = tmp;
        tmp = v; v = nv; nv = tmp;
        du = d_nu;
        dv = d_nv;
    }

    fp2_t vv[128], uv[128], uu[128], num[128];
    poly_mul_fp2(vv, v, dv, v, dv, mod);
    poly_mul_fp2(uv, u, du, v, dv, mod);
    poly_mul_fp2(uu, u, du, u, du, mod);

    int d_vv = 2 * dv, d_uv = du + dv, d_uu = 2 * du;
    int d_num = d_vv + 2;
    if (d_uv + 1 > d_num) d_num = d_uv + 1;
    if (d_uu + 4 > d_num) d_num = d_uu + 4;

    for (int i = 0; i <= d_num; i++) {
        fp2_t val = (i <= d_vv) ? vv[i] : (fp2_t){ 0, 0 };
        if (i >= 2 && i - 2 <= d_vv) val = fp2_add(val, vv[i - 2], mod);
        if (i >= 1 && i - 1 <= d_uv) val = fp2_add(val, fp2_mul_sc(uv[i - 1], fourM, mod), mod);
        if (i <= d_uu)               val = fp2_add(val, fp2_mul_sc(uu[i], c_0, mod), mod);
        if (i >= 2 && i - 2 <= d_uu) val = fp2_add(val, fp2_mul_sc(uu[i - 2], c_2, mod), mod);
        if (i >= 4 && i - 4 <= d_uu) val = fp2_sub(val, uu[i - 4], mod);
        num[i] = val;
    }

    int cur_deg = d_num;
    for (int s = 0; s < g - 1; s++) {
        for (int i = 2; i <= cur_deg; i++) {
            num[i] = fp2_sub(num[i], num[i - 2], mod);
        }
        if (!fp2_is_zero(num[cur_deg]) || !fp2_is_zero(num[cur_deg - 1])) return -1;
        cur_deg -= 2;
    }
    memcpy(out, num, (size_t)(cur_deg + 1) * sizeof(fp2_t));
    return cur_deg;
}

static fp2_t resultant_fp2(const fp2_t *A_in, int da, const fp2_t *B_in, int db, nmod_t mod) {
    fp2_t A_buf[65], B_buf[65];
    memcpy(A_buf, A_in, (size_t)(da + 1) * sizeof(fp2_t));
    memcpy(B_buf, B_in, (size_t)(db + 1) * sizeof(fp2_t));
    fp2_t *A = A_buf, *B = B_buf;

    while (da >= 0 && fp2_is_zero(A[da])) da--;
    while (db >= 0 && fp2_is_zero(B[db])) db--;
    if (da < 0 || db < 0) return (fp2_t){ 0, 0 };

    fp2_t res = { 1, 0 };
    while (db > 0) {
        int ok = 0;
        fp2_t lcB = B[db];
        fp2_t inv_lcB = fp2_inv(lcB, mod, &ok);
        if (!ok) return (fp2_t){ 0, 0 };

        for (int i = da; i >= db; i--) {
            if (!fp2_is_zero(A[i])) {
                fp2_t q = fp2_mul(A[i], inv_lcB, mod);
                A[i] = (fp2_t){ 0, 0 };
                int shift = i - db;
                for (int j = 0; j < db; j++) {
                    A[shift + j] = fp2_sub(A[shift + j], fp2_mul(q, B[j], mod), mod);
                }
            }
        }
        int dr = db - 1;
        while (dr >= 0 && fp2_is_zero(A[dr])) dr--;
        if (dr < 0) return (fp2_t){ 0, 0 };

        if ((da & 1) && (db & 1)) {
            res = fp2_neg(res, mod);
        }
        res = fp2_mul(res, fp2_pow_ui(lcB, (ulong)(da - dr), mod), mod);

        fp2_t *tmp = A; A = B; B = tmp;
        da = db;
        db = dr;
    }
    res = fp2_mul(res, fp2_pow_ui(B[0], (ulong)da, mod), mod);
    return res;
}

static int eval_1213_point_fp2(ulong d_c, const shared_1213_t *sh, ulong *val_out) {
    nmod_t mod = sh->mod;
    ulong p = mod.n;
    ulong one_p_D = nmod_add(1, d_c, mod);
    ulong one_p_2D = nmod_add(one_p_D, d_c, mod);
    if (d_c == 0 || one_p_D == 0 || one_p_2D == 0) return 0;

    ulong r1 = 0, rD = 0;
    if (!sqrt_mod_p(one_p_D, sh, &r1)) return 0;
    if (!sqrt_mod_p(d_c, sh, &rD)) return 0;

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

    /* Single branch s2 = +sqrt(2); conjugate branch is Frobenius image -> norm */
    ulong fac = nmod_mul(nmod_mul(M, inv_denom, mod), c1, mod);
    fp2_t c2 = { nmod_mul(2, fac, mod), nmod_mul(M, fac, mod) };
    fp2_t y0 = { p - 1UL, M };
    fp2_t y2 = fp2_mul(y0, y0, mod);

    fp2_t Q_plus[5];
    Q_plus[0] = (fp2_t){ nmod_add(y2.a, c_0, mod), y2.b };
    Q_plus[1] = fp2_mul_sc(y0, neg4M, mod);
    Q_plus[2] = (fp2_t){ nmod_add(y2.a, c_2, mod), y2.b };
    Q_plus[3] = (fp2_t){ 0, 0 };
    Q_plus[4] = (fp2_t){ p - 1UL, 0 };

    fp2_t c2_sq = fp2_mul(c2, c2, mod);
    fp2_t rA0 = { nmod_add(1, c2_sq.a, mod), c2_sq.b };
    int inv_ok = 0;
    fp2_t inv_rA0 = fp2_inv(rA0, mod, &inv_ok);
    if (!inv_ok) return 0;
    fp2_t b_val = fp2_mul(fp2_mul_sc(c2, neg4M, mod), inv_rA0, mod);
    fp2_t c2_4 = fp2_mul(c2_sq, c2_sq, mod);
    fp2_t C_c2 = fp2_sub((fp2_t){ nmod_add(c_0, nmod_mul(c_2, c2_sq.a, mod), mod),
                                  nmod_mul(c_2, c2_sq.b, mod) }, c2_4, mod);
    fp2_t c_val = fp2_mul(C_c2, inv_rA0, mod);

    fp2_t P_a[65], P_b[65];
    P_a[0] = c_val;
    P_a[1] = b_val;
    P_a[2] = (fp2_t){ 1, 0 };
    fp2_t ell = rA0;

    fp2_t *curP = P_a, *nxtP = P_b;
    for (int idx = 0; idx < 5; idx++) {
        fp2_t rA_j = { 0, 0 };
        if (push_via_res4_fp2(curP, nxtP, idx, fourM, c_0, c_2, sh, &rA_j) != 0) return 0;
        fp2_t ell2 = fp2_mul(ell, ell, mod);
        ell = fp2_mul(fp2_mul(ell2, ell2, mod), rA_j, mod);
        fp2_t *tmp = curP; curP = nxtP; nxtP = tmp;
    }

    fp2_t R_Q1[17], R_Q2[65], R_Q2m[65];
    int d1 = back_res_quad_fast_fp2(R_Q1, Q_plus, 4, fourM, c_0, c_2, sh);
    if (d1 != 16) return 0;
    int d2 = back_res_quad_fast_fp2(R_Q2, R_Q1, 16, fourM, c_0, c_2, sh);
    if (d2 != 64 || fp2_is_zero(R_Q2[64])) return 0;

    for (int j = 0; j <= 64; j++) {
        R_Q2m[j] = (j & 1) ? fp2_neg(R_Q2[j], mod) : R_Q2[j];
    }

    fp2_t r_p = resultant_fp2(curP, 64, R_Q2, 64, mod);
    fp2_t r_m = resultant_fp2(curP, 64, R_Q2m, 64, mod);
    fp2_t ell128 = fp2_pow_ui(ell, 128UL, mod);
    fp2_t branch = fp2_mul(fp2_mul(ell128, r_p, mod), r_m, mod);
    ulong prod_v = fp2_norm(branch, mod);

    ulong base = nmod_mul(one_p_D, one_p_2D, mod);
    ulong mult = n_powmod2_ui_preinv(base, MULT_EXP_1213, p, mod.ninv);
    *val_out = nmod_mul(prod_v, mult, mod);
    return 1;
}

typedef struct {
    int64_t deg;
    uint64_t c0_raw;
    uint64_t lc_norm;
    uint64_t lc_expected;
    int fresh_pass;
    int sqfree;
    int n_fp_roots;
    int n_sq_roots;
    int n_nonsq_roots;
    int n_logged_roots;
    uint64_t root_D[MAX_ROOTS_LOG];
    uint64_t root_k[MAX_ROOTS_LOG];
    uint64_t root_P[MAX_ROOTS_LOG];
    uint64_t root_dP[MAX_ROOTS_LOG];
    int root_leg[MAX_ROOTS_LOG];
    double scan_s;
    double eval_s;
    double interp_s;
    double check_s;
    double frob_s;
} probe_1213_result_t;

/*
 * Probe / compute P_Delta(12, 13) mod p for any prime p == 3, 5, 7 (mod 8)
 * with p >= 4,500,000 and p < 2^60, using OpenMP.
 */
int probe_prime_1213_omp(
    uint64_t modp_u64,
    int64_t n_pts,
    int n_threads,
    int do_frob,
    uint32_t *out_coeffs_u32,
    probe_1213_result_t *res_out
) {
    memset(res_out, 0, sizeof(*res_out));
    ulong p = (ulong)modp_u64;
    int pm8 = (int)(p & 7UL);
    if ((pm8 != 3 && pm8 != 5 && pm8 != 7) || p < 4500000UL || p >= (1UL << 60)) return -1;

    shared_1213_t sh;
    if (shared_1213_init(&sh, p) != 0) return -1;

    double t0 = now_sec();
    int64_t n_cand = n_pts + 256;
    ulong *cand_x = (ulong *)malloc((size_t)n_cand * sizeof(ulong));
    ulong *cand_y = (ulong *)malloc((size_t)n_cand * sizeof(ulong));
    uint8_t *cand_ok = (uint8_t *)calloc((size_t)n_cand, 1);
    if (!cand_x || !cand_y || !cand_ok) {
        free(cand_x); free(cand_y); free(cand_ok);
        return -2;
    }

    int64_t c_cnt = 0;
    ulong d_c = START_D_1213;
    while (c_cnt < n_cand && d_c < p - 1) {
        ulong one_p_D = d_c + 1;
        if (n_jacobi((slong)d_c, p) == 1 && n_jacobi((slong)one_p_D, p) == 1) {
            cand_x[c_cnt++] = d_c;
        }
        d_c++;
    }
    res_out->scan_s = now_sec() - t0;
    if (c_cnt < n_pts + 5) {
        free(cand_x); free(cand_y); free(cand_ok);
        return -3;
    }

    double t1 = now_sec();
#ifdef _OPENMP
    if (n_threads > 0) omp_set_num_threads(n_threads);
#endif
    if (pm8 == 7) {
#ifdef _OPENMP
#pragma omp parallel
        {
            thread_1213_t th;
            thread_1213_init(&th, p);
#pragma omp for schedule(static, 256)
            for (int64_t i = 0; i < c_cnt; i++) {
                ulong val = 0;
                if (eval_1213_point_fp(cand_x[i], &sh, &th, &val)) {
                    cand_y[i] = val;
                    cand_ok[i] = 1;
                }
            }
            thread_1213_clear(&th);
        }
#else
        thread_1213_t th;
        thread_1213_init(&th, p);
        for (int64_t i = 0; i < c_cnt; i++) {
            ulong val = 0;
            if (eval_1213_point_fp(cand_x[i], &sh, &th, &val)) {
                cand_y[i] = val;
                cand_ok[i] = 1;
            }
        }
        thread_1213_clear(&th);
#endif
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 256)
#endif
        for (int64_t i = 0; i < c_cnt; i++) {
            ulong val = 0;
            if (eval_1213_point_fp2(cand_x[i], &sh, &val)) {
                cand_y[i] = val;
                cand_ok[i] = 1;
            }
        }
    }
    res_out->eval_s = now_sec() - t1;

    ulong *xs = (ulong *)malloc((size_t)n_pts * sizeof(ulong));
    ulong *ys = (ulong *)malloc((size_t)n_pts * sizeof(ulong));
    if (!xs || !ys) {
        free(cand_x); free(cand_y); free(cand_ok); free(xs); free(ys);
        return -2;
    }

    int64_t got = 0;
    ulong fx[5], fy[5];
    int fcnt = 0;
    for (int64_t i = 0; i < c_cnt && (got < n_pts || fcnt < 5); i++) {
        if (!cand_ok[i]) continue;
        if (got < n_pts) {
            xs[got] = cand_x[i];
            ys[got] = cand_y[i];
            got++;
        } else {
            fx[fcnt] = cand_x[i];
            fy[fcnt] = cand_y[i];
            fcnt++;
        }
    }
    free(cand_x); free(cand_y); free(cand_ok);

    if (got < n_pts || fcnt < 5) {
        free(xs); free(ys);
        return -4;
    }

    double t2 = now_sec();
    nmod_poly_t P_rec, dP, gP;
    nmod_poly_init(P_rec, p);
    nmod_poly_init(dP, p);
    nmod_poly_init(gP, p);

    nmod_poly_interpolate_nmod_vec_fast(P_rec, xs, ys, (slong)n_pts);
    res_out->interp_s = now_sec() - t2;
    free(xs); free(ys);

    double t3 = now_sec();
    slong deg = nmod_poly_degree(P_rec);
    res_out->deg = (int64_t)deg;

    int fresh_ok = 1;
    for (int k = 0; k < 5; k++) {
        if (nmod_poly_evaluate_nmod(P_rec, fx[k]) != fy[k]) {
            fresh_ok = 0;
            break;
        }
    }
    res_out->fresh_pass = fresh_ok;

    ulong c0 = nmod_poly_get_coeff_ui(P_rec, 0);
    res_out->c0_raw = (uint64_t)c0;
    res_out->lc_expected = (uint64_t)n_powmod2_ui_preinv(2UL, LC_EXP2_1213, p, sh.mod.ninv);

    if (c0 != 0 && deg > 0) {
        if (c0 != 1UL) {
            ulong inv_c0 = n_invmod(c0, p);
            nmod_poly_scalar_mul_nmod(P_rec, P_rec, inv_c0);
        }
        res_out->lc_norm = (uint64_t)nmod_poly_get_coeff_ui(P_rec, deg);
        nmod_poly_derivative(dP, P_rec);
        nmod_poly_gcd(gP, P_rec, dP);
        res_out->sqfree = (nmod_poly_degree(gP) == 0) ? 1 : 0;

        if (out_coeffs_u32 && p < (1UL << 32) && deg == DEG_1213_EXP) {
            for (slong j = 0; j <= deg; j++) {
                out_coeffs_u32[j] = (uint32_t)nmod_poly_get_coeff_ui(P_rec, j);
            }
        }
    }
    res_out->check_s = now_sec() - t3;

    if (do_frob && deg > 0 && c0 != 0) {
        double t4 = now_sec();
        nmod_poly_t P_monic, x_poly, xp_poly, g_frob;
        nmod_poly_init(P_monic, p);
        nmod_poly_init(x_poly, p);
        nmod_poly_init(xp_poly, p);
        nmod_poly_init(g_frob, p);

        nmod_poly_make_monic(P_monic, P_rec);
        nmod_poly_set_coeff_ui(x_poly, 1, 1UL);
        nmod_poly_powmod_ui_binexp(xp_poly, x_poly, p, P_monic);
        nmod_poly_sub(xp_poly, xp_poly, x_poly);
        nmod_poly_gcd(g_frob, P_monic, xp_poly);

        slong n_roots = nmod_poly_degree(g_frob);
        res_out->n_fp_roots = (int)n_roots;
        if (n_roots > 0) {
            nmod_poly_factor_t fac;
            nmod_poly_factor_init(fac);
            nmod_poly_factor(fac, g_frob);
            for (slong i = 0; i < fac->num; i++) {
                if (nmod_poly_degree(&fac->p[i]) == 1) {
                    ulong a0 = nmod_poly_get_coeff_ui(&fac->p[i], 0);
                    ulong a1 = nmod_poly_get_coeff_ui(&fac->p[i], 1);
                    ulong d_root = nmod_mul(nmod_neg(a0, sh.mod), n_invmod(a1, p), sh.mod);
                    ulong k_root = nmod_add(d_root, 1UL, sh.mod);
                    int leg = n_jacobi((slong)k_root, p);
                    if (leg == 1) res_out->n_sq_roots++;
                    else if (leg == -1) res_out->n_nonsq_roots++;
                    if (res_out->n_logged_roots < MAX_ROOTS_LOG) {
                        int idx = res_out->n_logged_roots++;
                        res_out->root_D[idx] = (uint64_t)d_root;
                        res_out->root_k[idx] = (uint64_t)k_root;
                        res_out->root_P[idx] = (uint64_t)nmod_poly_evaluate_nmod(P_rec, d_root);
                        res_out->root_dP[idx] = (uint64_t)nmod_poly_evaluate_nmod(dP, d_root);
                        res_out->root_leg[idx] = leg;
                    }
                }
            }
            nmod_poly_factor_clear(fac);
        }

        nmod_poly_clear(P_monic);
        nmod_poly_clear(x_poly);
        nmod_poly_clear(xp_poly);
        nmod_poly_clear(g_frob);
        res_out->frob_s = now_sec() - t4;
    }

    nmod_poly_clear(P_rec);
    nmod_poly_clear(dP);
    nmod_poly_clear(gP);
    return 0;
}
