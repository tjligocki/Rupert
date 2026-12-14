#include <stdint.h>
#include <stdlib.h>
#include <time.h>

#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/*
 * Exact irreducible-factor degree multiset via FLINT square-free + distinct-degree
 * factorization (skips equal-degree splitting).
 *
 * Returns 0 on success; negative error code on failure.
 */
int ddf_degree_multiset(
    uint64_t p_u64,
    const uint32_t *coeffs,
    int64_t deg,
    int32_t *out_degs,
    int64_t *out_n_degs,
    int *out_sqfree,
    double *elapsed_out
) {
    double t0 = now_sec();
    ulong p = (ulong)p_u64;

    nmod_poly_t f;
    nmod_poly_init2(f, p, (slong)(deg + 1));
    for (slong j = 0; j <= (slong)deg; j++) {
        f->coeffs[j] = (ulong)coeffs[j];
    }
    f->length = (slong)(deg + 1);
    _nmod_poly_normalise(f);

    if (nmod_poly_degree(f) != (slong)deg) {
        nmod_poly_clear(f);
        return -1;
    }

    nmod_poly_make_monic(f, f);
    int sqf_flag = nmod_poly_is_squarefree(f);
    if (out_sqfree) *out_sqfree = sqf_flag;

    nmod_poly_factor_t sqf;
    nmod_poly_factor_init(sqf);
    nmod_poly_factor_squarefree(sqf, f);
    nmod_poly_clear(f);

    int64_t n_out = 0;
    int64_t sum_deg = 0;
    int rc = 0;

    for (slong i = 0; i < sqf->num && rc == 0; i++) {
        slong comp_deg = nmod_poly_degree(&sqf->p[i]);
        slong mult_e = sqf->exp[i];
        if (comp_deg <= 0) continue;

        nmod_poly_factor_t ddf;
        nmod_poly_factor_init(ddf);
        slong *degs_arr = (slong *)malloc((size_t)(comp_deg + 1) * sizeof(slong));
        if (!degs_arr) {
            nmod_poly_factor_clear(ddf);
            rc = -2;
            break;
        }

        nmod_poly_factor_distinct_deg(ddf, &sqf->p[i], &degs_arr);

        for (slong j = 0; j < ddf->num; j++) {
            slong d = degs_arr[j];
            slong gdeg = nmod_poly_degree(&ddf->p[j]);
            if (d <= 0 || gdeg <= 0 || (gdeg % d) != 0) {
                rc = -3;
                break;
            }
            slong cnt = (gdeg / d) * mult_e;
            if (n_out + cnt > deg) {
                rc = -4;
                break;
            }
            for (slong k = 0; k < cnt; k++) {
                out_degs[n_out++] = (int32_t)d;
                sum_deg += d;
            }
        }

        free(degs_arr);
        nmod_poly_factor_clear(ddf);
    }

    nmod_poly_factor_clear(sqf);

    if (rc == 0 && sum_deg != deg) rc = -5;
    if (out_n_degs) *out_n_degs = n_out;
    if (elapsed_out) *elapsed_out = now_sec() - t0;
    return rc;
}
