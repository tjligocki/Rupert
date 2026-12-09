# Exact high-precision constructors and [I5] witness helpers for three balanced
# multi-hub Rupert families:
#   1. PenultStarOfHubs(t, s) : q = 2, m = (t + 1)*s + 2*t + 1, r = m - (t + 1)
#   2. PenultQuadW4(k)        : q = 2, m = 4*k + 5 (k >= 1),   r = m - 4
#   3. StarOfHubs(t, s)       : q >= 3, m = (t + 1)*s + 2*t + 1, r = m - (t + 1)

from decimal import Decimal
from functools import lru_cache
import math
import mpmath as mp


@lru_cache(maxsize=None)
def _penult_star_params(t, s, dps):
    with mp.workdps(dps):
        tol = mp.mpf(10) ** (-(dps - 12))
        if s == 0:
            def F0(a, b, p):
                e, qc = 1 - a - b, 1 - p
                return (
                    2 * a * e - p * qc,
                    t * (2 * a * a + p * p) - 2 * b * b,
                    2 + 2 * b * b - (2 * e * e + qc * qc),
                )
            guess = (mp.mpf("0.05") / mp.sqrt(t), mp.mpf("0.18"), mp.mpf("0.08") / mp.sqrt(t))
            sol = mp.findroot(F0, guess, tol=tol)
            a, b, p = sol[0], sol[1], sol[2]
            x = mp.mpf(0)
            delta = 2 * b * b
        else:
            def Fs(x_, a_, b_, p_):
                y_, e_, qc_ = 1 - x_, 1 - a_ - b_, 1 - p_
                lam_ = 1 + 2 * y_ * y_
                return (
                    2 * a_ * e_ - p_ * qc_,
                    t * (2 * a_ * a_ + p_ * p_) - 2 * b_ * b_,
                    2 + 2 * s * x_ * x_ + 2 * b_ * b_ - lam_,
                    2 * e_ * e_ + qc_ * qc_ - lam_,
                )
            guess = (mp.mpf("0.22"), mp.mpf("0.05") / mp.sqrt(t), mp.mpf("0.11"), mp.mpf("0.09") / mp.sqrt(t))
            sol = mp.findroot(Fs, guess, tol=tol)
            x, a, b, p = sol[0], sol[1], sol[2], sol[3]
            delta = 2 * (1 - x) ** 2 - 1
        e, qc = 1 - a - b, 1 - p
        if not (0 < a < 1 and 0 < b < 1 and 0 < p < 1 and 0 < e < 1 and 0 < qc < 1):
            raise ValueError(f"PenultStarOfHubs(t={t},s={s}) out of domain")
        if s > 0 and not (0 < x < 1):
            raise ValueError(f"PenultStarOfHubs(t={t},s={s}) x out of domain")
        return (x, a, b, p, delta)


@lru_cache(maxsize=None)
def _penult_quad_w4_params(k, dps):
    with mp.workdps(dps):
        tol = mp.mpf(10) ** (-(dps - 12))
        def F(x, u, v, w, p):
            y, e, qc = 1 - x, 1 - u - v - w, 1 - p
            lam_ = 1 + 2 * y * y
            return (
                2 * w * e - p * qc,
                2 + 2 * (k - 1) * x * x + 4 * u * u - lam_,
                2 + 2 * k * x * x + 4 * v * v - lam_,
                2 + 2 * k * x * x + 2 * w * w + p * p - lam_,
                2 * e * e + qc * qc - lam_,
            )
        guess = (mp.mpf("0.22"), mp.mpf("0.16"), mp.mpf("0.022"), mp.mpf("0.020"), mp.mpf("0.034"))
        sol = mp.findroot(F, guess, tol=tol)
        x, u, v, w, p = (sol[0], sol[1], sol[2], sol[3], sol[4])
        e, qc = 1 - u - v - w, 1 - p
        delta = 2 * (1 - x) ** 2 - 1
        if not all(0 < val < 1 for val in (x, u, v, w, p, e, qc)):
            raise ValueError(f"PenultQuadW4(k={k}) out of domain")
        return (x, u, v, w, p, delta)


@lru_cache(maxsize=None)
def _star_of_hubs_params(t, s, dps):
    def F_f64(D):
        if D <= 0.0:
            return None
        x = (1.0 - math.sqrt(0.5 * (D + 1.0))) if s > 0 else 0.0
        rem_h = D - 2.0 * s * x * x
        if rem_h <= 0.0:
            return None
        b = math.sqrt(0.5 * rem_h)
        rhs = 0.5 * (3.0 + D) - (1.0 - b) ** 2
        if rhs <= 0.0:
            return None
        a = 1.0 - math.sqrt(rhs)
        if a <= 0.0 or a >= 1.0:
            return None
        return 2.0 * t * a * a - rem_h

    prev_x, prev_f, D0 = None, None, None
    for i in range(501):
        gx = 1e-4 + (0.98 - 1e-4) * i / 500.0
        fx = F_f64(gx)
        if fx is None:
            prev_x, prev_f = None, None
            continue
        if prev_f is not None and prev_f * fx <= 0.0:
            lo, hi, flo = prev_x, gx, prev_f
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                fm = F_f64(mid)
                if fm is None:
                    break
                if flo * fm <= 0.0:
                    hi = mid
                else:
                    lo, flo = mid, fm
            D0 = 0.5 * (lo + hi)
            break
        prev_x, prev_f = gx, fx
    if D0 is None:
        return None

    with mp.workdps(dps):
        tol = mp.mpf(10) ** (-(dps - 12))
        def F_mp(D):
            x_ = (1 - mp.sqrt((D + 1) / 2)) if s > 0 else mp.mpf(0)
            rem_h_ = D - 2 * s * x_ * x_
            b_ = mp.sqrt(rem_h_ / 2)
            a_ = 1 - mp.sqrt((3 + D) / 2 - (1 - b_) ** 2)
            return 2 * t * a_ * a_ - rem_h_

        d_lo = mp.mpf(D0) * (1 - mp.mpf("1e-11"))
        d_hi = mp.mpf(D0) * (1 + mp.mpf("1e-11"))
        delta = mp.findroot(F_mp, (d_lo, d_hi), solver="secant", tol=tol)
        x = (1 - mp.sqrt((delta + 1) / 2)) if s > 0 else mp.mpf(0)
        rem_h = delta - 2 * s * x * x
        b = mp.sqrt(rem_h / 2)
        a = 1 - mp.sqrt((3 + delta) / 2 - (1 - b) ** 2)
        return (x, a, b, delta)


def penult_star_of_hubs_delta_dec(t, s):
    _, _, _, _, delta = _penult_star_params(t, s, 80)
    return Decimal(mp.nstr(delta, 55))


def penult_quad_w4_delta_dec(k):
    _, _, _, _, _, delta = _penult_quad_w4_params(k, 80)
    return Decimal(mp.nstr(delta, 55))


def star_of_hubs_delta_dec(t, s):
    res = _star_of_hubs_params(t, s, 80)
    if res is None:
        return None
    return Decimal(mp.nstr(res[3], 55))


def construct_penult_star_of_hubs_uhat(m, n, work_dps=80):
    q, r = divmod(n, m)
    if q != 2 or r <= 0:
        return None
    t = m - r - 1
    if t < 1 or m < 2 * t + 1:
        return None
    rem = m - (2 * t + 1)
    if rem % (t + 1) != 0:
        return None
    s = rem // (t + 1)

    dps = max(work_dps, 80)
    x, a, b, p, delta = _penult_star_params(t, s, dps)
    with mp.workdps(dps):
        lam = mp.mpf(2) + delta
        e, qc = 1 - a - b, 1 - p
        u_hat = []
        for col in range(0, t + 1):
            for _ in range(2):
                v = [mp.mpf(0)] * m
                v[col] = mp.mpf(1)
                u_hat.append(v)
        for col in range(2 * t + 1, m):
            v = [mp.mpf(0)] * m
            v[col] = mp.mpf(1)
            u_hat.append(v)
        for j in range(1, t + 1):
            bcol = t + j
            for sgn in (-1, 1):
                v = [mp.mpf(0)] * m
                v[0], v[j], v[bcol] = a, sgn * b, e
                u_hat.append(v)
            v = [mp.mpf(0)] * m
            v[0], v[bcol] = p, -qc
            u_hat.append(v)
        if s > 0:
            y = 1 - x
            leaf = 2 * t + 1
            for hub in range(0, t + 1):
                for _ in range(s):
                    for sgn in (-1, 1):
                        v = [mp.mpf(0)] * m
                        v[hub], v[leaf] = x, sgn * y
                        u_hat.append(v)
                    leaf += 1
        return u_hat, lam, f"PenultStarOfHubs({m},t={t},s={s})", {"t": t, "s": s}


def construct_penult_quad_w4_uhat(m, n, work_dps=80):
    q, r = divmod(n, m)
    if q != 2 or r != m - 4 or m < 9 or (m - 5) % 4 != 0:
        return None
    k = (m - 5) // 4

    dps = max(work_dps, 80)
    x, u, v, w, p, delta = _penult_quad_w4_params(k, dps)
    with mp.workdps(dps):
        lam = mp.mpf(2) + delta
        y, e, qc = 1 - x, 1 - u - v - w, 1 - p
        u_hat = []
        for col in range(4):
            for _ in range(2):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)
        for col in range(6, m):
            row = [mp.mpf(0)] * m
            row[col] = mp.mpf(1)
            u_hat.append(row)
        for (sA, sB, sC, sb, hC, bcol) in [
            (-1, +1, +1, +1, 2, 4),
            (-1, +1, -1, -1, 2, 4),
            (+1, +1, +1, +1, 3, 5),
            (-1, -1, +1, +1, 3, 5),
        ]:
            row = [mp.mpf(0)] * m
            row[0], row[1], row[hC], row[bcol] = sA * u, sB * v, sC * w, sb * e
            u_hat.append(row)
        for hC, bcol in [(2, 4), (3, 5)]:
            row = [mp.mpf(0)] * m
            row[hC], row[bcol] = -p, qc
            u_hat.append(row)
        leaf = 6
        for hub, cnt in [(0, k - 1), (1, k), (2, k), (3, k)]:
            for _ in range(cnt):
                for sgn in (-1, 1):
                    row = [mp.mpf(0)] * m
                    row[hub], row[leaf] = x, sgn * y
                    u_hat.append(row)
                leaf += 1
        return u_hat, lam, f"PenultQuadW4({m},k={k})", {"k": k}


def construct_star_of_hubs_uhat(m, n, work_dps=80):
    q, r = divmod(n, m)
    if q < 3 or r <= 0:
        return None
    t = m - r - 1
    if t < 1 or m < 2 * t + 1:
        return None
    rem = m - (2 * t + 1)
    if rem % (t + 1) != 0:
        return None
    s = rem // (t + 1)

    dps = max(work_dps, 80)
    res = _star_of_hubs_params(t, s, dps)
    if res is None:
        return None
    x, a, b, delta = res
    with mp.workdps(dps):
        lam = mp.mpf(q) + delta
        y = 1 - x
        u_hat = []
        for col in range(0, t + 1):
            for _ in range(q):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)
        for col in range(t + 1, 2 * t + 1):
            for _ in range(q - 3):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)
        for col in range(2 * t + 1, m):
            for _ in range(q - 1):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)
        for j in range(1, t + 1):
            bcol = t + j
            for sgn in (-1, 1):
                row = [mp.mpf(0)] * m
                row[0], row[bcol] = a, sgn * (1 - a)
                u_hat.append(row)
            for sgn in (-1, 1):
                row = [mp.mpf(0)] * m
                row[j], row[bcol] = b, sgn * (1 - b)
                u_hat.append(row)
        if s > 0:
            leaf = 2 * t + 1
            for hub in range(0, t + 1):
                for _ in range(s):
                    for sgn in (-1, 1):
                        row = [mp.mpf(0)] * m
                        row[hub], row[leaf] = x, sgn * y
                        u_hat.append(row)
                    leaf += 1
        return u_hat, lam, f"StarOfHubs({m},t={t},s={s})", {"t": t, "s": s}
