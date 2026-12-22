import math
import mpmath as mp
import numpy as np
import q2_r1_trees as q2

SQRT2 = math.sqrt(2.0)


class _DomErr(Exception):
    pass


def _f_m1(s1, s2, M):
    if not (0.0 < s1 < M < s2):
        return None
    R2 = s1 * s1 + s2 * s2
    val = R2 - M * M
    if val <= 0.0:
        return None
    d = math.sqrt(val)
    a = (M * s1 + s2 * d) / R2
    b = (M * s2 - s1 * d) / R2
    if a <= 0.0 or b <= 0.0:
        return None
    return b * s1 + a * s2


def _f_k3_norm(ts1, ts2, ts3):
    if not (0.0 < ts1 < 1.0 < ts2 <= ts3):
        return None
    a0 = 0.2
    b0 = (1.0 - a0 * ts1) / ts2
    if b0 >= 1.0 or b0 <= 0.0:
        b0 = 0.995 / ts2
        a0 = (1.0 - b0 * ts2) / ts1
    a1 = 0.2
    a2 = 0.02
    b1 = (1.0 - a1 * ts1) / ts3
    b2 = (1.0 - a2 * ts2) / ts3
    if a0 <= 0.0 or a0 * a0 + a1 * a1 >= 1.0 or b0 * b0 + a2 * a2 >= 1.0 or b1 * b1 + b2 * b2 >= 1.0:
        return None
    xv = np.array([
        a0, a1, a2,
        math.sqrt(max(1e-12, 1.0 - a0 * a0 - a1 * a1)),
        math.sqrt(max(1e-12, 1.0 - b0 * b0 - a2 * a2)),
        math.sqrt(max(1e-12, 1.0 - b1 * b1 - b2 * b2)),
    ], dtype=float)
    db0 = -ts1 / ts2
    db1 = -ts1 / ts3
    db2 = -ts2 / ts3
    for _ in range(35):
        a0, a1, a2, u1, u2, u3 = xv
        b0 = (1.0 - a0 * ts1) / ts2
        b1 = (1.0 - a1 * ts1) / ts3
        b2 = (1.0 - a2 * ts2) / ts3
        F = np.array([
            a0 * a0 + a1 * a1 + u1 * u1 - 1.0,
            b0 * b0 + a2 * a2 + u2 * u2 - 1.0,
            b1 * b1 + b2 * b2 + u3 * u3 - 1.0,
            u1 * u2 - a0 * b0,
            u1 * u3 - a1 * b1,
            u2 * u3 - a2 * b2,
        ])
        if np.max(np.abs(F)) < 1e-13:
            break
        J = np.array([
            [2 * a0, 2 * a1, 0.0, 2 * u1, 0.0, 0.0],
            [2 * b0 * db0, 0.0, 2 * a2, 0.0, 2 * u2, 0.0],
            [0.0, 2 * b1 * db1, 2 * b2 * db2, 0.0, 0.0, 2 * u3],
            [-(b0 + a0 * db0), 0.0, 0.0, u2, u1, 0.0],
            [0.0, -(b1 + a1 * db1), 0.0, u3, 0.0, u1],
            [0.0, 0.0, -(b2 + a2 * db2), 0.0, u3, u2],
        ])
        try:
            xv = xv - np.linalg.solve(J, F)
        except Exception:
            return None
    a0, a1, a2, u1, u2, u3 = xv
    b0 = (1.0 - a0 * ts1) / ts2
    b1 = (1.0 - a1 * ts1) / ts3
    b2 = (1.0 - a2 * ts2) / ts3
    if min(a0, b0, a1, b1, a2, b2, u1, u2, u3) <= 0.0:
        return None
    return (u1 * ts1 + u2 * ts2 + u3 * ts3), (a0, a1, a2, u1, u2, u3)


def _f_k4_norm(ts):
    s3 = math.sqrt(2.0 + ts * ts)
    M2 = 1.0 / s3
    s1_2 = ts * M2
    s2_2 = math.sqrt(1.0 + ts * ts) * M2
    val = q2._f_k4(s1_2, s2_2, M2)
    return None if val is None else val * s3


def _mp_m1(s1, s2, M):
    if not (s1 > 0 and s1 < M and s2 > M):
        raise _DomErr()
    R2 = s1 * s1 + s2 * s2
    val = R2 - M * M
    if val <= 0:
        raise _DomErr()
    d = mp.sqrt(val)
    a = (M * s1 + s2 * d) / R2
    b = (M * s2 - s1 * d) / R2
    if a <= 0 or b <= 0:
        raise _DomErr()
    return b * s1 + a * s2, (a, b)


def _mp_k3_norm(ts1, ts2, ts3):
    res_f = _f_k3_norm(float(ts1), float(ts2), float(ts3))
    if res_f is None:
        raise _DomErr()
    _, x0 = res_f
    x = mp.matrix([mp.mpf(repr(v)) for v in x0])
    tol = mp.mpf(10) ** (-(mp.mp.dps - 15))
    db0 = -ts1 / ts2
    db1 = -ts1 / ts3
    db2 = -ts2 / ts3
    conv = False
    for _ in range(40):
        a0, a1, a2, u1, u2, u3 = [x[i] for i in range(6)]
        b0 = (1 - a0 * ts1) / ts2
        b1 = (1 - a1 * ts1) / ts3
        b2 = (1 - a2 * ts2) / ts3
        F = mp.matrix([
            a0 * a0 + a1 * a1 + u1 * u1 - 1,
            b0 * b0 + a2 * a2 + u2 * u2 - 1,
            b1 * b1 + b2 * b2 + u3 * u3 - 1,
            u1 * u2 - a0 * b0,
            u1 * u3 - a1 * b1,
            u2 * u3 - a2 * b2,
        ])
        if max(abs(F[i]) for i in range(6)) < tol:
            conv = True
            break
        J = mp.matrix([
            [2 * a0, 2 * a1, 0, 2 * u1, 0, 0],
            [2 * b0 * db0, 0, 2 * a2, 0, 2 * u2, 0],
            [0, 2 * b1 * db1, 2 * b2 * db2, 0, 0, 2 * u3],
            [-(b0 + a0 * db0), 0, 0, u2, u1, 0],
            [0, -(b1 + a1 * db1), 0, u3, 0, u1],
            [0, 0, -(b2 + a2 * db2), 0, u3, u2],
        ])
        try:
            x += mp.lu_solve(J, -F)
        except Exception:
            raise _DomErr()
    if not conv:
        raise _DomErr()
    a0, a1, a2, u1, u2, u3 = [x[i] for i in range(6)]
    b0 = (1 - a0 * ts1) / ts2
    b1 = (1 - a1 * ts1) / ts3
    b2 = (1 - a2 * ts2) / ts3
    if min(a0, b0, a1, b1, a2, b2, u1, u2, u3) <= 0:
        raise _DomErr()
    return (u1 * ts1 + u2 * ts2 + u3 * ts3), (a0, b0, a1, b1, a2, b2, u1, u2, u3)


def _mp_k4_norm(ts):
    s3 = mp.sqrt(2 + ts * ts)
    M2 = mp.mpf(1) / s3
    s1_2 = ts * M2
    s2_2 = mp.sqrt(1 + ts * ts) * M2
    try:
        val, params = q2._mp_k4(s1_2, s2_2, M2)
    except Exception:
        raise _DomErr()
    return val * s3, params


def _push_topk(bucket, sig, tree, k=3):
    for s0, _ in bucket:
        if abs(s0 - sig) < 1e-11:
            return
    bucket.append((sig, tree))
    bucket.sort(key=lambda x: x[0])
    if len(bucket) > k:
        del bucket[k:]


def build_qr1_tree(m, n, work_dps=155):
    """
    Generalized Rank-1 Gram-Deficit Tree family for (m, q*m + 1), q >= 2, m >= 6.
    Includes leaves P_{q-d} (0<=d<=q), atomic K3_{d2,d3}, atomic K4, M1, and 3-way M2_close.
    """
    q, r = divmod(n, m)
    if r != 1 or q < 2 or m < 6:
        return None

    k3_specs = [
        (d2, d3, 3 - d2 - d3)
        for d2 in range(1, q + 1)
        for d3 in range(d2, q + 1)
        if -q <= 3 - d2 - d3 <= 0
    ]

    def f_eval(tree, ts, cache):
        if tree in cache:
            return cache[tree]
        tag = tree[0]
        if tag == "P":
            val = math.sqrt(tree[1] + ts * ts)
        elif tag == "K3":
            _, d2, d3 = tree
            res = _f_k3_norm(ts, math.sqrt(d2 + ts * ts), math.sqrt(d3 + ts * ts))
            val = None if res is None else res[0]
        elif tag == "K4":
            val = _f_k4_norm(ts)
        elif tag == "M1":
            s1 = f_eval(tree[1], ts, cache)
            if s1 is None:
                return None
            s2 = f_eval(tree[2], ts, cache)
            if s2 is None:
                return None
            val = _f_m1(s1, s2, 1.0)
        elif tag == "M2":
            s1 = f_eval(tree[1], ts, cache)
            if s1 is None:
                return None
            s2 = f_eval(tree[2], ts, cache)
            if s2 is None:
                return None
            sB = f_eval(tree[3], ts, cache)
            if sB is None:
                return None
            tM = SQRT2 - sB
            val = _f_m1(s1, s2, tM) if tM > 1e-12 else None
        else:
            val = None
        cache[tree] = val
        return val

    def f_solve_root(tA, tB):
        def f(ts):
            cache = {}
            vA = f_eval(tA, ts, cache)
            if vA is None:
                return None
            vB = f_eval(tB, ts, cache)
            if vB is None:
                return None
            return vA + vB - SQRT2

        lo = 1e-4
        while lo > 1e-10:
            v = f(lo)
            if v is not None and v < 0.0:
                break
            lo *= 0.25
        else:
            return None
        hi = max(0.08, lo * 16.0)
        while hi < 0.6:
            vh = f(hi)
            if vh is None or vh >= 0.0:
                break
            hi *= 2.0
        for _ in range(56):
            mid = 0.5 * (lo + hi)
            v = f(mid)
            if v is None or v >= 0.0:
                hi = mid
            else:
                lo = mid
        ts_star = 0.5 * (lo + hi)
        v_chk = f(ts_star)
        if v_chk is None or abs(v_chk) > 1e-7:
            return None
        return ts_star

    cand_pairs = set()
    probes = (3.0e-2, 1.0e-2, 3.0e-3, 1.5e-3, 7.0e-4, 3.0e-4, 1.0e-4, 3.0e-5)
    for ts_p in probes:
        dp = {(e, c): [] for e in range(-q, 1) for c in range(1, m)}
        for d in range(q + 1):
            _push_topk(dp[(-d, 1)], math.sqrt(d + ts_p * ts_p), ("P", d), k=3)
        if m > 3:
            for d2, d3, e3 in k3_specs:
                res = _f_k3_norm(ts_p, math.sqrt(d2 + ts_p * ts_p), math.sqrt(d3 + ts_p * ts_p))
                if res is not None:
                    sig = res[0]
                    if (e3 == 0 and sig < 1.0) or (e3 < 0 and sig > 1.0):
                        _push_topk(dp[(e3, 3)], sig, ("K3", d2, d3), k=3)
        if m > 4:
            sk4 = _f_k4_norm(ts_p)
            if sk4 is not None and sk4 < 1.0:
                _push_topk(dp[(0, 4)], sk4, ("K4",), k=3)

        for c in range(2, m):
            # M1 merges: (0, c1) + (e2 < 0, c2) -> (e2 + 1, c)
            for c1 in range(1, c):
                c2 = c - c1
                b1 = dp[(0, c1)]
                if not b1:
                    continue
                for e2 in range(-q, 0):
                    b2 = dp[(e2, c2)]
                    if not b2:
                        continue
                    e_new = e2 + 1
                    for s1, t1 in b1:
                        if s1 >= 1.0:
                            continue
                        for s2, t2 in b2:
                            if s2 <= 1.0:
                                continue
                            sig = _f_m1(s1, s2, 1.0)
                            if sig is not None:
                                if (e_new == 0 and sig < 1.0) or (e_new < 0 and sig > 1.0):
                                    _push_topk(dp[(e_new, c)], sig, ("M1", t1, t2), k=3)

            # M2_close merges: (e1, c1) + (e2, c2) closing (eB, cB) -> (e1 + e2 + eB + 2, c)
            if c >= 3:
                for cB in range(1, c - 1):
                    rem = c - cB
                    for eB in range(-q, 1):
                        bB = dp[(eB, cB)]
                        if not bB:
                            continue
                        sB, tB = bB[0]
                        tM = SQRT2 - sB
                        if tM <= 1e-9:
                            continue
                        for c1 in range(1, rem):
                            c2 = rem - c1
                            for e1 in range(-q, 1):
                                b1 = dp[(e1, c1)]
                                if not b1:
                                    continue
                                s1, t1 = b1[0]
                                if s1 >= tM:
                                    continue
                                for e2 in range(-q, 1):
                                    e_new = e1 + e2 + eB + 2
                                    if not (-q <= e_new <= 0):
                                        continue
                                    b2 = dp[(e2, c2)]
                                    if not b2:
                                        continue
                                    s2, t2 = b2[0]
                                    if s2 <= tM:
                                        continue
                                    sig = _f_m1(s1, s2, tM)
                                    if sig is not None:
                                        if (e_new == 0 and sig < 1.0) or (e_new < 0 and sig > 1.0):
                                            _push_topk(dp[(e_new, c)], sig, ("M2", t1, t2, tB), k=3)

        scored = []
        for cA in range(1, m):
            cB = m - cA
            for sA, tA in dp[(-1, cA)]:
                for sB, tB in dp[(0, cB)]:
                    scored.append((sA + sB, tA, tB))
        scored.sort(key=lambda x: x[0])
        for _, tA, tB in scored[:5]:
            cand_pairs.add((tA, tB))

    best_f = None
    for tA, tB in cand_pairs:
        ts_est = f_solve_root(tA, tB)
        if ts_est is not None and (best_f is None or ts_est > best_f[0]):
            best_f = (ts_est, tA, tB)
    if best_f is None:
        return None
    ts_est_f, tA_best, tB_best = best_f

    def eval_mp(tree, ts, cache):
        if tree in cache:
            return cache[tree]
        tag = tree[0]
        if tag == "P":
            val = mp.sqrt(mp.mpf(tree[1]) + ts * ts)
        elif tag == "K3":
            _, d2, d3 = tree
            val, _ = _mp_k3_norm(ts, mp.sqrt(mp.mpf(d2) + ts * ts), mp.sqrt(mp.mpf(d3) + ts * ts))
        elif tag == "K4":
            val, _ = _mp_k4_norm(ts)
        elif tag == "M1":
            s1 = eval_mp(tree[1], ts, cache)
            s2 = eval_mp(tree[2], ts, cache)
            val, _ = _mp_m1(s1, s2, mp.mpf(1))
        elif tag == "M2":
            s1 = eval_mp(tree[1], ts, cache)
            s2 = eval_mp(tree[2], ts, cache)
            sB = eval_mp(tree[3], ts, cache)
            val, _ = _mp_m1(s1, s2, mp.sqrt(2) - sB)
        else:
            raise _DomErr()
        cache[tree] = val
        return val

    def build_mat_mp(tree, ts, M_mp):
        z = mp.mpf(0)
        tag = tree[0]
        if tag == "P":
            d = tree[1]
            s_val = M_mp * mp.sqrt(mp.mpf(d) + ts * ts)
            return [[M_mp] for _ in range(q - d)], [s_val], 1
        if tag == "K3":
            _, d2, d3 = tree
            ts2 = mp.sqrt(mp.mpf(d2) + ts * ts)
            ts3 = mp.sqrt(mp.mpf(d3) + ts * ts)
            _, p3 = _mp_k3_norm(ts, ts2, ts3)
            a0, b0, a1, b1, a2, b2, u1, u2, u3 = p3
            s1, s2, s3 = ts * M_mp, ts2 * M_mp, ts3 * M_mp
            rows = (
                [[M_mp, z, z] for _ in range(q)]
                + [[z, M_mp, z] for _ in range(q - d2)]
                + [[z, z, M_mp] for _ in range(q - d3)]
                + [
                    [a0 * s1, -b0 * s2, z],
                    [a1 * s1, z, -b1 * s3],
                    [z, a2 * s2, -b2 * s3],
                ]
            )
            return rows, [u1 * s1, u2 * s2, u3 * s3], 3
        if tag == "K4":
            _, p4 = _mp_k4_norm(ts)
            a0, b0, a1, b1, a2_, b2_, a3, b3, a4, c4, b4, u1, u2, u3, u4 = p4
            s1 = ts * M_mp
            s2 = mp.sqrt(1 + ts * ts) * M_mp
            s3 = mp.sqrt(2 + ts * ts) * M_mp
            rows = (
                [[M_mp, z, z, z] for _ in range(q)]
                + [[z, M_mp, z, z] for _ in range(q - 1)]
                + [[z, z, M_mp, z] for _ in range(q - 2)]
                + [[z, z, z, M_mp] for _ in range(q - 2)]
                + [
                    [-a0 * s1, -b0 * s2, z, z],
                    [a1 * s1, z, -b1 * s3, z],
                    [z, -a2_ * s2, -b2_ * s3, z],
                    [z, -a3 * s2, z, -b3 * s3],
                    [a4 * s1, z, c4 * s3, -b4 * s3],
                ]
            )
            return rows, [u1 * s1, -u2 * s2, u3 * s3, u4 * s3], 4
        if tag == "M1":
            R1, w1, c1 = build_mat_mp(tree[1], ts, M_mp)
            R2, w2, c2 = build_mat_mp(tree[2], ts, M_mp)
            s1 = mp.fsum(abs(v) for v in w1)
            s2 = mp.fsum(abs(v) for v in w2)
            _, (a, b) = _mp_m1(s1, s2, M_mp)
            rows = (
                [r + [z] * c2 for r in R1]
                + [[z] * c1 + r for r in R2]
                + [[a * v for v in w1] + [-b * v for v in w2]]
            )
            return rows, [b * v for v in w1] + [a * v for v in w2], c1 + c2
        if tag == "M2":
            R1, w1, c1 = build_mat_mp(tree[1], ts, M_mp)
            R2, w2, c2 = build_mat_mp(tree[2], ts, M_mp)
            RB, wB, cB = build_mat_mp(tree[3], ts, M_mp)
            s1 = mp.fsum(abs(v) for v in w1)
            s2 = mp.fsum(abs(v) for v in w2)
            sB = mp.fsum(abs(v) for v in wB)
            _, (a, b) = _mp_m1(s1, s2, mp.sqrt(2) * M_mp - sB)
            inv_s2 = mp.mpf(1) / mp.sqrt(2)
            rows = (
                [r + [z] * (c2 + cB) for r in R1]
                + [[z] * c1 + r + [z] * cB for r in R2]
                + [[z] * (c1 + c2) + r for r in RB]
                + [
                    [inv_s2 * a * v for v in w1] + [-inv_s2 * b * v for v in w2] + [inv_s2 * v for v in wB],
                    [inv_s2 * a * v for v in w1] + [-inv_s2 * b * v for v in w2] + [-inv_s2 * v for v in wB],
                ]
            )
            return rows, [b * v for v in w1] + [a * v for v in w2] + [z] * cB, c1 + c2 + cB
        raise _DomErr()

    eff_dps = max(int(work_dps), 155)
    with mp.workdps(eff_dps):
        def f_mp(ts):
            cache = {}
            return eval_mp(tA_best, ts, cache) + eval_mp(tB_best, ts, cache) - mp.sqrt(2)

        try:
            lo = mp.mpf(repr(float(ts_est_f))) * mp.mpf("0.999")
            hi = mp.mpf(repr(float(ts_est_f))) * mp.mpf("1.001")
            for _ in range(30):
                try:
                    flo = f_mp(lo)
                    if flo < 0:
                        break
                except _DomErr:
                    pass
                lo *= mp.mpf("0.5")
            else:
                return None
            fhi = None
            for _ in range(30):
                try:
                    fhi = f_mp(hi)
                    if fhi > 0:
                        break
                except _DomErr:
                    fhi = None
                    break
                hi *= mp.mpf("2.0")
            else:
                return None

            tol_s = mp.mpf(10) ** (-(eff_dps - 16))
            while fhi is None and (hi - lo) > tol_s * max(mp.mpf("1e-20"), abs(hi)):
                mid = (lo + hi) * mp.mpf("0.5")
                try:
                    fm = f_mp(mid)
                except _DomErr:
                    hi = mid
                    continue
                if fm < 0:
                    lo, flo = mid, fm
                else:
                    hi, fhi = mid, fm

            prev_side = 0
            for it in range(600):
                if (hi - lo) <= tol_s * max(mp.mpf("1e-20"), abs(hi)):
                    break
                if fhi is not None and fhi != flo and (it % 5 != 4):
                    s_try = hi - fhi * (hi - lo) / (fhi - flo)
                    if not (lo < s_try < hi):
                        s_try = (lo + hi) * mp.mpf("0.5")
                else:
                    s_try = (lo + hi) * mp.mpf("0.5")
                try:
                    fm = f_mp(s_try)
                except _DomErr:
                    hi, fhi = s_try, None
                    continue
                if fm == 0:
                    lo = hi = s_try
                    break
                if fm < 0:
                    lo, flo = s_try, fm
                    if prev_side == -1 and fhi is not None:
                        fhi *= mp.mpf("0.5")
                    prev_side = -1
                else:
                    hi, fhi = s_try, fm
                    if prev_side == 1:
                        flo *= mp.mpf("0.5")
                    prev_side = 1

            ts = (lo + hi) * mp.mpf("0.5")
            delta_mp = ts * ts
            lam_mp = mp.mpf(q) + delta_mp
            M_mp = mp.mpf(1) / mp.sqrt(lam_mp)
            z = mp.mpf(0)

            RA, wA, cA = build_mat_mp(tA_best, ts, M_mp)
            RB, wB, cB = build_mat_mp(tB_best, ts, M_mp)
            inv_s2 = mp.mpf(1) / mp.sqrt(2)
            U_mp = (
                [r + [z] * cB for r in RA]
                + [[z] * cA + r for r in RB]
                + [
                    [inv_s2 * v for v in wA] + [inv_s2 * v for v in wB],
                    [inv_s2 * v for v in wA] + [-inv_s2 * v for v in wB],
                ]
            )
            assert len(U_mp) == n and len(U_mp[0]) == m

            ortho_res = mp.mpf(0)
            for p in range(m):
                for j in range(p, m):
                    dot = mp.fsum(U_mp[i][p] * U_mp[i][j] for i in range(n))
                    err = abs(dot - (mp.mpf(1) if p == j else mp.mpf(0)))
                    if err > ortho_res:
                        ortho_res = err
            l1_res = max(abs(mp.fsum(abs(U_mp[i][j]) for j in range(m)) - M_mp) for i in range(n))
            if ortho_res > mp.mpf("1e-100") or l1_res > mp.mpf("1e-100"):
                return None

            U_float = [[float(v) for v in row] for row in U_mp]
            U_str = [[mp.nstr(v, 130) for v in row] for row in U_mp]
            seed_label = f"BinaryDeficitTree({m},q={q},r=1)"
            meta = {
                "seed_label": seed_label,
                "lam_mp_str": mp.nstr(lam_mp, 50),
                "M_mp_str": mp.nstr(M_mp, 50),
                "delta_mp_str": mp.nstr(delta_mp, 50),
                "lam_float": float(lam_mp),
                "M_float": float(M_mp),
                "ortho_res_mp": mp.nstr(ortho_res, 6),
                "l1_res_mp": mp.nstr(l1_res, 6),
            }
            return {
                "U_float": U_float,
                "U_mp": U_mp,
                "U_str": U_str,
                "lam_mp": lam_mp,
                "M_mp": M_mp,
                "delta_mp": delta_mp,
                "ortho_res": float(ortho_res),
                "l1_res": float(l1_res),
                "seed_label": seed_label,
                "trees": (tA_best, tB_best),
                "meta": meta,
            }
        except _DomErr:
            return None


def build_qr1_deficit_tree(m, n, work_dps=60):
    """seed_crystals.py builder hook for generalized (m, q*m + 1) deficit trees (q >= 3, m >= 6)."""
    q, r = divmod(n, m)
    if r != 1 or q < 3 or m < 6:
        return None
    return build_qr1_tree(m, n, work_dps=max(int(work_dps), 155))
