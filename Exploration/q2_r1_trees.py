import math
import mpmath as mp
import numpy as np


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


def _f_k3(s1, s2, M):
    if not (0.0 < s1 < M < s2):
        return None
    b0 = min(0.998, M / max(s2, M))
    a0 = (M - b0 * s2) / s1
    a1, a2 = 0.2, (0.02 if s2 > 0.5 else 0.2)
    xv = np.array([
        a0, a1, a2,
        math.sqrt(max(1e-12, 1.0 - a0 * a0 - a1 * a1)),
        math.sqrt(max(1e-12, 1.0 - b0 * b0 - a2 * a2)),
        math.sqrt(max(1e-12, 1.0 - (M - a1 * s1) ** 2 - (M - a2 * s2) ** 2)),
    ], dtype=float)
    for _ in range(30):
        a0, a1, a2, u1, u2, u3 = xv
        b0, b1, b2 = (M - a0 * s1) / s2, M - a1 * s1, M - a2 * s2
        F = np.array([
            a0 * a0 + a1 * a1 + u1 * u1 - 1.0,
            b0 * b0 + a2 * a2 + u2 * u2 - 1.0,
            b1 * b1 + b2 * b2 + u3 * u3 - 1.0,
            u1 * u2 - a0 * b0, u1 * u3 - a1 * b1, u2 * u3 - a2 * b2,
        ])
        if np.max(np.abs(F)) < 1e-13:
            break
        db0 = -s1 / s2
        J = np.array([
            [2 * a0, 2 * a1, 0.0, 2 * u1, 0.0, 0.0],
            [2 * b0 * db0, 0.0, 2 * a2, 0.0, 2 * u2, 0.0],
            [0.0, -2 * b1 * s1, -2 * b2 * s2, 0.0, 0.0, 2 * u3],
            [-(b0 + a0 * db0), 0.0, 0.0, u2, u1, 0.0],
            [0.0, -(b1 - a1 * s1), 0.0, u3, 0.0, u1],
            [0.0, 0.0, -(b2 - a2 * s2), 0.0, u3, u2],
        ])
        try:
            xv = xv - np.linalg.solve(J, F)
        except Exception:
            return None
    a0, a1, a2, u1, u2, u3 = xv
    b0, b1, b2 = (M - a0 * s1) / s2, M - a1 * s1, M - a2 * s2
    if min(a0, b0, a1, b1, a2, b2, u1, u2, u3) <= 0.0:
        return None
    return u1 * s1 + u2 * s2 + u3


def _f_k4(s1, s2, M):
    if not (0.0 < s1 < M < s2) or s1 > 0.02:
        return None
    r = s1 / 6.17e-4
    xv = np.array([
        2.1e-3 * r, 6.1e-3 * r, 1.28e-5 * r * r, 3.8e-5 * r * r,
        1.8e-2 * r, 7.8e-5 * r * r, 0.999, 2.1e-3 * r, 6.1e-3 * r, 1.8e-2 * r,
    ], dtype=float)
    for _ in range(35):
        a0, a1, a2, a3, a4, c4, u1, u2, u3, u4 = xv
        b0 = (M - a0 * s1) / s2
        b1, b2, b3, b4 = M - a1 * s1, M - a2 * s2, M - a3 * s2, M - a4 * s1 - c4
        F = np.array([
            a0 * a0 + a1 * a1 + a4 * a4 + u1 * u1 - 1.0,
            b0 * b0 + a2 * a2 + a3 * a3 + u2 * u2 - 1.0,
            b1 * b1 + b2 * b2 + c4 * c4 + u3 * u3 - 1.0,
            b3 * b3 + b4 * b4 + u4 * u4 - 1.0,
            u1 * u2 - a0 * b0, u1 * u3 - a1 * b1 + a4 * c4, u1 * u4 - a4 * b4,
            u2 * u3 - a2 * b2, u2 * u4 - a3 * b3, u3 * u4 - c4 * b4,
        ])
        if np.max(np.abs(F)) < 1e-13:
            break
        J = np.zeros((10, 10), dtype=float)
        db0 = -s1 / s2
        J[0, 0] = 2 * a0; J[0, 1] = 2 * a1; J[0, 4] = 2 * a4; J[0, 6] = 2 * u1
        J[1, 0] = 2 * b0 * db0; J[1, 2] = 2 * a2; J[1, 3] = 2 * a3; J[1, 7] = 2 * u2
        J[2, 1] = -2 * b1 * s1; J[2, 2] = -2 * b2 * s2; J[2, 5] = 2 * c4; J[2, 8] = 2 * u3
        J[3, 3] = -2 * b3 * s2; J[3, 4] = -2 * b4 * s1; J[3, 5] = -2 * b4; J[3, 9] = 2 * u4
        J[4, 0] = -(b0 + a0 * db0); J[4, 6] = u2; J[4, 7] = u1
        J[5, 1] = -(b1 - a1 * s1); J[5, 4] = c4; J[5, 5] = a4; J[5, 6] = u3; J[5, 8] = u1
        J[6, 4] = -(b4 - a4 * s1); J[6, 5] = a4; J[6, 6] = u4; J[6, 9] = u1
        J[7, 2] = -(b2 - a2 * s2); J[7, 7] = u3; J[7, 8] = u2
        J[8, 3] = -(b3 - a3 * s2); J[8, 7] = u4; J[8, 9] = u2
        J[9, 4] = c4 * s1; J[9, 5] = -(b4 - c4); J[9, 8] = u4; J[9, 9] = u3
        try:
            xv = xv - np.linalg.solve(J, F)
        except Exception:
            return None
    a0, a1, a2, a3, a4, c4, u1, u2, u3, u4 = xv
    b0 = (M - a0 * s1) / s2
    b1, b2, b3, b4 = M - a1 * s1, M - a2 * s2, M - a3 * s2, M - a4 * s1 - c4
    if min(a0, b0, a1, b1, a2, b2, a3, b3, a4, c4, b4, u1, u2, u3, u4) <= 0.0:
        return None
    return u1 * s1 + u2 * s2 + u3 + u4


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


def _mp_k3(s1, s2, M):
    try:
        b0_0 = min(mp.mpf("0.998"), M / max(s2, M))
        a0 = (M - b0_0 * s2) / s1
        a1 = mp.mpf("0.2")
        a2 = mp.mpf("0.02") if s2 > mp.mpf("0.5") else mp.mpf("0.2")
        u1 = mp.sqrt(max(mp.mpf("1e-12"), 1 - a0 * a0 - a1 * a1))
        u2 = mp.sqrt(max(mp.mpf("1e-12"), 1 - b0_0 * b0_0 - a2 * a2))
        u3 = mp.sqrt(max(mp.mpf("1e-12"), 1 - (M - a1 * s1) ** 2 - (M - a2 * s2) ** 2))
        x = mp.matrix([a0, a1, a2, u1, u2, u3])
        tol = mp.mpf(10) ** (-(mp.mp.dps - 15))
        conv = False
        for _ in range(50):
            a0, a1, a2, u1, u2, u3 = [x[i] for i in range(6)]
            b0, b1, b2 = (M - a0 * s1) / s2, M - a1 * s1, M - a2 * s2
            F = mp.matrix([
                a0 * a0 + a1 * a1 + u1 * u1 - 1,
                b0 * b0 + a2 * a2 + u2 * u2 - 1,
                b1 * b1 + b2 * b2 + u3 * u3 - 1,
                u1 * u2 - a0 * b0, u1 * u3 - a1 * b1, u2 * u3 - a2 * b2,
            ])
            if max(abs(F[i]) for i in range(6)) < tol:
                conv = True
                break
            db0 = -s1 / s2
            J = mp.matrix([
                [2 * a0, 2 * a1, 0, 2 * u1, 0, 0],
                [2 * b0 * db0, 0, 2 * a2, 0, 2 * u2, 0],
                [0, -2 * b1 * s1, -2 * b2 * s2, 0, 0, 2 * u3],
                [-(b0 + a0 * db0), 0, 0, u2, u1, 0],
                [0, -(b1 - a1 * s1), 0, u3, 0, u1],
                [0, 0, -(b2 - a2 * s2), 0, u3, u2],
            ])
            x += mp.lu_solve(J, -F)
        if not conv:
            raise _DomErr()
        a0, a1, a2, u1, u2, u3 = [x[i] for i in range(6)]
        b0, b1, b2 = (M - a0 * s1) / s2, M - a1 * s1, M - a2 * s2
        if min(a0, b0, a1, b1, a2, b2, u1, u2, u3) <= 0:
            raise _DomErr()
        return u1 * s1 + u2 * s2 + u3, (a0, b0, a1, b1, a2, b2, u1, u2, u3)
    except Exception:
        raise _DomErr()


def _mp_k4(s1, s2, M):
    try:
        r = s1 / mp.mpf("6.17e-4")
        x = mp.matrix([
            mp.mpf("2.1e-3") * r, mp.mpf("6.1e-3") * r,
            mp.mpf("1.28e-5") * r * r, mp.mpf("3.8e-5") * r * r,
            mp.mpf("1.8e-2") * r, mp.mpf("7.8e-5") * r * r,
            mp.mpf("0.999"), mp.mpf("2.1e-3") * r,
            mp.mpf("6.1e-3") * r, mp.mpf("1.8e-2") * r,
        ])
        tol = mp.mpf(10) ** (-(mp.mp.dps - 15))
        conv = False
        for _ in range(60):
            a0, a1, a2, a3, a4, c4, u1, u2, u3, u4 = [x[i] for i in range(10)]
            b0 = (M - a0 * s1) / s2
            b1, b2, b3, b4 = M - a1 * s1, M - a2 * s2, M - a3 * s2, M - a4 * s1 - c4
            F = mp.matrix([
                a0 * a0 + a1 * a1 + a4 * a4 + u1 * u1 - 1,
                b0 * b0 + a2 * a2 + a3 * a3 + u2 * u2 - 1,
                b1 * b1 + b2 * b2 + c4 * c4 + u3 * u3 - 1,
                b3 * b3 + b4 * b4 + u4 * u4 - 1,
                u1 * u2 - a0 * b0, u1 * u3 - a1 * b1 + a4 * c4, u1 * u4 - a4 * b4,
                u2 * u3 - a2 * b2, u2 * u4 - a3 * b3, u3 * u4 - c4 * b4,
            ])
            if max(abs(F[i]) for i in range(10)) < tol:
                conv = True
                break
            J = mp.zeros(10, 10)
            db0 = -s1 / s2
            J[0, 0] = 2 * a0; J[0, 1] = 2 * a1; J[0, 4] = 2 * a4; J[0, 6] = 2 * u1
            J[1, 0] = 2 * b0 * db0; J[1, 2] = 2 * a2; J[1, 3] = 2 * a3; J[1, 7] = 2 * u2
            J[2, 1] = -2 * b1 * s1; J[2, 2] = -2 * b2 * s2; J[2, 5] = 2 * c4; J[2, 8] = 2 * u3
            J[3, 3] = -2 * b3 * s2; J[3, 4] = -2 * b4 * s1; J[3, 5] = -2 * b4; J[3, 9] = 2 * u4
            J[4, 0] = -(b0 + a0 * db0); J[4, 6] = u2; J[4, 7] = u1
            J[5, 1] = -(b1 - a1 * s1); J[5, 4] = c4; J[5, 5] = a4; J[5, 6] = u3; J[5, 8] = u1
            J[6, 4] = -(b4 - a4 * s1); J[6, 5] = a4; J[6, 6] = u4; J[6, 9] = u1
            J[7, 2] = -(b2 - a2 * s2); J[7, 7] = u3; J[7, 8] = u2
            J[8, 3] = -(b3 - a3 * s2); J[8, 7] = u4; J[8, 9] = u2
            J[9, 4] = c4 * s1; J[9, 5] = -(b4 - c4); J[9, 8] = u4; J[9, 9] = u3
            x += mp.lu_solve(J, -F)
        if not conv:
            raise _DomErr()
        a0, a1, a2, a3, a4, c4, u1, u2, u3, u4 = [x[i] for i in range(10)]
        b0 = (M - a0 * s1) / s2
        b1, b2, b3, b4 = M - a1 * s1, M - a2 * s2, M - a3 * s2, M - a4 * s1 - c4
        if min(a0, b0, a1, b1, a2, b2, a3, b3, a4, c4, b4, u1, u2, u3, u4) <= 0:
            raise _DomErr()
        return u1 * s1 + u2 * s2 + u3 + u4, (a0, b0, a1, b1, a2, b2, a3, b3, a4, c4, b4, u1, u2, u3, u4)
    except Exception:
        raise _DomErr()


def build_binary_deficit_tree(m, n, work_dps=60):
    """
    Exact Rank-1 Gram-Deficit Binary Tree family for (m, 2m + 1), m >= 6.
    Ranks {P2, P1, P0, K2, K3, K4} + M1 trees in float64 and polishes the winner
    at >=150 dps via safeguarded secant iteration.
    """
    if n != 2 * m + 1 or m < 6:
        return None

    def f_eval_tree(tree, M, cache):
        if tree in cache:
            return cache[tree]
        s1 = f_eval_tree(tree[1], M, cache)
        if s1 is None:
            return None
        s2 = f_eval_tree(tree[2], M, cache)
        if s2 is None:
            return None
        val = _f_m1(s1, s2, M)
        cache[tree] = val
        return val

    def f_solve_root(tA, tB):
        def f(s):
            M = math.sqrt((1.0 - s * s) * 0.5)
            sp1 = math.sqrt(1.0 - M * M)
            cache = {
                ("P2",): s, ("P1",): sp1, ("P0",): 1.0,
                ("K2",): _f_m1(s, sp1, M),
                ("K3",): _f_k3(s, sp1, M),
                ("K4",): _f_k4(s, sp1, M),
            }
            vA = f_eval_tree(tA, M, cache)
            vB = f_eval_tree(tB, M, cache)
            if vA is None or vB is None:
                return None
            return vA + vB - math.sqrt(2.0) * M

        lo, hi = 1e-6, 0.05
        while lo > 1e-12:
            v = f(lo)
            if v is not None and v < 0.0:
                break
            lo *= 0.25
        else:
            return None
        for _ in range(56):
            mid = 0.5 * (lo + hi)
            v = f(mid)
            if v is None or v >= 0.0:
                hi = mid
            else:
                lo = mid
        s_star = 0.5 * (lo + hi)
        v_chk = f(s_star)
        if v_chk is None or abs(v_chk) > 1e-7:
            return None
        return s_star

    cand_pairs = set()
    for sp in (1.5e-2, 5.0e-3, 1.5e-3, 5.0e-4, 2.0e-4, 1.0e-4, 5.0e-5, 2.0e-5):
        Mp = math.sqrt((1.0 - sp * sp) * 0.5)
        sp1p = math.sqrt(1.0 - Mp * Mp)
        Small = {1: (sp, ("P2",))}
        Large = {1: (sp1p, ("P1",))}
        sk2p = _f_m1(sp, sp1p, Mp)
        if sk2p is not None and sk2p < Mp:
            Small[2] = (sk2p, ("K2",))
        sk3p = _f_k3(sp, sp1p, Mp)
        if sk3p is not None and sk3p < Mp:
            Small[3] = (sk3p, ("K3",))
        sk4p = _f_k4(sp, sp1p, Mp)
        if sk4p is not None and sk4p < Mp:
            Small[4] = (sk4p, ("K4",))
        for c in range(2, m):
            if (c - 1) in Small:
                sig = _f_m1(Small[c - 1][0], 1.0, Mp)
                if sig is not None and sig > Mp:
                    if c not in Large or sig < Large[c][0]:
                        Large[c] = (sig, ("M1", Small[c - 1][1], ("P0",)))
            for c1 in range(1, c):
                c2 = c - c1
                if c1 in Small and c2 in Large:
                    sig = _f_m1(Small[c1][0], Large[c2][0], Mp)
                    if sig is not None and sig < Mp:
                        if c not in Small or sig < Small[c][0]:
                            Small[c] = (sig, ("M1", Small[c1][1], Large[c2][1]))
        scored = []
        for cA in range(1, m):
            cB = m - cA
            if cA in Large and cB in Small:
                scored.append((Large[cA][0] + Small[cB][0], Large[cA][1], Small[cB][1]))
        scored.sort(key=lambda x: x[0])
        for _, tA, tB in scored[:3]:
            cand_pairs.add((tA, tB))

    best_f = None
    for tA, tB in cand_pairs:
        s_est = f_solve_root(tA, tB)
        if s_est is not None and (best_f is None or s_est > best_f[0]):
            best_f = (s_est, tA, tB)
    if best_f is None:
        return None
    s_est_f, tA_best, tB_best = best_f

    def tree_uses(tree, tag):
        return tree[0] == tag if len(tree) == 1 else (tree_uses(tree[1], tag) or tree_uses(tree[2], tag))

    use_k2 = tree_uses(tA_best, "K2") or tree_uses(tB_best, "K2")
    use_k3 = tree_uses(tA_best, "K3") or tree_uses(tB_best, "K3")
    use_k4 = tree_uses(tA_best, "K4") or tree_uses(tB_best, "K4")

    def eval_sig_mp(tree, M, cache):
        if tree in cache:
            return cache[tree]
        s1 = eval_sig_mp(tree[1], M, cache)
        s2 = eval_sig_mp(tree[2], M, cache)
        res, _ = _mp_m1(s1, s2, M)
        cache[tree] = res
        return res

    def build_mat_mp(tree, M, base):
        k = tree[0]
        if k in base:
            return base[k]
        R1, w1, c1 = build_mat_mp(tree[1], M, base)
        R2, w2, c2 = build_mat_mp(tree[2], M, base)
        s1 = sum(abs(v) for v in w1)
        s2 = sum(abs(v) for v in w2)
        _, (a, b) = _mp_m1(s1, s2, M)
        rows = [r + [mp.mpf(0)] * c2 for r in R1] + [[mp.mpf(0)] * c1 + r for r in R2]
        rows.append([a * v for v in w1] + [-b * v for v in w2])
        w_new = [b * v for v in w1] + [a * v for v in w2]
        return rows, w_new, c1 + c2

    eff_dps = max(int(work_dps), 150)
    with mp.workdps(eff_dps):
        def f_mp(s):
            M = mp.sqrt((1 - s * s) / 2)
            sp1 = mp.sqrt(1 - M * M)
            cache = {("P2",): s, ("P1",): sp1, ("P0",): mp.mpf(1)}
            if use_k2:
                cache[("K2",)] = _mp_m1(s, sp1, M)[0]
            if use_k3:
                cache[("K3",)] = _mp_k3(s, sp1, M)[0]
            if use_k4:
                cache[("K4",)] = _mp_k4(s, sp1, M)[0]
            return eval_sig_mp(tA_best, M, cache) + eval_sig_mp(tB_best, M, cache) - mp.sqrt(2) * M

        try:
            lo = mp.mpf(repr(float(s_est_f))) * mp.mpf("0.999")
            hi = mp.mpf(repr(float(s_est_f))) * mp.mpf("1.001")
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

            s = (lo + hi) * mp.mpf("0.5")
            M_mp = mp.sqrt((1 - s * s) / 2)
            sp1 = mp.sqrt(1 - M_mp * M_mp)
            lam_mp = mp.mpf(1) / (M_mp * M_mp)
            z = mp.mpf(0)

            base = {
                "P2": ([[M_mp], [M_mp]], [s], 1),
                "P1": ([[M_mp]], [sp1], 1),
                "P0": ([], [mp.mpf(1)], 1),
            }
            if use_k2:
                _, (a2, b2) = _mp_m1(s, sp1, M_mp)
                base["K2"] = ([[M_mp, z], [M_mp, z], [z, M_mp], [a2 * s, -b2 * sp1]], [b2 * s, a2 * sp1], 2)
            if use_k3:
                _, p3 = _mp_k3(s, sp1, M_mp)
                a0, b0, a1, b1, a2_, b2_, u1, u2, u3 = p3
                base["K3"] = (
                    [[M_mp, z, z], [M_mp, z, z], [z, M_mp, z],
                     [a0 * s, -b0 * sp1, z], [a1 * s, z, -b1], [z, a2_ * sp1, -b2_]],
                    [u1 * s, u2 * sp1, u3], 3,
                )
            if use_k4:
                _, p4 = _mp_k4(s, sp1, M_mp)
                a0, b0, a1, b1, a2_, b2_, a3, b3, a4, c4, b4, u1, u2, u3, u4 = p4
                base["K4"] = (
                    [[M_mp, z, z, z], [M_mp, z, z, z], [z, M_mp, z, z],
                     [-a0 * s, -b0 * sp1, z, z], [a1 * s, z, -b1, z],
                     [z, -a2_ * sp1, -b2_, z], [z, -a3 * sp1, z, -b3], [a4 * s, z, c4, -b4]],
                    [u1 * s, -u2 * sp1, u3, u4], 4,
                )

            RA, wA, cA = build_mat_mp(tA_best, M_mp, base)
            RB, wB, cB = build_mat_mp(tB_best, M_mp, base)
            inv_s2 = mp.mpf(1) / mp.sqrt(2)
            U_mp = (
                [r + [z] * cB for r in RA]
                + [[z] * cA + r for r in RB]
                + [
                    [inv_s2 * v for v in wA] + [inv_s2 * v for v in wB],
                    [inv_s2 * v for v in wA] + [-inv_s2 * v for v in wB],
                ]
            )

            ortho_res = mp.mpf(0)
            for p in range(m):
                for q in range(p, m):
                    dot = mp.fsum(U_mp[i][p] * U_mp[i][q] for i in range(n))
                    err = abs(dot - (mp.mpf(1) if p == q else mp.mpf(0)))
                    if err > ortho_res:
                        ortho_res = err
            l1_res = max(abs(mp.fsum(abs(U_mp[i][j]) for j in range(m)) - M_mp) for i in range(n))
            if ortho_res > mp.mpf("1e-25") or l1_res > mp.mpf("1e-25"):
                return None

            U_float = [[float(val) for val in row] for row in U_mp]
            U_str = [[mp.nstr(val, 130) for val in row] for row in U_mp]
            meta = {
                "seed_label": f"BinaryDeficitTree({m},q=2,r=1)",
                "lam_mp_str": mp.nstr(lam_mp, 50),
                "M_mp_str": mp.nstr(M_mp, 50),
                "delta_mp_str": mp.nstr(lam_mp - mp.mpf(2), 50),
                "lam_float": float(lam_mp),
                "M_float": float(M_mp),
                "ortho_res_mp": mp.nstr(ortho_res, 6),
                "l1_res_mp": mp.nstr(l1_res, 6),
            }
            return {"U_float": U_float, "U_mp": U_mp, "U_str": U_str, "lam_mp": lam_mp, "M_mp": M_mp, "meta": meta}
        except _DomErr:
            return None
