#!/usr/bin/env python3
"""
Exact Rational and 55-Digit Interval Verification for Adversarial-Order OCRS
Upper Bounds on the General-Graph Matching Polytope.

Verifies:
1. Graph simplicity (no self-loops, no parallel edges, |V_k| = 2k+4, |E_k| = 6k+6)
   and explicit Edmonds matching polytope membership via a convex combination of
   2k+2 perfect matchings and 2k+2 singleton probe matchings (checked edge-by-edge).
2. Exact rational backward-induction Bellman MDP upper bound U_k(W*)/D_k(W*) for
   k = 120 (n = 244, |E| = 726) and k = 200 (n = 404, |E| = 1206), formatted with
   certified directed rounding (exact integer floor/ceiling) and exact rational checks.
3. Exact integer inequality (3 - 2*c_UB) > 0 and (3 - 2*c_UB)^2 - 5 > 0 proving
   c_UB < (3 - sqrt(5))/2 with zero floating-point error.
4. 55-digit outward-rounded mpmath.iv enclosure of the k -> infinity Poisson limit
   on y in [0, 1] over 16384 = 2^14 exact dyadic subintervals, formatted with
   certified outward decimal rounding, proving c_inf <= 0.381653339546 < (3 - sqrt(5))/2.
"""

from fractions import Fraction
import json
import platform
from mpmath import mp, iv

mp.dps = 55
iv.dps = 55

W_INT = (10340, 23897, 24571, 4632, 25083, 25709, 23876, 27119, 27119, 4052, 580, 4492)
w_S1, w0, w1, w2, w3, w4, w5, w6, w_v1v2, w_usu, w_usw, w_wu = [Fraction(x) for x in W_INT]
LAM = Fraction(4, 5)
GAMMA = Fraction(999999, 1000000)

# Core vertex bitmask encoding: bit 0 = w, bit 1 = u*, bit 2 = v1, bit 3 = v2.
MASKS = [1 | 4, 1 | 8, 2, 2 | 4, 2 | 8, 4, 8]
W_STAGE = [w0, w1, w2, w3, w4, w5, w6]


def fmt_scaled_int(n_int, digits):
    """Format a non-negative scaled integer n_int representing n_int / 10^digits."""
    assert n_int >= 0
    s = str(n_int).rjust(digits + 1, "0")
    return f"{s[:-digits]}.{s[-digits:]}"


def fmt_frac_down(fr, digits=15):
    """Exact directed-downward decimal string <= fr."""
    assert fr >= 0
    scale = 10 ** digits
    n_int = (fr.numerator * scale) // fr.denominator
    out = fmt_scaled_int(n_int, digits)
    assert Fraction(out) <= fr
    return out


def fmt_frac_up(fr, digits=15):
    """Exact directed-upward decimal string >= fr."""
    assert fr >= 0
    scale = 10 ** digits
    n_int = -((-fr.numerator * scale) // fr.denominator)
    out = fmt_scaled_int(n_int, digits)
    assert Fraction(out) >= fr
    return out


def fmt_iv_down(x_iv, digits=15):
    """Certified outward-downward decimal string <= x_iv.a."""
    scale = iv.mpf(10 ** digits)
    lo_scaled = x_iv.a * scale
    n_int = int(mp.floor(mp.mpf(lo_scaled.a.mid)))
    while iv.mpf(n_int) / scale > x_iv.a:
        n_int -= 1
    out = fmt_scaled_int(n_int, digits)
    assert iv.mpf(Fraction(out).numerator) / iv.mpf(Fraction(out).denominator) <= x_iv.a
    return out


def fmt_iv_up(x_iv, digits=15):
    """Certified outward-upward decimal string >= x_iv.b."""
    scale = iv.mpf(10 ** digits)
    hi_scaled = x_iv.b * scale
    n_int = int(mp.ceil(mp.mpf(hi_scaled.b.mid)))
    while iv.mpf(n_int) / scale < x_iv.b:
        n_int += 1
    out = fmt_scaled_int(n_int, digits)
    assert iv.mpf(Fraction(out).numerator) / iv.mpf(Fraction(out).denominator) >= x_iv.b
    return out


def canon_edge(u, v):
    assert u != v, f"Self-loop detected on {u}"
    return (u, v) if u < v else (v, u)


def verify_graph_and_polytope(k, lam, gamma):
    """Explicitly construct G_k, check simplicity, and verify x^(k,gamma) in P_match(G_k)."""
    eps = (1 - gamma) / (2 * k + 2)
    assert eps > 0

    vertices = ["w", "u*", "v1", "v2"] + [f"u{i}" for i in range(1, k + 1)] + [f"z{i}" for i in range(1, k + 1)]
    assert len(set(vertices)) == 2 * k + 4

    x1 = gamma * (1 - lam / k)
    x2 = gamma / 2
    x3 = gamma * lam / k
    x4 = gamma * (1 - lam) / 2
    x5 = gamma * lam / (2 * k)

    target = {}

    def add_edge(u, v, prob):
        e = canon_edge(u, v)
        assert e not in target, f"Duplicate edge {e}"
        target[e] = prob

    # Stage 1
    for i in range(1, k + 1):
        add_edge(f"u{i}", f"z{i}", x1)
    # Stage 2
    add_edge("w", "v1", x2)
    add_edge("w", "v2", x2)
    # Stage 3
    for i in range(1, k + 1):
        add_edge("u*", f"z{i}", x3)
    # Stage 4
    add_edge("u*", "v1", x4)
    add_edge("u*", "v2", x4)
    # Stage 5
    for i in range(1, k + 1):
        add_edge(f"u{i}", "v1", x5)
    for i in range(1, k + 1):
        add_edge(f"u{i}", "v2", x5)
    # Stage 6 (probe edges)
    probe_edges = [canon_edge("v1", "v2"), canon_edge("u*", "w")]
    for i in range(1, k + 1):
        probe_edges.append(canon_edge("u*", f"u{i}"))
    for i in range(1, k + 1):
        probe_edges.append(canon_edge("w", f"u{i}"))
    for e in probe_edges:
        add_edge(e[0], e[1], eps)

    assert len(target) == 6 * k + 6

    # Build explicit convex combination of matchings
    w_Mi = gamma * lam / (2 * k)
    w_M0 = gamma * (1 - lam) / 2
    marginals = {e: Fraction(0) for e in target}
    total_weight = Fraction(0)

    def add_matching(edges, weight, expect_perfect=False):
        nonlocal total_weight
        assert weight > 0
        used = set()
        for u, v in edges:
            e = canon_edge(u, v)
            assert e in target, f"Edge {e} not in G_k"
            assert u not in used and v not in used, f"Not a valid matching at {e}"
            used.add(u)
            used.add(v)
            marginals[e] += weight
        if expect_perfect:
            assert len(used) == 2 * k + 4
        total_weight += weight

    for i in range(1, k + 1):
        base = [(f"u{r}", f"z{r}") for r in range(1, k + 1) if r != i]
        add_matching([("w", "v1"), ("u*", f"z{i}"), (f"u{i}", "v2")] + base, w_Mi, expect_perfect=True)
        add_matching([("w", "v2"), ("u*", f"z{i}"), (f"u{i}", "v1")] + base, w_Mi, expect_perfect=True)

    all_sat = [(f"u{r}", f"z{r}") for r in range(1, k + 1)]
    add_matching([("w", "v1"), ("u*", "v2")] + all_sat, w_M0, expect_perfect=True)
    add_matching([("w", "v2"), ("u*", "v1")] + all_sat, w_M0, expect_perfect=True)

    for e in probe_edges:
        add_matching([e], eps, expect_perfect=False)

    assert total_weight == 1, f"Convex weights sum to {total_weight} != 1"
    for e, prob in target.items():
        assert marginals[e] == prob, f"Marginal mismatch on {e}: {marginals[e]} != {prob}"

    return True


def verify_finite_k(k):
    assert verify_graph_and_polytope(k, LAM, GAMMA)
    x1 = GAMMA * (1 - LAM / k)
    x2 = GAMMA / 2
    x3 = GAMMA * LAM / k
    x4 = GAMMA * (1 - LAM) / 2
    x5 = GAMMA * LAM / (2 * k)

    D = (
        w_S1 * x1
        + (w0 + w1) * x2
        + w2 * (k * x3)
        + (w3 + w4) * x4
        + (w5 + w6) * (k * x5)
        + w_v1v2
        + w_usu
        + w_usw
        + w_wu
    )

    U = Fraction(0)
    best_j = -1
    for j in range(k + 1):
        q3 = 1 - (1 - x3) ** j
        q5 = 1 - (1 - x5) ** j
        ps = [x2, x2, q3, x4, x4, q5, q5]
        jk = Fraction(j, k)
        V = [Fraction(0)] * 16
        for S in range(16):
            r = Fraction(0)
            if not (S & 4) and not (S & 8):
                r += w_v1v2
            if not (S & 2):
                r += w_usu * jk
            if not (S & 2) and not (S & 1):
                r += w_usw
            if not (S & 1):
                r += w_wu * jk
            V[S] = r
        for t in range(6, -1, -1):
            mt, pt, wt = MASKS[t], ps[t], W_STAGE[t]
            Vnew = [Fraction(0)] * 16
            for S in range(16):
                if (S & mt) == 0:
                    gain = wt + V[S | mt] - V[S]
                    Vnew[S] = V[S] + pt * gain if gain > 0 else V[S]
                else:
                    Vnew[S] = V[S]
            V = Vnew
        val = w_S1 * (1 - jk) + V[0]
        if val > U:
            U = val
            best_j = j

    c_ub = U / D
    # Exact integer algebra check: c_ub < (3 - sqrt(5))/2 <=> 3 - 2*c_ub > 0 and (3 - 2*c_ub)^2 - 5 > 0
    assert (3 - 2 * c_ub) > 0
    assert (3 - 2 * c_ub) ** 2 - 5 > 0

    c_lo_15 = fmt_frac_down(c_ub, 15)
    c_hi_15 = fmt_frac_up(c_ub, 15)
    c_hi_12 = fmt_frac_up(c_ub, 12)

    bench_iv = (iv.mpf(3) - iv.sqrt(iv.mpf(5))) / iv.mpf(2)
    bench_lo_12 = fmt_iv_down(bench_iv, 12)
    assert Fraction(c_hi_15) < Fraction(bench_lo_12)

    print(
        f"[PASS] G_{k} (n={2*k+4}, |E|={6*k+6}): "
        f"c_UB <= {c_hi_12} < {bench_lo_12} <= (3-sqrt(5))/2 "
        f"(best_j={best_j}, directed rounding)"
    )
    return {
        "k": k,
        "n": 2 * k + 4,
        "m_edges": 6 * k + 6,
        "best_j": best_j,
        "c_UB_lower_directed": c_lo_15,
        "c_UB_upper_directed": c_hi_15,
        "exact_fraction_bit_lengths": [c_ub.numerator.bit_length(), c_ub.denominator.bit_length()],
        "exact_integer_gap_positive": True,
    }


def verify_asymptotic_iv(n_grid=16384):
    """55-digit outward-rounded interval certification of the k -> infinity Poisson limit."""
    lam_iv = iv.mpf(4) / iv.mpf(5)
    w_iv = [iv.mpf(x) for x in W_INT]
    wS1, W0, W1, W2, W3, W4, W5, W6, wvv, wuu, wuw, wwu = w_iv
    Wst = [W0, W1, W2, W3, W4, W5, W6]

    D_inf = (
        wS1
        + (W0 + W1) / iv.mpf(2)
        + W2 * lam_iv
        + (W3 + W4) * (iv.mpf(1) - lam_iv) / iv.mpf(2)
        + (W5 + W6) * lam_iv / iv.mpf(2)
        + wvv
        + wuu
        + wuw
        + wwu
    )

    n_iv = iv.mpf(n_grid)
    max_val_hi = mp.mpf(0)
    argmax_bin = -1
    for idx in range(n_grid):
        y_lo = (iv.mpf(idx) / n_iv).a
        y_hi = (iv.mpf(idx + 1) / n_iv).b
        y = iv.mpf([y_lo, y_hi])
        q3 = iv.mpf(1) - iv.exp(-lam_iv * y)
        q5 = iv.mpf(1) - iv.exp(-lam_iv * y / iv.mpf(2))
        ps = [
            iv.mpf(1) / iv.mpf(2),
            iv.mpf(1) / iv.mpf(2),
            q3,
            (iv.mpf(1) - lam_iv) / iv.mpf(2),
            (iv.mpf(1) - lam_iv) / iv.mpf(2),
            q5,
            q5,
        ]
        V = [iv.mpf(0)] * 16
        for S in range(16):
            r = iv.mpf(0)
            if not (S & 4) and not (S & 8):
                r += wvv
            if not (S & 2):
                r += wuu * y
            if not (S & 2) and not (S & 1):
                r += wuw
            if not (S & 1):
                r += wwu * y
            V[S] = r
        for t in range(6, -1, -1):
            mt, pt, wt = MASKS[t], ps[t], Wst[t]
            Vnew = [iv.mpf(0)] * 16
            for S in range(16):
                if (S & mt) == 0:
                    gain = wt + V[S | mt] - V[S]
                    g_pos = iv.mpf([max(mp.mpf(0), gain.a), max(mp.mpf(0), gain.b)])
                    Vnew[S] = V[S] + pt * g_pos
                else:
                    Vnew[S] = V[S]
            V = Vnew
        val = wS1 * (iv.mpf(1) - y) + V[0]
        if val.b > max_val_hi:
            max_val_hi = val.b
            argmax_bin = idx

    c_inf_ub = iv.mpf(max_val_hi) / D_inf
    bench_iv = (iv.mpf(3) - iv.sqrt(iv.mpf(5))) / iv.mpf(2)
    assert c_inf_ub.b < bench_iv.a

    c_inf_hi_15 = fmt_iv_up(c_inf_ub, 15)
    c_inf_hi_12 = fmt_iv_up(c_inf_ub, 12)
    bench_lo_15 = fmt_iv_down(bench_iv, 15)
    bench_lo_12 = fmt_iv_down(bench_iv, 12)
    assert Fraction(c_inf_hi_15) < Fraction(bench_lo_15)

    print(
        f"[PASS] Asymptotic G_inf(4/5) ({n_grid}-bin dyadic iv enclosure): "
        f"c_inf <= {c_inf_hi_12} < {bench_lo_12} <= (3-sqrt(5))/2 "
        f"(argmax_bin={argmax_bin}, directed rounding)"
    )
    return {
        "n_grid": n_grid,
        "argmax_bin": argmax_bin,
        "c_inf_upper_directed": c_inf_hi_15,
        "benchmark_lower_directed": bench_lo_15,
    }


def main():
    res120 = verify_finite_k(120)
    res200 = verify_finite_k(200)
    res_inf = verify_asymptotic_iv(16384)
    cert = {
        "parameters": {
            "lambda": "4/5",
            "gamma": "999999/1000000",
            "dual_weights": list(W_INT),
        },
        "finite_G120": res120,
        "finite_G200": res200,
        "asymptotic_G_inf": res_inf,
        "environment": {
            "python_version": platform.python_version(),
            "mpmath_version": __import__("mpmath").__version__,
        },
    }
    with open("ocrs_matching_certificate.json", "w", encoding="utf-8") as f:
        json.dump(cert, f, indent=2)
    print("ALL OCRS VERIFICATION CHECKS PASSED WITH ZERO ERRORS.")


if __name__ == "__main__":
    main()
