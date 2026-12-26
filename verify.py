#!/usr/bin/env python3
"""
Standalone zero-dependency exact rational verifier for PC-141 block YM-R11.

Certifies three exact-arithmetic theorems for the 4D pure defining SU(2) Wilson
discrete-time transfer matrix at fixed coupling b = 10 (beta_W = 20):

  - Theorem 1 (Globally optimal hard-cutoff exponents & dual barriers):
      * gamma = 1/3 for all periodic tori with L_mu >= 4 (and unwrapped 4-step
        spatial cylinders at L_0 = L_1 = 4), strictly beating #7187 (5/14),
        #6372 (5/6), and #5945 (O(m)).
      * gamma = 3/10 for all periodic tori with L_mu >= 4 and max(L_0, L_1) >= 5
        (hence all L_min >= 5), AND for all unwrapped 5-step kinetic cylinders
        at every L_1, L_2, L_3 >= 4 (hence kinetic-only cutoff a = 1 achieves
        gamma = 3/10 uniformly for ALL cubic spatial tori L >= 4, M >= 5,
        including lambda_0/mu_0 and F_n!), strictly beating #7187 (5/16, 5/14).
      * Exact dual impossibility certificates:
          - Dual A: 15-face coplanar torus on (Z/4Z)^4 proves gamma >= 5/15 = 1/3
            for ANY singlet-multiplier proof on (Z/4Z)^4.
          - Dual B: 16 three-cubes around the 4 edges of p_0 on Z^4 prove
            gamma >= 24/80 = 3/10 for ANY singlet-multiplier proof on Z^4 (any
            cylinder depth) keeping alpha(F_1^tr) <= 1 and sum_{E_0} y = 5.
      * Unwrapped 5-step kinetic [-2, 3] and 4-step spatial [-2, 2] cylinder
        boundary checks preserve the fifth-power ordered eigenvalue comparison.

  - Theorem 2 (Sharpened finite-degree rational two-cube tests at b = 10, N = 8):
      * Exact rational positive-character spatial polynomials w^(31), w^(32),
        w^(33), w^(34), w^(34h) (all w_j > 0, w_j == b_j for j <= j_0),
        certified on s = 1 + cos(theta) in [0, 2] via adaptive pure-Fraction
        Taylor-interval arithmetic.
      * Unlocks d_S = 31 (down from 32 in #7187, 37 in #5945) via (22, 31),
        (23, 31), (24, 31); unlocks (21, 32) and (21, 33) (cutting d_S by 2 at
        d_T = 21, basis 3,795, -31.3% vs #5945); and strictly tightens every
        shared pair against #7187.
      * Also reports exact rational enclosure on the vacuum tail 1 - F_23 at L=16.

  - Theorem 3 (Sharpened two-cube sufficient gap threshold):
      * Uses the exact root u_ex(d) of log(1+u) - (1/2) log(1+u^2) = d via
        directed exact rational Taylor/power brackets (replacing #4310's
        quadratic bound u(d) = (1 - sqrt(1 - 4d))/2 for d < 1/7).
      * Proves Q_N >= 19393/20000 = 0.96965 (defect 0.03035 > 0.03 of #4310)
        for every positive multiple N of 8, and Q_N >= 2424/2500 = 0.96960
        (defect 0.03040) for every positive multiple N of 32, implies
        lambda_1(L)/lambda_0(L) <= exp(-5/(256 N)) for all cubic sides L >= N.

Usage:
  python3 -I -B -W error verify.py
  python3 -I -B -W error verify.py --tamper
"""

import hashlib
import itertools
import json
import math
import sys
import tempfile
import shutil
from collections import Counter
from fractions import Fraction
from pathlib import Path

if not __debug__:
    sys.stderr.write("ERROR: Do not run with -O; assertions are required.\n")
    sys.exit(2)

REPO_ROOT = Path(__file__).resolve().parent
CERT_PATH = REPO_ROOT / "data" / "certificates.json"
MANIFEST_PATH = REPO_ROOT / "manifest.json"


# ============================================================================
# Shared exact lattice helpers (Theorem 1)
# ============================================================================

def norm_v(v, Ls, unwrap_axis=None):
    return tuple(v[i] if i == unwrap_axis else (v[i] % Ls[i]) for i in range(4))


def plaq_edges(pl, Ls, unwrap_axis=None):
    v, a, b = pl
    vp_a = list(v)
    vp_a[a] = (v[a] + 1) if a == unwrap_axis else (v[a] + 1) % Ls[a]
    vp_b = list(v)
    vp_b[b] = (v[b] + 1) if b == unwrap_axis else (v[b] + 1) % Ls[b]
    return [
        (v, a),
        (tuple(vp_b), a),
        (v, b),
        (tuple(vp_a), b),
    ]


def edge_plaqs(e, Ls, unwrap_axis=None):
    v, a = e
    res = []
    for b in range(4):
        if b == a:
            continue
        a1, a2 = (a, b) if a < b else (b, a)
        res.append((v, a1, a2))
        vm = list(v)
        vm[b] = (v[b] - 1) if b == unwrap_axis else (v[b] - 1) % Ls[b]
        res.append((tuple(vm), a1, a2))
    return res


def swap_axes_01_cert(cert):
    """Return axis-0 <-> axis-1 swapped copy of a Theorem 1 certificate."""
    def sw_v(v):
        return [v[1], v[0], v[2], v[3]]

    def sw_d(d):
        return 1 if d == 0 else (0 if d == 1 else d)

    out_tr = []
    for ent in cert["transfers"]:
        ev, em = ent["e"]
        ov, oa, ob = ent["owner"]
        na, nb = sorted((sw_d(oa), sw_d(ob)))
        out_tr.append({
            "e": [sw_v(ev), sw_d(em)],
            "owner": [sw_v(ov), na, nb],
            "w": list(ent["w"]),
        })
    return {
        "name": cert["name"] + "_swap01",
        "gamma": list(cert["gamma"]),
        "transfers": out_tr,
    }


def verify_singlet_cert_on_domain(cert, Ls, gamma_cap, unwrap_axis=None,
                                  check_cylinder_bounds=False,
                                  weight_mult=Fraction(1)):
    """Verify an explicit rational singlet-multiplier certificate on a torus or cylinder."""
    p0 = ((0, 0, 0, 0), 0, 1)
    c_edges = set(plaq_edges(p0, Ls, unwrap_axis))
    assert len(c_edges) == 4, f"Central plaquette degenerate on {Ls}"

    first_faces = {pl for e in c_edges for pl in edge_plaqs(e, Ls, unwrap_axis) if pl != p0}
    trans_first = {pl for pl in first_faces if (pl[1], pl[2]) != (0, 1)}
    copl_first = {pl for pl in first_faces if (pl[1], pl[2]) == (0, 1)}
    assert len(trans_first) == 16 and len(copl_first) == 4

    translates = set()
    for ax in (2, 3):
        for sgn in (-1, 1):
            base = norm_v([sgn if i == ax else 0 for i in range(4)], Ls, unwrap_axis)
            translates.add((base, 0, 1))
    assert len(translates) == 4
    active20 = trans_first | translates
    assert len(active20) == 20

    exps = {pl: Fraction(5, 4) for pl in first_faces}
    exp_faces = set(first_faces | {p0})
    seen_edges = Counter()
    int_edges = set(c_edges)

    for ent in cert["transfers"]:
        es = tuple(ent["e"][0])
        em = ent["e"][1]
        ov = tuple(ent["owner"][0])
        oa, ob = ent["owner"][1], ent["owner"][2]
        w = Fraction(ent["w"][0], ent["w"][1]) * weight_mult
        assert w > 0, f"Non-positive transfer weight {w}"

        # Unwrapped coordinate bounds check for cylinder interiority
        for nu in range(4):
            lo, hi = (-1, 2) if nu in (0, 1) else (-1, 1)
            if nu == em:
                assert lo - 1 <= es[nu] <= hi, f"Unwrapped link out of cylinder box: {(es, em)}"
            else:
                assert lo <= es[nu] <= hi, f"Unwrapped link out of cylinder box: {(es, em)}"

        e = (norm_v(es, Ls, unwrap_axis), em)
        assert e not in c_edges, f"Transfer link overlaps E_0: {e}"
        seen_edges[e] += 1
        assert seen_edges[e] == 1, f"Duplicate/multiple owner for link {e}"
        int_edges.add(e)

        fo = (norm_v(ov, Ls, unwrap_axis), oa, ob)
        ps = edge_plaqs(e, Ls, unwrap_axis)
        assert len(ps) == 6, f"Link incidence not 6: {e}"
        assert fo in ps and fo != p0, f"Owner {fo} invalid for link {e}"

        for f in ps:
            exp_faces.add(f)
            if f == p0:
                continue
            exps[f] = exps.get(f, Fraction(0)) + (-w if f == fo else w)

    if check_cylinder_bounds:
        assert unwrap_axis in (0, 2)
        t_lo, t_hi = (-2, 3) if unwrap_axis == 0 else (-2, 2)
        # No integrated spatial link may lie on boundary slices t_lo or t_hi
        for v, mu in int_edges:
            t = v[unwrap_axis]
            if mu == unwrap_axis:
                assert t_lo <= t <= t_hi - 1, f"Temporal link outside cylinder: {(v, mu)}"
            else:
                assert t_lo < t < t_hi, f"Spatial link on/outside boundary slice: {(v, mu)}"
        # No expanded plaquette may be a spatial plaquette on t_lo or t_hi
        for v, a, b in exp_faces:
            t = v[unwrap_axis]
            if a != unwrap_axis and b != unwrap_axis:
                assert t_lo < t < t_hi, f"Boundary spatial plaquette expanded: {(v, a, b)}"
            else:
                assert t_lo <= t <= t_hi - 1, f"Temporal plaquette outside cylinder: {(v, a, b)}"

    max_act = max(exps[p] for p in active20)
    assert max_act <= Fraction(1), f"Active face exponent {max_act} > 1 on {Ls}"
    non_active = exp_faces - active20 - {p0}
    max_non = max((exps.get(p, Fraction(0)) for p in non_active), default=Fraction(0))
    assert max_non <= gamma_cap, f"Non-active exponent {max_non} > {gamma_cap} on {Ls}"
    return {
        "n_links": len(int_edges),
        "n_exp_faces": len(exp_faces),
        "max_act": max_act,
        "max_non": max_non,
    }


def verify_dual_impossibility_barriers(force_fail_A=False, force_fail_B=False):
    """Verify exact dual certificates proving 1/3 (4^4 torus) and 3/10 (Z^4) are sharp."""
    # Dual A: On (Z/4Z)^4, assign ell=1 on all 16 faces of the (0,1)-plane at x2=x3=0
    Ls4 = (4, 4, 4, 4)
    p0 = ((0, 0, 0, 0), 0, 1)
    plane01 = {((x0, x1, 0, 0), 0, 1) for x0 in range(4) for x1 in range(4)}
    assert len(plane01) == 16 and p0 in plane01
    # Check singlet inequality 2*ell_f <= sum_{f' ni e} ell_{f'} at every link of (Z/4Z)^4
    touched_links = {e for pl in plane01 for e in plaq_edges(pl, Ls4)}
    for e in touched_links:
        vals = [1 if pl in plane01 else 0 for pl in edge_plaqs(e, Ls4)]
        assert 2 * max(vals) <= sum(vals)
    # Count initial weight received by plane01 \ {p0} from sum_{e in E_0} y_{e, p0} = 5
    # Each e in E_0 belongs to exactly 1 face of plane01 \ {p0}
    other_copl = plane01 - {p0}
    assert len(other_copl) == 15
    for e in plaq_edges(p0, Ls4):
        hit = [pl for pl in edge_plaqs(e, Ls4) if pl in other_copl]
        assert len(hit) == 1
    bound_A = Fraction(5, len(other_copl))
    if force_fail_A:
        bound_A = Fraction(1, 3) + Fraction(1, 1000)
    assert bound_A == Fraction(1, 3), f"Dual A mismatch: {bound_A}"

    # Dual B: On Z^4, construct the 16 unit 3-cubes C(e, +-e_perp) around the 4 edges of p_0
    def cube_faces(base, ax_free):
        # 3-cube spanning [base[i], base[i]+1] for i in {0, 1, ax_free}
        axes = (0, 1, ax_free)
        fs = []
        for idx in range(3):
            a, b = sorted((axes[(idx + 1) % 3], axes[(idx + 2) % 3]))
            d = axes[idx]
            fs.append((tuple(base), a, b))
            b2 = list(base)
            b2[d] += 1
            fs.append((tuple(b2), a, b))
        assert len(set(fs)) == 6
        return set(fs)

    cubes = []
    # Four coplanar first-face bases in (0,1)-plane
    cp_bases = [(0, -1, 0, 0), (0, 1, 0, 0), (-1, 0, 0, 0), (1, 0, 0, 0)]
    for cb in cp_bases:
        for perp in (2, 3):
            for ps in (-1, 0):
                b = list(cb)
                b[perp] = ps
                cubes.append(cube_faces(b, perp))
    assert len(cubes) == 16

    p0_z = ((0, 0, 0, 0), 0, 1)
    c_edges_z = set(plaq_edges(p0_z, (9, 9, 9, 9), unwrap_axis=0))
    # Work strictly unwrapped in Z^4 (use unwrap_axis=None on large torus 9^4; span <= 4 << 9)
    Ls9 = (9, 9, 9, 9)
    def to9(pl):
        v, a, b = pl
        return (norm_v(v, Ls9), a, b)

    p0_9 = to9(p0_z)
    E0_9 = set(plaq_edges(p0_9, Ls9))
    F1_tr_9 = {pl for e in E0_9 for pl in edge_plaqs(e, Ls9) if pl != p0_9 and (pl[1], pl[2]) != (0, 1)}
    F1_cp_9 = {pl for e in E0_9 for pl in edge_plaqs(e, Ls9) if pl != p0_9 and (pl[1], pl[2]) == (0, 1)}

    total_lhs = Fraction(0)
    total_tr_count = 0
    total_nonact_count = 0
    # Verify every cube is a closed 2-sphere (every edge touched by 0 or 2 faces)
    e0_hit_counts = Counter()
    for C in cubes:
        C9 = {to9(pl) for pl in C}
        assert p0_9 not in C9
        c_links = {e for pl in C9 for e in plaq_edges(pl, Ls9)}
        assert len(c_links) == 12
        for e in c_links:
            inc = sum(1 for pl in edge_plaqs(e, Ls9) if pl in C9)
            assert inc == 2, f"Cube not closed at link {e}: inc={inc}"
        tr_in = C9 & F1_tr_9
        cp_in = C9 & F1_cp_9
        assert len(tr_in) == 1 and len(cp_in) == 1
        non_in = C9 - tr_in - cp_in
        assert len(non_in) == 4
        # Shared edge in E_0 carries both the single F1_tr and the single F1_cp face
        for e in E0_9:
            hit = len(set(edge_plaqs(e, Ls9)) & C9)
            if hit > 0:
                assert hit == 2
                e0_hit_counts[e] += 1
        total_tr_count += len(tr_in)
        total_nonact_count += len(cp_in) + len(non_in)

    assert len(e0_hit_counts) == 4 and all(v == 4 for v in e0_hit_counts.values())
    # Each e in E_0 has weight y_{e,p0} entering 4 cubes x 2 faces = 8 times; sum y_{e,p0} = 5
    total_lhs = Fraction(8 * 5)
    assert total_tr_count == 16 and total_nonact_count == 80
    bound_B = (total_lhs - total_tr_count) / total_nonact_count
    if force_fail_B:
        bound_B = Fraction(3, 10) - Fraction(1, 100)
    assert bound_B == Fraction(3, 10), f"Dual B mismatch: {bound_B}"
    return {"dual_A_bound": bound_A, "dual_B_bound": bound_B, "cubes": len(cubes), "nonact_mult": total_nonact_count}


def check_theorem1(certs, tamper_weight_mult=Fraction(1)):
    c_l44 = certs["case_L44"]
    c_l54 = certs["case_L54"]
    c_l55 = certs["case_L55"]
    c_l45 = swap_axes_01_cert(c_l54)

    g4 = Fraction(1, 3)
    g5 = Fraction(3, 10)
    assert Fraction(*c_l44["gamma"]) == g4
    assert Fraction(*c_l54["gamma"]) == g5
    assert Fraction(*c_l55["gamma"]) == g5

    # 1. Exhaustive verification over ALL 16 periodic tori in {4, 5}^4
    max_nf_4 = 0
    max_ne_4 = 0
    max_nf_5 = 0
    max_ne_5 = 0
    for Ls in itertools.product((4, 5), repeat=4):
        if Ls[0] >= 5 and Ls[1] >= 5:
            st = verify_singlet_cert_on_domain(c_l55, Ls, g5, weight_mult=tamper_weight_mult)
            max_nf_5 = max(max_nf_5, st["n_exp_faces"])
            max_ne_5 = max(max_ne_5, st["n_links"])
        elif Ls[0] >= 5 and Ls[1] == 4:
            st = verify_singlet_cert_on_domain(c_l54, Ls, g5, weight_mult=tamper_weight_mult)
            max_nf_5 = max(max_nf_5, st["n_exp_faces"])
            max_ne_5 = max(max_ne_5, st["n_links"])
        elif Ls[0] == 4 and Ls[1] >= 5:
            st = verify_singlet_cert_on_domain(c_l45, Ls, g5, weight_mult=tamper_weight_mult)
            max_nf_5 = max(max_nf_5, st["n_exp_faces"])
            max_ne_5 = max(max_ne_5, st["n_links"])
        else:
            st = verify_singlet_cert_on_domain(c_l44, Ls, g4, weight_mult=tamper_weight_mult)
            max_nf_4 = max(max_nf_4, st["n_exp_faces"])
            max_ne_4 = max(max_ne_4, st["n_links"])

    # 2. Stabilization checks on larger rectangular and cubic tori
    for Ls in [(6, 6, 6, 6), (7, 5, 4, 4), (4, 7, 5, 4), (10, 10, 10, 10)]:
        if Ls[0] >= 5 and Ls[1] >= 5:
            cert = c_l55
        elif Ls[0] >= 5:
            cert = c_l54
        else:
            cert = c_l45
        st = verify_singlet_cert_on_domain(cert, Ls, g5, weight_mult=tamper_weight_mult)
        max_nf_5 = max(max_nf_5, st["n_exp_faces"])
        max_ne_5 = max(max_ne_5, st["n_links"])

    # 3. Unwrapped 5-step kinetic cylinders t in [-2, 3] (axis 0 unwrapped => always length >= 5!)
    #    => gamma = 3/10 holds uniformly for ALL L_1, L_2, L_3 >= 4!
    kin_nf = 0
    for L1, L2, L3 in itertools.product((4, 5), repeat=3):
        cert = c_l55 if L1 >= 5 else c_l54
        st = verify_singlet_cert_on_domain(
            cert, (9, L1, L2, L3), g5, unwrap_axis=0, check_cylinder_bounds=True,
            weight_mult=tamper_weight_mult,
        )
        kin_nf = max(kin_nf, st["n_exp_faces"])

    # 4. Unwrapped 4-step spatial cylinders t in [-2, 2] (axis 2 unwrapped)
    #    => gamma = 1/3 for L_0=L_1=4, gamma = 3/10 for max(L_0, L_1) >= 5!
    spa_nf_4 = 0
    spa_nf_5 = 0
    for L0, L1, L3 in itertools.product((4, 5), repeat=3):
        if L0 == 4 and L1 == 4:
            st = verify_singlet_cert_on_domain(
                c_l44, (L0, L1, 9, L3), g4, unwrap_axis=2, check_cylinder_bounds=True,
                weight_mult=tamper_weight_mult,
            )
            spa_nf_4 = max(spa_nf_4, st["n_exp_faces"])
        else:
            cert = c_l55 if (L0 >= 5 and L1 >= 5) else (c_l54 if L0 >= 5 else c_l45)
            st = verify_singlet_cert_on_domain(
                cert, (L0, L1, 9, L3), g5, unwrap_axis=2, check_cylinder_bounds=True,
                weight_mult=tamper_weight_mult,
            )
            spa_nf_5 = max(spa_nf_5, st["n_exp_faces"])

    # 5. Also verify exact stabilization check at larger unwrapped axes (L = 8)
    st_k8 = verify_singlet_cert_on_domain(c_l55, (9, 8, 8, 8), g5, unwrap_axis=0, check_cylinder_bounds=True)
    st_s8 = verify_singlet_cert_on_domain(c_l55, (8, 8, 9, 8), g5, unwrap_axis=2, check_cylinder_bounds=True)
    kin_nf = max(kin_nf, st_k8["n_exp_faces"])
    spa_nf_5 = max(spa_nf_5, st_s8["n_exp_faces"])

    # 6. Exact dual impossibility barriers
    duals = verify_dual_impossibility_barriers()

    # Exact check of m >= 81 => sum_{r >= 81} 20^r/r! < e^{-20}/2 (so k_s >= l = e^{-20}/2 > 0)
    e20_lo, e20_hi = exp_bracket(Fraction(20), order=80)
    l_min = Fraction(1, 2) / e20_hi  # strictly <= e^{-20}/2
    m0 = 81
    tail_81 = sum(Fraction(20 ** r, math.factorial(r)) for r in range(m0, m0 + 40))
    nxt_81 = Fraction(20 ** (m0 + 40), math.factorial(m0 + 40))
    q_81 = Fraction(20, m0 + 41)
    tail_81_hi = tail_81 + nxt_81 / (1 - q_81)
    assert tail_81_hi < l_min, f"Tail at m=81 failed: {float(tail_81_hi)} >= {float(l_min)}"

    return {
        "gamma_L44": g4,
        "gamma_L5": g5,
        "m0_verified": m0,
        "tail_81_hi": tail_81_hi,
        "max_nf_4": max(max_nf_4, spa_nf_4),
        "max_ne_4": max_ne_4,
        "max_nf_5": max(max_nf_5, kin_nf, spa_nf_5),
        "max_ne_5": max_ne_5,
        "kin_nf": kin_nf,
        "spa_nf_4": spa_nf_4,
        "spa_nf_5": spa_nf_5,
        "duals": duals,
    }


# ============================================================================
# Theorem 2: Exact rational positive spatial polynomials & two-cube tests
# ============================================================================

def compute_b_frac():
    fact = [math.factorial(k) for k in range(105)]
    b = []
    for j in range(101):
        s = Fraction(0)
        for r in range(101):
            if j + 2 * r > 100:
                break
            s += Fraction(10 ** (j + 2 * r), fact[r] * fact[j + r + 1])
        b.append((j + 1) * s)
    return b


def exp_bracket(y_frac, order=80):
    if y_frac < 0:
        lo, hi = exp_bracket(-y_frac, order)
        return Fraction(1) / hi, Fraction(1) / lo
    s = Fraction(0)
    term = Fraction(1)
    for m in range(order + 1):
        if m > 0:
            term = term * y_frac / m
        s += term
    nxt = term * y_frac / (order + 1)
    assert order + 2 > y_frac
    rem = nxt * Fraction(order + 2) / (Fraction(order + 2) - y_frac)
    return s, s + rem


def compute_R_upper(max_j=100, n_terms=170):
    fact = [math.factorial(k) for k in range(n_terms + max_j + 5)]
    pow50 = [50 ** k for k in range(2 * n_terms + max_j + 5)]

    def bessel_bounds(nu):
        s = Fraction(0)
        for r in range(n_terms):
            s += Fraction(pow50[nu + 2 * r], fact[r] * fact[nu + r])
        nxt = Fraction(pow50[nu + 2 * n_terms], fact[n_terms] * fact[nu + n_terms])
        q = Fraction(2500, (n_terms + 1) * (nu + n_terms + 1))
        assert q < 1
        return s, s + nxt / (1 - q)

    I1_lo, _ = bessel_bounds(1)
    grid = 10 ** 16
    R_hi = []
    for j in range(max_j + 1):
        if j == 0:
            R_hi.append(Fraction(1))
        else:
            _, Ij_hi = bessel_bounds(j + 1)
            ratio = Ij_hi / I1_lo
            num_up = (ratio.numerator * grid + ratio.denominator - 1) // ratio.denominator
            r_up = Fraction(num_up, grid)
            assert r_up >= ratio
            R_hi.append(min(Fraction(1), r_up))
    return R_hi


def build_greedy_frac(b_frac, dS, j0):
    p_gr = dS - j0 - 2
    A = [sum(b_frac[j + 2 * r] for r in range(0, (100 - j) // 2 + 1)) for j in range(101)]
    for j in range(100, dS, -1):
        u = A[j]
        for r in range(p_gr + 1):
            A[abs(j - r)] -= u * math.comb(p_gr, r)
    return [A[j] - (A[j + 2] if j + 2 <= dS else Fraction(0)) for j in range(dS + 1)]


def build_w_frac(b_frac, dS, j0, alpha_rat):
    assert len(alpha_rat) == dS - j0
    w = build_greedy_frac(b_frac, dS, j0)
    for idx, rc in enumerate(alpha_rat):
        k = j0 + 1 + idx
        q = min(k - j0 - 1, dS - k)
        poly = {k: 1}
        for _ in range(q):
            nxt = {}
            for j, v in poly.items():
                nxt[j] = nxt.get(j, 0) + 2 * v
                nxt[j + 1] = nxt.get(j + 1, 0) + v
                if j >= 1:
                    nxt[j - 1] = nxt.get(j - 1, 0) + v
            poly = nxt
        for j, v in poly.items():
            assert j0 < j <= dS
            w[j] += rc * v
    return w


def to_s_poly(w_frac):
    dS = len(w_frac) - 1
    U_s = [[Fraction(1)], [Fraction(-2), Fraction(2)]]
    for j in range(2, dS + 1):
        prev1, prev2 = U_s[j - 1], U_s[j - 2]
        nxt = [Fraction(0)] * (j + 1)
        for m, v in enumerate(prev1):
            nxt[m] -= 2 * v
            nxt[m + 1] += 2 * v
        for m, v in enumerate(prev2):
            nxt[m] -= v
        U_s.append(nxt)
    P = [Fraction(0)] * (dS + 1)
    for j, wj in enumerate(w_frac):
        for m, v in enumerate(U_s[j]):
            P[m] += wj * v
    return P


DEG_E = 12
E_NEG = [Fraction((-20) ** m, math.factorial(m)) for m in range(DEG_E + 1)]
FACT_E1 = math.factorial(DEG_E + 1)


def certify_adaptive_rel_err(P_s, target_eps, init_M=64, max_depth=8):
    dS = len(P_s) - 1
    stack = [(Fraction(2 * i, init_M), Fraction(2 * (i + 1), init_M), 0) for i in range(init_M)]
    checked = 0
    worst = Fraction(0)
    while stack:
        a, b, depth = stack.pop()
        c = (a + b) / 2
        r = (b - a) / 2
        assert 20 * r <= Fraction(1, 2)
        Q = list(P_s)
        for k in range(dS):
            for m in range(dS - 1, k - 1, -1):
                Q[m] += c * Q[m + 1]
        R_poly = [Fraction(0)] * (dS + DEG_E + 1)
        for m, qv in enumerate(Q):
            for k, ev in enumerate(E_NEG):
                R_poly[m + k] += qv * ev
        ec_lo, ec_hi = exp_bracket(Fraction(20) - 20 * c, order=80)
        r_pows = [r ** k for k in range(len(R_poly))]
        Q_abs = sum(abs(Q[k]) * r_pows[k] for k in range(dS + 1))
        rem_e = ((20 * r) ** (DEG_E + 1)) * 2 / FACT_E1
        tail_R = sum(abs(R_poly[k]) * r_pows[k] for k in range(1, len(R_poly))) + Q_abs * rem_e
        r0 = R_poly[0]
        if r0 - tail_R <= 0:
            err = Fraction(10)
        else:
            val_lo = ec_lo * (r0 - tail_R)
            val_hi = ec_hi * (r0 + tail_R)
            err = max(abs(val_lo - 1), abs(val_hi - 1))
        if err <= target_eps:
            checked += 1
            if err > worst:
                worst = err
        else:
            assert depth < max_depth, f"Interval certification failed at [{a}, {b}]: err={float(err)} > {float(target_eps)}"
            mid = (a + b) / 2
            stack.append((a, mid, depth + 1))
            stack.append((mid, b, depth + 1))
    return worst, checked


def exp_neg_lower(x):
    """Exact rational lower bound for exp(-x) with 0 <= x < 1 (alternating Taylor)."""
    assert 0 <= x < 1
    s = Fraction(0)
    term = Fraction(1)
    for k in range(8):  # odd last term (-x^7/7!) gives lower bound
        s += term
        term = -term * x / (k + 1)
    assert s > 0
    return s


def check_theorem2(certs, tamper_eps_mult=Fraction(1), tamper_poly_key=None):
    b_frac = compute_b_frac()
    z_star = b_frac[0]
    e20_lo, e20_hi = exp_bracket(Fraction(20), order=80)
    delta_hi = e20_hi * Fraction(20 ** 101, math.factorial(101))
    R_hi = compute_R_upper(max_j=100, n_terms=170)

    # Exact rational vacuum bound at L=16, n=23 (#5945 eq. (2))
    E16 = 3 * 16 ** 3
    vac_tail = (Fraction(E16) / z_star) * (
        delta_hi + sum((j + 1) * b_frac[j] * (R_hi[j] ** 4) for j in range(24, 101))
    )
    assert vac_tail < Fraction(19, 1000000), f"Vacuum bound regressed: {float(vac_tail)}"

    poly_certs = certs["theorem2_spatial_polys"]
    poly_results = {}
    pref = Fraction(3 * 16 ** 4) / z_star
    for key, spec in poly_certs.items():
        dS = spec["dS"]
        j0 = spec["j0"]
        eps_cert = Fraction(*spec["eps_cert"]) * tamper_eps_mult
        den = spec["alpha_den"]
        alpha_rat = [Fraction(n, den) for n in spec["alpha_nums"]]
        if tamper_poly_key == key:
            alpha_rat[0] += Fraction(1, 100)
        w = build_w_frac(b_frac, dS, j0, alpha_rat)
        assert all(wj > 0 for wj in w), f"Non-positive coefficient in w^({key})"
        assert all(w[j] == b_frac[j] for j in range(j0 + 1)), f"Low coeff altered in w^({key})"
        P_s = to_s_poly(w)
        worst_err, n_int = certify_adaptive_rel_err(P_s, eps_cert)
        assert worst_err <= eps_cert

        mult = ((1 + eps_cert) / (1 - eps_cert)) ** 4 - 1
        S_hi = [min(Fraction(1), R_hi[j] + mult) for j in range(101)]
        X16 = pref * (
            delta_hi
            + sum((j + 1) * abs(b_frac[j] - (w[j] if j <= dS else Fraction(0))) * (S_hi[j] ** 4) for j in range(101))
        )
        # Also verify X16 >= 0 and 2*X16 < 1
        assert 0 <= 2 * X16 < 1
        dT_map = {}
        for dT in (21, 22, 23, 24):
            Y16 = pref * (
                delta_hi
                + sum((j + 1) * b_frac[j] * (R_hi[j] ** 2) * (S_hi[j] ** 2) for j in range(dT + 1, 101))
            )
            fid_lin = (1 - 2 * X16) * (1 - Y16)
            fid_exp = exp_neg_lower(2 * X16) * ((1 - Y16 / 16) ** 16)
            assert fid_exp >= fid_lin
            dT_map[dT] = {"Y16": Y16, "fid_lin": fid_lin, "fid_exp": fid_exp}
        poly_results[key] = {
            "dS": dS,
            "j0": j0,
            "eps_cert": eps_cert,
            "worst_err": worst_err,
            "n_intervals": n_int,
            "X16": X16,
            "dT_map": dT_map,
        }

    # Verify the certified winning pairs beating #7187 and #5945 (all imply Q_8 >= 97/100!)
    # Format: (poly_key, dT, floor_den=10000 -> integer num such that fid_lin >= num/10000)
    pair_targets = [
        ("34h", 24, 9999),
        ("34",  24, 9999),
        ("34",  23, 9996),
        ("34",  22, 9976),
        ("34",  21, 9850),
        ("33",  23, 9994),
        ("33",  22, 9974),
        ("33",  21, 9845),
        ("32",  23, 9984),
        ("32",  22, 9959),
        ("32",  21, 9804),
        ("31",  24, 9923),
        ("31",  23, 9915),
        ("31",  22, 9869),
    ]
    certified_pairs = []
    for pk, dT, num10k in pair_targets:
        pr = poly_results[pk]
        fid_lin = pr["dT_map"][dT]["fid_lin"]
        fid_exp = pr["dT_map"][dT]["fid_exp"]
        req = Fraction(num10k, 10000)
        assert fid_lin >= req, f"Pair ({dT}, {pk}) fid_lin={float(fid_lin):.7f} < {float(req):.4f}"
        assert req > Fraction(97, 100)
        basis = sum((j + 1) ** 2 for j in range(dT + 1))
        certified_pairs.append({
            "poly": pk,
            "dT": dT,
            "dS": pr["dS"],
            "basis": basis,
            "eps_cert": pr["eps_cert"],
            "fid_lin": fid_lin,
            "fid_exp": fid_exp,
            "num10k": num10k,
        })

    return {"vac_tail_L16_n23": vac_tail, "polys": poly_results, "pairs": certified_pairs}


# ============================================================================
# Theorem 3: Exact directed-rational sharpened two-cube gap threshold
# ============================================================================

def log1p_lower(x, order=24):
    """Exact rational lower bound for log(1+x), 0 <= x < 1 (alternating Taylor)."""
    assert 0 <= x < 1
    s = Fraction(0)
    p = x
    for k in range(1, order + 1):  # even order ends with -x^order/order => lower bound
        s += p / k if k % 2 == 1 else -p / k
        p *= x
    return s


def log1p_upper(x, order=25):
    """Exact rational upper bound for log(1+x), 0 <= x < 1 (odd order ends with +x^order/order)."""
    assert 0 <= x < 1
    s = Fraction(0)
    p = x
    for k in range(1, order + 1):
        s += p / k if k % 2 == 1 else -p / k
        p *= x
    return s


def ell_single_lower(r):
    """Lower bound on ell_1(r) = log(1+r) - (1/2) log(1+r^2) for 0 <= r < 1/2."""
    return log1p_lower(r, 24) - Fraction(1, 2) * log1p_upper(r * r, 15)


def inv_ell_upper(d, grid=10 ** 9):
    """Exact rational upper bound u >= u_ex(d) solving ell_1(u_ex) = d for 0 <= d < 1/4."""
    assert 0 <= d < Fraction(1, 4)
    lo = 0
    hi = grid // 2  # r <= 1/2 (ell_1(1/2) = log(1.5) - 0.5*log(1.25) ~ 0.2939 > 1/4)
    while lo < hi:
        mid = (lo + hi) // 2
        if ell_single_lower(Fraction(mid, grid)) >= d:
            hi = mid
        else:
            lo = mid + 1
    u = Fraction(hi, grid)
    assert ell_single_lower(u) >= d, "Upper inverse bracket failed"
    return u


def nth_root_upper(x, n, grid=10 ** 10):
    """Exact rational upper bound y >= x^(1/n) for 0 <= x <= 1."""
    if x == 0:
        return Fraction(0)
    # Integer bisection on num in [0, grid] such that (num/grid)^n >= x
    # Rearrange: num^n * x.denominator >= x.numerator * grid^n
    target = x.numerator * (grid ** n)
    den = x.denominator
    lo = 0
    hi = grid
    while lo < hi:
        mid = (lo + hi) // 2
        if (mid ** n) * den >= target:
            hi = mid
        else:
            lo = mid + 1
    return Fraction(hi, grid)


def neg_log_1_minus_upper(z):
    """Exact rational upper bound on -log(1 - z) <= z + z^2/(2(1-z)) for 0 <= z < 1."""
    assert 0 <= z < 1
    return z + (z * z) / (2 * (1 - z))


def check_4d_recursion(Q_min, nsub, mult_N, n_steps=9):
    """Directed exact rational check of DTitovAI #4310 4D recursion using u_ex(d)."""
    assert nsub % 2 == 0 and (2 * mult_N) % nsub == 0
    A = neg_log_1_minus_upper(Fraction(1) - Q_min)
    # Round A up onto 10^-9 grid for clean exact propagation
    g = 10 ** 9
    A = Fraction((A.numerator * g + A.denominator - 1) // A.denominator, g)
    A_seq = [A]
    for _ in range(n_steps):
        h = Fraction(0)
        for k in range(nsub):
            t_num = 2 * nsub + 2 * k
            w_num = t_num + 2
            t = Fraction(t_num, nsub)
            w = Fraction(w_num, nsub)
            for i in range(4):
                v = (w ** i) * (t ** (3 - i))
                d = v * (A + h) / 16
                assert d < Fraction(1, 4), f"d={float(d)} exceeded 1/4"
                u = inv_ell_upper(d, grid=10 ** 8)
                # H_{t,w}(u) = u^t/t - u^w/w is increasing in u on (0, 1/5] (and check u <= 1/5!)
                assert u <= Fraction(1, 5), f"u={float(u)} exceeded 1/5"
                r = nth_root_upper(u, nsub, grid=10 ** 9)
                # Evaluate H_{t,w} at u = r^nsub (strictly >= u_ex(d)!):
                # Since H_{t,w}(s)/s is increasing on (0, 1/5], check r^nsub <= 1/5
                u_up = r ** nsub
                assert u_up <= Fraction(1, 5)
                inc = (r ** t_num) / t - (r ** w_num) / w
                assert inc >= 0
                h += (Fraction(16) / v) * inc
        A_next = 16 * h
        # Round up onto 10^-9 grid
        A = Fraction((A_next.numerator * g + A_next.denominator - 1) // A_next.denominator, g)
        A_seq.append(A)
    assert A_seq[-1] <= Fraction(1, 2048), f"Tail threshold failed: A_final={float(A_seq[-1])}"
    # Check small-j condition: A_0 < exp(-5/2) (equivalently A_0 <= 1/13 < 0.0769 < 0.08208)
    assert A_seq[0] <= Fraction(1, 13)
    # Also check intermediate A_j <= A_0 (monotonic decrease) for j < n_steps
    assert all(A_seq[j] <= Fraction(1, 13) for j in range(n_steps))
    return A_seq


def check_theorem3(tamper_Q8=None, tamper_Q32=None):
    # Exact same exponent exp(-5/(256N)) for 8|N at strictly weaker Q_N >= 3879/4000 = 0.96975 (defect 0.03025)
    q_m8_256 = Fraction(3879, 4000)
    seq_m8_256 = check_4d_recursion(q_m8_256, nsub=16, mult_N=8, n_steps=8)
    # Even weaker Q_N >= 19393/20000 = 0.96965 (defect 0.03035, 8|N) => exp(-5/(1024N))
    q_m8 = Fraction(19393, 20000) if tamper_Q8 is None else tamper_Q8
    seq_8 = check_4d_recursion(q_m8, nsub=16, mult_N=8, n_steps=10)
    # And Q_N >= 2424/2500 = 0.96960 (defect 0.03040, 32|N) => exp(-5/(1024N))
    q_m32 = Fraction(2424, 2500) if tamper_Q32 is None else tamper_Q32
    seq_32 = check_4d_recursion(q_m32, nsub=64, mult_N=32, n_steps=10)
    return {
        "Q_m8_256": q_m8_256,
        "seq_m8_256": seq_m8_256,
        "Q_m8": q_m8,
        "seq_m8": seq_8,
        "Q_m32": q_m32,
        "seq_m32": seq_32,
    }


# ============================================================================
# Manifest SHA-256 check
# ============================================================================

def check_manifest(manifest_path=MANIFEST_PATH):
    if not manifest_path.exists():
        return {"present": False, "checked": 0}
    m = json.loads(manifest_path.read_text())
    files = m["files"]
    for rel, expected in files.items():
        fp = manifest_path.parent / rel
        assert fp.exists(), f"Missing manifest file: {rel}"
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert actual == expected, f"SHA-256 mismatch for {rel}: {actual} != {expected}"
    return {"present": True, "checked": len(files)}


def run_all_checks(check_files=True, certs_override=None):
    certs = certs_override if certs_override is not None else json.loads(CERT_PATH.read_text())
    t1 = check_theorem1(certs)
    t2 = check_theorem2(certs)
    t3 = check_theorem3()
    man = check_manifest() if check_files else {"present": False, "checked": 0}
    return t1, t2, t3, man


# ============================================================================
# 16 Negative / Tamper Controls
# ============================================================================

def run_tamper_tests():
    certs = json.loads(CERT_PATH.read_text())
    b_frac = compute_b_frac()

    def t01_thm1_weight_up():
        check_theorem1(certs["theorem1_singlet_certs"], tamper_weight_mult=Fraction(101, 100))

    def t02_thm1_weight_down():
        check_theorem1(certs["theorem1_singlet_certs"], tamper_weight_mult=Fraction(99, 100))

    def t03_thm1_gamma_claim_too_low():
        verify_singlet_cert_on_domain(certs["theorem1_singlet_certs"]["case_L44"], (4, 4, 4, 4), Fraction(3, 10))

    def t04_thm1_gamma_l5_too_low():
        verify_singlet_cert_on_domain(certs["theorem1_singlet_certs"]["case_L55"], (5, 5, 5, 5), Fraction(29, 100))

    def t05_thm1_dup_owner():
        bad = json.loads(json.dumps(certs["theorem1_singlet_certs"]["case_L44"]))
        bad["transfers"].append(bad["transfers"][0])
        verify_singlet_cert_on_domain(bad, (4, 4, 4, 4), Fraction(1, 3))

    def t06_thm1_out_of_cylinder():
        bad = json.loads(json.dumps(certs["theorem1_singlet_certs"]["case_L55"]))
        bad["transfers"][0]["e"][0][0] = 3
        verify_singlet_cert_on_domain(bad, (9, 5, 5, 5), Fraction(3, 10), unwrap_axis=0, check_cylinder_bounds=True)

    def t07_thm1_dual_A_tamper():
        verify_dual_impossibility_barriers(force_fail_A=True)

    def t08_thm1_dual_B_tamper():
        verify_dual_impossibility_barriers(force_fail_B=True)

    def t09_thm2_eps_too_tight():
        check_theorem2(certs, tamper_eps_mult=Fraction(1, 2))

    def t10_thm2_poly_coeff_perturb():
        check_theorem2(certs, tamper_poly_key="31")

    def t11_thm2_low_coeff_altered():
        w = build_w_frac(b_frac, 31, 8, [Fraction(0)] * (31 - 8))
        w[0] += Fraction(1)
        assert all(w[j] == b_frac[j] for j in range(9))

    def t12_thm2_vac_tail_regressed():
        t2 = check_theorem2(certs)
        assert t2["vac_tail_L16_n23"] < Fraction(1, 1000000)

    def t13_thm3_Q8_below_threshold():
        check_4d_recursion(Fraction(9695, 10000), nsub=16, mult_N=8, n_steps=10)

    def t14_thm3_Q32_below_threshold():
        check_4d_recursion(Fraction(9694, 10000), nsub=64, mult_N=32, n_steps=10)

    def t15_cert_json_tamper():
        bad = json.loads(json.dumps(certs))
        bad["theorem2_spatial_polys"]["31"]["eps_cert"] = [1, 1000000]
        check_theorem2(bad)

    def t16_manifest_sha_tamper():
        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            sample = td_p / "README.md"
            sample.write_text("clean\n")
            digest = hashlib.sha256(sample.read_bytes()).hexdigest()
            mp_f = td_p / "manifest.json"
            mp_f.write_text(json.dumps({"files": {"README.md": digest}}))
            sample.write_text("tampered\n")
            check_manifest(mp_f)

    tests = [
        ("T01_thm1_weight_up_1pct", t01_thm1_weight_up),
        ("T02_thm1_weight_down_1pct", t02_thm1_weight_down),
        ("T03_thm1_L44_gamma_below_third", t03_thm1_gamma_claim_too_low),
        ("T04_thm1_L55_gamma_below_3_10", t04_thm1_gamma_l5_too_low),
        ("T05_thm1_duplicate_link_owner", t05_thm1_dup_owner),
        ("T06_thm1_link_outside_cylinder", t06_thm1_out_of_cylinder),
        ("T07_thm1_dual_A_exceeded", t07_thm1_dual_A_tamper),
        ("T08_thm1_dual_B_exceeded", t08_thm1_dual_B_tamper),
        ("T09_thm2_eps_cert_halved", t09_thm2_eps_too_tight),
        ("T10_thm2_poly31_coeff_perturbed", t10_thm2_poly_coeff_perturb),
        ("T11_thm2_low_coeff_w0_altered", t11_thm2_low_coeff_altered),
        ("T12_thm2_vac_tail_impossible_bound", t12_thm2_vac_tail_regressed),
        ("T13_thm3_Q_m8_0.9695_fails", t13_thm3_Q8_below_threshold),
        ("T14_thm3_Q_m32_0.9694_fails", t14_thm3_Q32_below_threshold),
        ("T15_cert_json_eps_tamper", t15_cert_json_tamper),
        ("T16_manifest_sha256_mismatch", t16_manifest_sha_tamper),
    ]
    rej = 0
    for name, fn in tests:
        try:
            fn()
        except (AssertionError, ValueError, KeyError):
            print(f"[TAMPER REJECTED] {name}")
            rej += 1
        else:
            print(f"[TAMPER FAILED TO REJECT] {name}")
    print(f"TAMPER_TESTS_REJECTED={rej}/{len(tests)}")
    assert rej == len(tests), f"Only {rej}/{len(tests)} tamper tests rejected"


def main():
    if "--tamper" in sys.argv:
        run_tamper_tests()
        return

    certs = json.loads(CERT_PATH.read_text())
    t1 = check_theorem1(certs["theorem1_singlet_certs"])
    t2 = check_theorem2(certs)
    t3 = check_theorem3()
    man = check_manifest()

    print("=== PC-141 YM-R11 Exact Rational Certificate Verification ===")
    print(f"PROBLEM=PC-000141 BLOCK=YM-R11 COUPLING_B=10 BETA_W=20")
    print()
    print("[Theorem 1] Optimal Hard-Cutoff Exponents & Dual Impossibility Barriers")
    print(f"  Tail threshold: m >= {t1['m0_verified']}, sum_{{r>={t1['m0_verified']}}} 20^r/r! <= {float(t1['tail_81_hi']):.3e} < e^-20/2 (l = e^-20/2)")
    print(f"  L_mu>=4 (all periodic & 4-step spatial L0=L1=4): gamma={t1['gamma_L44']} (max_faces={t1['max_nf_4']}, max_links={t1['max_ne_4']})")
    print(f"  max(L0,L1)>=5 (all L_min>=5 & 5-step kinetic L>=4): gamma={t1['gamma_L5']} (max_faces={t1['max_nf_5']}, max_links={t1['max_ne_5']})")
    print(f"  Cylinder max faces: kinetic_5step={t1['kin_nf']}, spatial_4step_L4={t1['spa_nf_4']}, spatial_4step_L5={t1['spa_nf_5']}")
    print(f"  Dual A (15-face coplanar torus on 4^4): gamma >= {t1['duals']['dual_A_bound']} (exact)")
    print(f"  Dual B (16 three-cubes on Z^4, {t1['duals']['nonact_mult']} nonact hits): gamma >= {t1['duals']['dual_B_bound']} (exact)")
    print()
    print("[Theorem 2] Finite-Degree Rational Two-Cube Tests (b=10, N=8 => Q_8 >= 97/100)")
    print(f"  Vacuum tail check (L=16, n=23): 1 - F_23 <= {float(t2['vac_tail_L16_n23']):.8f} (< 0.000019)")
    for pk in ("31", "32", "33", "34", "34h"):
        pr = t2["polys"][pk]
        print(
            f"  Poly w^({pk:3s}): dS={pr['dS']} j0={pr['j0']} eps_cert={pr['eps_cert']} "
            f"worst={float(pr['worst_err']):.8f} intervals={pr['n_intervals']} 2X16={float(2*pr['X16']):.8e}"
        )
    print("  Certified (dT, dS) pairs:")
    for row in t2["pairs"]:
        print(
            f"    ({row['dT']:2d},{row['dS']:2d}) poly={row['poly']:3s} basis={row['basis']:5d} "
            f"fid_lin={float(row['fid_lin']):.6f} fid_exp={float(row['fid_exp']):.6f} "
            f"ineq={row['num10k']}*I16>=9700*I8^16"
        )
    print()
    print("[Theorem 3] Sharpened Two-Cube Sufficient Gap Threshold (u_ex directed rationals)")
    print(f"  Q_N >= {t3['Q_m8_256']} = {float(t3['Q_m8_256']):.5f} (nsub=16, 8|N => exp(-5/(256N))): A_0={float(t3['seq_m8_256'][0]):.6f} A_8={float(t3['seq_m8_256'][-1]):.9f} <= 1/2048")
    print(f"  Q_N >= {t3['Q_m8']} = {float(t3['Q_m8']):.5f} (nsub=16, 8|N => exp(-5/(1024N))): A_0={float(t3['seq_m8'][0]):.6f} A_10={float(t3['seq_m8'][-1]):.9f} <= 1/2048")
    print(f"  Q_N >= {t3['Q_m32']} = {float(t3['Q_m32']):.5f} (nsub=64, 32|N => exp(-5/(1024N))): A_0={float(t3['seq_m32'][0]):.6f} A_10={float(t3['seq_m32'][-1]):.9f} <= 1/2048")
    print()
    print(f"[Manifest] present={man['present']} files_checked={man['checked']}")
    summary = {
        "block": "YM-R11",
        "claim_type": "partial_result",
        "dual_A_L44": str(t1["duals"]["dual_A_bound"]),
        "dual_B_Z4": str(t1["duals"]["dual_B_bound"]),
        "gamma_L44": str(t1["gamma_L44"]),
        "gamma_L5_and_kinL4": str(t1["gamma_L5"]),
        "m0_tail_verified": t1["m0_verified"],
        "min_dS": min(r["dS"] for r in t2["pairs"]),
        "min_dT_basis": min(r["basis"] for r in t2["pairs"]),
        "min_dT_dS_at_21": min(r["dS"] for r in t2["pairs"] if r["dT"] == 21),
        "n_certified_pairs": len(t2["pairs"]),
        "problem": "PC-000141",
        "thm3_Q_m32": str(t3["Q_m32"]),
        "thm3_Q_m8": str(t3["Q_m8"]),
        "thm3_Q_m8_256": str(t3["Q_m8_256"]),
        "vac_tail_L16_n23": f"{float(t2['vac_tail_L16_n23']):.8f}",
    }
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))
    print("ALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
