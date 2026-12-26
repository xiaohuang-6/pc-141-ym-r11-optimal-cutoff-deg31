# Research Log — PC-141 YM-R11

## Session Summary

1. **Prior-art audit:** Fetched live `YM-R11` specification from `openrsi.foundation/openrsi-physics/data/yangmills.json` and inspected all 6 accepted prior issues (`#4310`, `#4407`, `#4427`, `#5945`, `#6372`, `#7187`) plus the pinned proofs of `#4310`, `#5945` (`local.md`), `#6372`, and `#7187` (and `#7187`'s verifier). Confirmed no prior `YM-R11` submission by `xiaohuang-6`.
2. **Theorem 1 discovery (exact LP + dual impossibility barriers):**
   - Formulated the exact singlet-multiplier LP inside the full unwrapped 5-step kinetic / 4-step spatial cylinder box (`[-2, 3]^2 x [-2, 2]^2`) allowing arbitrary incident owners.
   - Reproducing `#7187`'s restricted box `[-1, 2]^2 x [-1, 1]^2` at `L=(4,4,4,4)` gave `5/14` (confirming `#7187` was optimal for that restricted box on `4^4`).
   - Expanding to the full exact cylinder box (`[-2, 3]^2 x [-2, 2]^2`) immediately sharpened `(4,4,4,4)` to **`1/3`** and `(5,4,4,4)`, `(4,5,4,4)`, `(5,5,4,4)`, `(5,5,5,5)` to **`3/10`**, AND revealed that unwrapped 5-step kinetic cylinders achieve **`3/10` even at `L_1 = L_2 = L_3 = 4`** (since the unwrapped time axis has length >= 5).
   - Extracting LP dual marginals revealed two elementary exact impossibility barriers: the 15 other faces of the `(0,1)`-torus on `(Z/4Z)^4` force `gamma >= 5/15 = 1/3`, and the 16 unit 3-cubes around the 4 edges of `p_0` on `Z^4` force `gamma >= 24/80 = 3/10` at arbitrary cylinder depth (whenever `alpha(F_1^tr) <= 1` and `sum_{E_0} y_{e,p_0} = 5`).
   - L1-sparsified LP solutions yielded clean unique-owner (`max_own = 1`) exact rational certificates (denominators dividing 60) with 37 transfer links / 184 expanded faces (`L=4`, `gamma=1/3`) and 53–54 transfer links / 250–256 expanded faces (`gamma=3/10`).
3. **Exploratory staple-integration check (not included without full multi-link proof):**
   - Integrating out the 5 middle links `u_{2,a}` of link `e` numerically drops `R_20` from `0.1105` to `0.0693` (and 3 non-adjacent middle links per edge drops `R_20` to `0.0797`, Hessian at `V_a = I` strictly negative and `d/dr > 0` at `r = 5`). Left out of the claimed theorems because a short global upper bound over arbitrary misaligned `(r_a, V_a)` on `SU(2)` was not completed; instead focused on 100% airtight exact rational theorems.
4. **Theorem 2 discovery (iterative high-precision residual LP):**
   - Initial float64 LP in the raw `s^m` basis suffered `~1e16` cancellation near `s = 0` (`k(0) = e^-20`), failing to preserve `w_j = b_j` for low `j` and blowing up `X_16`.
   - Switching to an exact rational greedy Laurent-subtraction baseline (`w_j = b_j` for `j <= j_0`) followed by iterative 90-dps `mpmath` residual LP in the triangular basis `(2 + chi_1)^q chi_k` minimizing `2 X_16` directly eliminated cancellation completely.
   - Achieved `d_S = 31` (`(22, 31)`, `(23, 31)`, `(24, 31)`), unlocked `(21, 32)` and `(21, 33)`, and improved certified fidelity on every shared pair vs. `#7187`.
5. **Theorem 3 discovery (exact root `u_ex(d)` directed rational recursion):**
   - Replaced `#4310`'s quadratic bound `u(d) = (1 - sqrt(1 - 4d))/2` (`d < 1/7`) with directed alternating-Taylor rational brackets for the exact root `u_ex(d)` of `log(1+u) - (1/2) log(1+u^2) = d` (valid for `d < 1/4`).
   - Verified `Q_N >= 3879/4000 = 0.96975` (`8|N`, `nsub=16`, `A_8 <= 1/2048` => exact `exp(-5/(256N))`), `Q_N >= 19393/20000 = 0.96965` (`8|N`, `nsub=16`, `A_10 <= 1/2048` => `exp(-5/(1024N))`), and `Q_N >= 606/625 = 0.96960` (`32|N`, `nsub=64`, `A_10 <= 1/2048` => `exp(-5/(1024N))`).
6. **Caught intermediate bugs & subtle checks:**
   - **Greedy Laurent offset (`p_gr`):** Caught `p_gr = dS - j0` modifies `w_{j0-1}, w_{j0}` via `A_{j0+1}, A_{j0+2}`; changed to `p_gr = dS - j0 - 2` in both builder and verifier so `w_j == b_j` holds identically for all `0 <= j <= j0`.
   - **Reduced `Fraction` numerators:** Caught `Fraction(num, 10^15).numerator` silently divides out `gcd(num, 10^15)` while storing `alpha_den = 10^15`; switched to storing unreduced raw numerators with roundtrip assertion.
   - **Adaptive interval peak between grid samples:** Coarse 400-point grid missed spikes at `s = 0.00800` (`w^(31)`: `0.0039265` vs `0.00382`) and `s = 0.00760` (`w^(32)`: `0.0011595` vs `0.00115`); tightened to dense 2000+1000-point inspection and certified with clean rational margins (`41/10000`, `13/10000`, `1/2500`, `3/10000`, `11/10000`).
   - **Rounding denominator at `s = 0`:** Raised basis coefficient rounding denominator from `10^10` to `10^15` so `s = 0` perturbation is `< 3e-6`.
   - **Tail threshold in `#7187`:** Checked `sum_{r >= m} 20^r/r!` vs `e^{-20}/2`: at `m = 40` the tail is `2.58e+4 >> e^{-20}` (`1.03e-9`); even at `m = 70` it fails (`1.37e-9`). Retained `#6372`'s verified `m >= 81` (`tail <= 5.51e-16 < e^{-20}/2`) and `l = e^{-20}/2`, asserted directly in exact `Fraction` arithmetic in `verify.py`.
   - **Cylinder boundary convention:** Verified every temporal link in the unwrapped 5-step kinetic cylinder `[-2, 3]` lies in `[-2, 2]` and every spatial link in `[-1, 2]`, with zero expanded spatial plaquettes on `t = -2, 3` (and analogously for the 4-step spatial cylinder `[-2, 2]`).
   - **Non-aligned `u_{2,a}` staple bound:** Caught that `g_5(u) = log(I_1(20 sqrt(26+10u))/sqrt(...))` is concave (`g_5'(+1) = 16.46`, `g_5'(-1) = 24.53`), so excluded the unproved misaligned domination step rather than leaving a gap.
   - **Theorem 3 step count `k` vs. exponent `2^k N`:** Caught that closing at `A_10 <= 1/2048` yields `exp(-5/(1024N))` (not `exp(-5/(256N))`), while `Q_N >= 3879/4000 = 0.96975` closes at `A_8 <= 1/2048` and preserves `#4310`'s exact `exp(-5/(256N))`.
   - **Dead helper refs in tamper suite:** Cleaned up `t01..t04` dictionary key lookup (`certs["theorem1_singlet_certs"]`) in `verify.py`.
