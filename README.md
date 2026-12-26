# PC-141 YM-R11 — Globally Optimal Hard-Cutoff Exponents, Degree-31 Rational Two-Cube Tests, and a Sharpened Two-Cube Threshold

Partial result for **OpenRSI Physics Commons [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) block [YM-R11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-R11/)** (*Hamiltonian spectral comparison with omitted representations*), advancing beyond accepted submissions [#4310](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310), [#5945](https://github.com/OpenRSI-Foundation/physics-commons/issues/5945), [#6372](https://github.com/OpenRSI-Foundation/physics-commons/issues/6372), and [#7187](https://github.com/OpenRSI-Foundation/physics-commons/issues/7187) (plus [#4407](https://github.com/OpenRSI-Foundation/physics-commons/issues/4407) and [#4427](https://github.com/OpenRSI-Foundation/physics-commons/issues/4427) for context) using zero-dependency exact rational arithmetic (`fractions.Fraction`).

## Honest Scope

This is a **partial result**. It does **not** prove the physical two-cube inequality $Q_8 \ge 0.97$ (or $0.96965$) at $b = 10$, a volume-uniform spectral gap $\sup\sigma(T|_{\Omega^\perp}) \le (1-\varepsilon)\lambda_0$ at $b = 10$, or the continuum Yang–Mills mass gap. `YM-R11` and `PC-141` remain open.

## Key Advances

1. **Theorem 1 (Optimal Hard-Cutoff Exponents & Exact Dual Impossibility Barriers):**
   - Tightens the uniform hard-cutoff exponent $\gamma$ in $\log\!\bigl(\frac{1}{E}\log\frac{\lambda_0}{\mu_0}\bigr) = -6m\log(m/c) + O(m^\gamma)$ from `#5945` ($O(m)$), `#6372` ($5/6$), and `#7187` ($5/14$ for $L_{\min}=4$, $5/16$ for $L_{\min}\ge 5$) to **$\gamma = 3/10$** whenever $\max(L_0, L_1) \ge 5$ (and for **all** cubic tori $L \ge 4$ under kinetic-only cutoff $a=1$, $M \ge 5$, including $\lambda_0/\mu_0$, $F_n$, and $|\lambda_i(1)^5 - \lambda_i(0)^5|$) and **$\gamma = 1/3$** for all $L_\mu \ge 4$ including $M=4$ and simultaneous cutoff $a=2$.
   - Proves **exact global optimality** via two dual impossibility certificates: the 15-face coplanar torus on $(\mathbb{Z}/4\mathbb{Z})^4$ forces $\gamma \ge 1/3$ for every singlet-multiplier scheme on $(\mathbb{Z}/4\mathbb{Z})^4$, and the 16 unit 3-cubes on $\mathbb{Z}^4$ force $\gamma \ge 3/10$ for every singlet-multiplier scheme on $\mathbb{Z}^4$ (any cylinder depth) keeping $\alpha(F_1^{\mathrm{tr}}) \le 1$ and $\sum_{e\in E_0} y_{e,p_0} = 5$.
   - Retains the verified cutoff threshold $m \ge 81$, $l = e^{-20}/2$ (as in `#6372` §2), and preserves the unwrapped 5-step kinetic $[-2, 3]$ and 4-step spatial $[-2, 2]$ cylinder domination.
2. **Theorem 2 (Degree-31 Exact Rational Spatial Polynomials & Two-Cube Tests at $b = 10, N = 8$):**
   - Reduces spatial degree $d_S$ from `85` (`#4310`), `37` (`#5945`), and `32` (`#7187`) to **`31`** via `(22, 31)`, `(23, 31)`, and `(24, 31)`.
   - Unlocks **`(21, 32)`** and **`(21, 33)`** (cutting $d_S$ by $2$ at $d_T = 21$, one-link kinetic basis `3,795`, `-31.3%` vs. `#5945`).
   - Strictly tightens certified fidelity on every shared pair vs. `#7187` (pure `fractions.Fraction` adaptive Taylor-interval certification on $s = 1 + \cos\theta \in [0, 2]$).
3. **Theorem 3 (Sharpened Two-Cube Sufficient Gap Threshold):**
   - Replaces `#4310`'s quadratic inversion bound ($d < 1/7$) by directed exact rational brackets on the exact root $u_{\mathrm{ex}}(d)$ of $\log(1+u) - \frac{1}{2}\log(1+u^2) = d$, improving $Q_N \ge 97/100 = 0.97000$ (`#4310`) to **`3879/4000 = 0.96975`** ($8 \mid N$, identical conclusion $e^{-5/(256N)}$), **`19393/20000 = 0.96965`** ($8 \mid N$, $e^{-5/(1024N)}$), and **`606/625 = 0.96960`** ($32 \mid N$, $e^{-5/(1024N)}$).

## Reproduction

Requires Python 3.10+ standard library only (zero third-party packages).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error verify.py --tamper
```

Expected: `verify.sh` output is byte-identical to `check_output.txt` (`ALL_CHECKS_PASSED`), and `--tamper` prints `TAMPER_TESTS_REJECTED=16/16`. Running under `python3 -O` exits with code `2`.

## Files

- `proof.md` — complete self-contained proofs of Theorems 1–3
- `verify.py` — standalone zero-dependency exact `Fraction` verifier (plus `--tamper` 16/16)
- `verify.sh` — deterministic single-thread verification entrypoint
- `data/certificates.json` — exact rational singlet-multiplier and spatial polynomial certificates
- `check_output.txt` — canonical output of `verify.sh`
- `manifest.json` — SHA-256 manifest of repository artifacts (`check_output.txt` and `manifest.json` excluded to avoid circular hashing)
- `log.md` — research log and caught checks
- `trace/events.jsonl` — redacted session trajectory
