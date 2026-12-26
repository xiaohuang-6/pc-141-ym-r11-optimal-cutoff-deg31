# Globally Optimal Hard-Cutoff Exponents, Degree-31 Rational Two-Cube Tests, and a Sharpened Two-Cube Threshold for the 4D SU(2) Wilson Transfer Matrix at b = 10

**Partial result for [PC-141 · YM-R11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-R11/).** This work advances the Hamiltonian spectral comparison of the symmetric pure defining $SU(2)$ Wilson discrete-time transfer matrix at fixed coupling $b = 10$ ($\beta_W = 20$) on four-dimensional periodic rectangular and cubic tori ($L_\mu \ge 4$) across three complementary fronts:

1. **Theorem 1 (Optimal hard-cutoff exponents & exact dual impossibility barriers):** Sharpens the uniform remainder exponent $\gamma$ in $\log\bigl(\frac{1}{E}\log\frac{\lambda_0}{\mu_0}\bigr) = -6m\log(m/c) + O(m^\gamma)$ from `#5945` ($O(m)$), `#6372` ($5/6$), and `#7187` ($5/14$ for $L_{\min}=4$, $5/16$ for $L_{\min}\ge 5$) down to **$\gamma = 3/10 = 0.3000$** for all $L_\mu \ge 4$ whenever the marked face has at least one axis of length $\ge 5$ (and uniformly for **all** cubic spatial tori $L \ge 4$ in the kinetic-only cutoff, including $\lambda_0/\mu_0$, $F_n$, and $|\lambda_i(1)^5 - \lambda_i(0)^5|$ with $a=1$!), and **$\gamma = 1/3 \approx 0.3333$** for all $L_\mu \ge 4$ including $M = 4$ and simultaneous truncation ($a=2$). Moreover, two exact dual certificates prove that **$1/3$ is globally optimal on $(\mathbb{Z}/4\mathbb{Z})^4$** and **$3/10$ is globally optimal on $\mathbb{Z}^4$** (at arbitrary cylinder depth) among all link-wise singlet-multiplier proofs preserving $\alpha(F_1^{\mathrm{tr}}) \le 1$ and $\sum_{e\in E_0} y_{e,p_0} = 5$.
2. **Theorem 2 (Degree-31 exact rational spatial polynomials & sharpened two-cube tests at $b = 10, N = 8$):** Using iterative high-precision residual linear programming followed by pure `fractions.Fraction` adaptive Taylor-interval certification on $s = 1 + \cos\theta \in [0, 2]$, we reduce the spatial polynomial degree from `#4310` ($d_S = 85$), `#5945` ($d_S = 37$), and `#7187` ($d_S = 32$) down to **$d_S = 31$** via $(22, 31)$, $(23, 31)$, and $(24, 31)$ (basis `4,324`, `-21.7%` vs. `#5945`), unlock **$(21, 32)$** and **$(21, 33)$** (cutting $d_S$ by $2$ at $d_T = 21$, basis `3,795`, `-31.3%` vs. `#5945`), and strictly tighten the certified fidelity on every pair shared with `#7187` (e.g., $(22, 32)$ defect reduced by nearly `4×`).
3. **Theorem 3 (Sharpened two-cube sufficient gap threshold):** Replacing `#4310`'s quadratic inversion bound $u(d) = (1 - \sqrt{1-4d})/2$ ($d < 1/7$) by the exact root $u_{\mathrm{ex}}(d)$ of $\log(1+u) - \frac{1}{2}\log(1+u^2) = d$ certified in directed exact rational arithmetic improves `#4310`'s sufficient two-cube condition $Q_N = Z_{2N}/Z_N^{16} \ge 97/100 = 0.97000$ (defect $0.03000$) to **$Q_N \ge 3879/4000 = 0.96975$** (defect $0.03025$, $8 \mid N$, identical conclusion $\lambda_1(L)/\lambda_0(L) \le e^{-5/(256N)}$), **$Q_N \ge 19393/20000 = 0.96965$** (defect $0.03035$, $8 \mid N$, conclusion $\le e^{-5/(1024N)}$), and **$Q_N \ge 2424/2500 = 0.96960$** (defect $0.03040$, $32 \mid N$, conclusion $\le e^{-5/(1024N)}$).

**Honest scope.** All three theorems are unconditional partial results in exact rational arithmetic. Neither the physical two-cube inequality $Q_8 \ge 0.97$ (or $0.96965$) at $b = 10$, nor a volume-uniform positive spectral gap $\sup\sigma(T|_{\Omega^\perp}) \le (1-\varepsilon)\lambda_0$ at $b = 10$, nor the continuum Yang–Mills mass gap is proved. Both `YM-R11` and `PC-141` remain open.

---

## 1. Setup and Notation

Following `#6372` and `#7187`, equip the independent positive links of a four-dimensional periodic lattice $\Lambda = \prod_{\mu=0}^3 (\mathbb{Z}/L_\mu\mathbb{Z})$ ($L_\mu \ge 4$) with normalized Haar measure on $SU(2)$. Each unoriented plaquette carries the pure defining Wilson weight
$$
k(g) = \exp(10\,\chi_1(g)) = \sum_{j \ge 0} c_j\,\chi_j(g), \qquad c_j = d_j\,\kappa_j, \qquad d_j = j+1,
$$
where $\chi_j$ is the spin-$j/2$ character of $SU(2)$, $\kappa_j = I_{j+1}(20)/10 = \sum_{r\ge 0} 10^{j+2r}/(r!(j+r+1)!)$, and $z = c_0 = I_1(20)/10$. On a cubic spatial torus of side $L \ge 4$, each time slice has $E = 3L^3$ spatial links and $E$ spatial plaquettes (more generally $E = 3\prod_{a=1}^3 L_a$ on rectangular spatial tori).

On the site-gauge-invariant subspace of $L^2(SU(2)^E)$, let $K$ be product convolution by $k$ over spatial links, $W$ multiplication by the product of spatial plaquette weights, $T = W^{1/2} K W^{1/2}$ the symmetric transfer matrix, and $B = K^{1/2} W K^{1/2}$ the Gram operator. Both are positive trace-class operators sharing the same nonzero eigenvalues $\lambda_0 > \lambda_1 \ge \lambda_2 \ge \cdots$ (with multiplicity). Let $\Omega$ be the unique positive normalized top eigenvector of $B$, $P$ the orthogonal projection onto link labels $j \le n$ on every spatial link, $\mu_0 \ge \mu_1 \ge \cdots$ the eigenvalues of $PBP$, and $F_n = \|P\Omega\|^2$. Set
$$
m = n + 1 \ge 81, \qquad c = 10\,e\,4^{5/6}, \qquad h_m = -6m\log(m/c), \qquad t = \frac{m}{40}, \qquad l = \frac{e^{-20}}{2}, \qquad D(x) = e^{100}(1+10x)e^{10x}.
$$
**Remark on the lower cutoff threshold $m \ge 81$:** In `#6372` §2, $m \ge 81$ guarantees $\sum_{r \ge m} 20^r/r! < e^{-20}/2$, so the positive interpolation $k_s = k - (1-s)g_m$ ($s \in [0, 1]$, $g_m = \sum_{j \ge m} c_j \chi_j$) satisfies $l = e^{-20}/2 \le k_s \le e^{20}$ everywhere on $SU(2)$. (By contrast, at $m = 40$ the tail exceeds $e^{-20}$ by over thirteen orders of magnitude, as checked explicitly in `verify.py`.) We retain $m \ge 81$ and $l = e^{-20}/2$ throughout; in particular $t = m/40 \ge 81/40 > 2 > 1$.

---

## 2. Theorem 1: Globally Optimal Hard-Cutoff Exponents and Exact Dual Barriers

### 2.1. Statement

Let $p_0 = ((0,0,0,0), 0, 1)$ lie in the $(0, 1)$ plane on $\Lambda = \prod_{\mu=0}^3 (\mathbb{Z}/L_\mu\mathbb{Z})$ with $L_\mu \ge 4$. Let $E_0$ be its $4$ central links, $F_1^{\mathrm{tr}}$ ($16$ faces) its transverse first neighbors, $F_1^{\mathrm{cp}}$ ($4$ faces) its coplanar first neighbors, and $F_{\mathrm{tr}} = \{p_0 \pm e_2, p_0 \pm e_3\}$ ($4$ faces). Put $\mathcal{A} = F_1^{\mathrm{tr}} \cup F_{\mathrm{tr}}$ ($20$ active faces).

1. **Explicit exact rational singlet-multiplier certificates:** Inside the exact unwrapped cylinder box where every expanded plaquette lies in $[-2, 3]^2 \times [-2, 2]^2$ (i.e., link base $s$ with $s_\nu \in [-1, 2]$ for $\nu \in \{0,1\}\setminus\{\mu\}$, $s_\mu \in [-2, 2]$ if $\mu \in \{0,1\}$; $s_\nu \in [-1, 1]$ for $\nu \in \{2,3\}\setminus\{\mu\}$, $s_\mu \in [-2, 1]$ if $\mu \in \{2,3\}$), there exist finite explicit sets of transfer links $T$ disjoint from $E_0$, each with a unique owner face $f_0(e) \ni e$ ($f_0(e) \ne p_0$) and a positive rational weight $y_e > 0$ (stored in `data/certificates.json`), such that the single-face insertion ratio $J_p$ obeys
   $$
   J_p \le U_m^{(F, \gamma)} := l^{-|F|}\,(4t^6)^{-m}\,D(4t)\,D(t)^{20}\,D(t^\gamma)^{|F|-21}
   $$
   for every $m \ge 81$ in all three regimes:
   - **Regime A ($L_0 = L_1 = 4$, all $L_2, L_3 \ge 4$):** $\gamma = \mathbf{1/3}$, $|F| \le 184$, $|E_{\mathrm{int}}| \le 41$ (37 transfer links + 4 central links in $E_0$; also valid in the unwrapped 4-step spatial cylinder $t \in [-2, 2]$ along axis $2$ or $3$).
   - **Regime B1 ($\max(L_0, L_1) \ge 5$ with $\min(L_0, L_1) = 4$, all $L_2, L_3 \ge 4$):** $\gamma = \mathbf{3/10}$, $|F| \le 256$, $|E_{\mathrm{int}}| \le 58$ (up to 54 transfer links + 4 central links in $E_0$; also valid in the unwrapped 5-step kinetic cylinder $t \in [-2, 3]$ along axis $0$ or $1$ for **every** $L_1, L_2, L_3 \ge 4$, and in the unwrapped 4-step spatial cylinder whenever $\max(L_0, L_1) \ge 5$).
   - **Regime B2 ($L_0, L_1 \ge 5$, all $L_2, L_3 \ge 4$):** $\gamma = \mathbf{3/10}$, $|F| \le 256$, $|E_{\mathrm{int}}| \le 58$ (identical incidence structure for all larger periods).

2. **Uniform asymptotic expansion and narrowed transition window:** Combining with the matching lower bound $A_m$ of `#6372` §4 ($\log A_m = h_m + O(\log m)$, valid for all $L_\mu \ge 4$):
   - For the **kinetic-only cutoff ($a = 1$)** on **every** cubic spatial torus $L \ge 4$ and temporal period $M \ge 5$ (hence for $\lambda_0/\mu_0$ and $F_n$ as $M \to \infty$, and for the fifth-power ordered comparison $|\lambda_i(1)^5 - \lambda_i(0)^5| \le 5 E U_m^{(F, 3/10)} \lambda_0(1)^5$):
     $$
     \log\!\left(\frac{1}{E}\log\frac{\lambda_0}{\mu_0}\right) = -6m\log(m/c) + O\!\left(m^{3/10}\right).
     $$
   - For the **simultaneous kinetic-spatial cutoff ($a = 2$)** or periodic trace at $M = 4$:
     $$
     \log\!\left(\frac{1}{aEM}\log\frac{\operatorname{Tr} B_1^M}{\operatorname{Tr} B_0^M}\right) = -6m\log(m/c) + \begin{cases} O\!\left(m^{1/3}\right) & (L_{\min} = 4), \\ O\!\left(m^{3/10}\right) & (L_{\min} \ge 5). \end{cases}
     $$
   - For $x > c$ solving $6x\log(x/c) = \log E$ and $m/x \to 1$, $(\mu_0/\lambda_0, F_n) \to (1,1)$ whenever $(m - x) / (x^{3/10}/\log x) \to +\infty$ (for **every** $L \ge 4$, tightening `#7187`'s $x^{5/14}/\log x$ by $x^{2/35}$ and `#6372`'s $x^{5/6}/\log x$ by $x^{8/15}$!), and $(\mu_0/\lambda_0, F_n) \to (0,0)$ whenever $x - m \to +\infty$ (since the lower bound $A_m$ has remainder $O(\log m)$ and $f'(x) \asymp \log x$). For simultaneous cutoff ($a = 2$) at $L_{\min} = 4$, the upper side is $x^{1/3}/\log x$.

3. **Preserved fifth-power ordered eigenvalue comparison:** Every integrated link of all three certificates satisfies the strict cylinder-interiority conditions for both the unwrapped 5-step kinetic cylinder $t \in [-2, 3]$ and the unwrapped 4-step spatial cylinder $t \in [-2, 2]$ (temporal links lie in $[t_{\mathrm{lo}}, t_{\mathrm{hi}}-1]$; spatial links lie strictly in $(t_{\mathrm{lo}}, t_{\mathrm{hi}})$; no spatial plaquette on the fixed boundary slices $t_{\mathrm{lo}}, t_{\mathrm{hi}}$ is expanded). Hence for every index $i \ge 0$,
   $$
   |\lambda_i(1)^5 - \lambda_i(0)^5| \le 5 a E\, U_m^{(F, \gamma)}\, \lambda_0(1)^5
   $$
   with $\gamma = 3/10$ for kinetic-only ($a = 1$, **all** $L \ge 4$), $\gamma = 3/10$ for simultaneous ($a = 2$, $L \ge 5$), and $\gamma = 1/3$ for simultaneous ($a = 2$, $L = 4$).

4. **Exact global optimality (Dual Impossibility Barriers):** Consider **any** finite link-wise singlet-multiplier scheme on a periodic torus $\Lambda$ (arbitrary link set $E_{\mathrm{int}} \supset E_0$, arbitrary number of layers, even allowing multiple owners $(e, f_0)$ with nonnegative weights $y_{e, f_0} \ge 0$) with $\sum_{e \in E_0} y_{e, p_0} = 5$, yielding final exponents $\alpha_f \le \gamma$ on all non-active faces $f \notin \mathcal{A} \cup \{p_0\}$:
   - **Barrier A ($(\mathbb{Z}/4\mathbb{Z})^4$):** Every such scheme satisfies **$\gamma \ge 1/3$**.
   - **Barrier B ($\mathbb{Z}^4$ or any torus $L_\mu \ge 4$):** Every such scheme satisfying $\alpha_f \le 1$ on $F_1^{\mathrm{tr}}$ (required to match the leading linear term $200t$ of $U_m$ against $A_m$) satisfies **$\gamma \ge 3/10$**.

### 2.2. Proof

**Upper bound (Part 1).** Expand $g_m$ on $p_0$ and $k_s$ on every other face in the expanded set $F$ touching $E_{\mathrm{int}} = E_0 \cup T$. On any surviving term with nonnegative integer labels $\ell_f$ ($\ell_{p_0} = j \ge m$), the $SU(2)$ singlet constraint at each integrated link $e \in E_{\mathrm{int}}$ with owner $f_0(e) \ni e$ gives $\sum_{f \ni e,\, f \ne f_0(e)} \ell_f \ge \ell_{f_0(e)}$. Starting from $(4t)^j / (4t^6)^m$, multiply by
$$
\prod_{e \in E_0} t^{(5/4)\bigl(\sum_{f \ni e,\, f \ne p_0}\ell_f - j\bigr)}
\prod_{e \in T} t^{y_e\bigl(\sum_{f \ni e,\, f \ne f_0(e)}\ell_f - \ell_{f_0(e)}\bigr)} \ge 1,
$$
valid since $t = m/40 \ge 81/40 > 1$. The factor on $p_0$ becomes $(4t^6)^{j-m} \ge 1$. Each face $f \in F \setminus \{p_0\}$ accumulates exact rational exponent
$$
\alpha_f = \frac{5}{4}\,\mathbf{1}_{f \in F_1^{\mathrm{tr}} \cup F_1^{\mathrm{cp}}} + \sum_{\substack{e \in T,\, f \ni e \\ f_0(e) \ne f}} y_e - \sum_{\substack{e \in T,\, f \ni e \\ f_0(e) = f}} y_e.
$$
In `verify.py`, exact `Fraction` arithmetic checks that $T \cap E_0 = \emptyset$, every link in $T$ appears exactly once with $y_e > 0$ and valid owner $f_0(e) \ni e$ ($f_0(e) \ne p_0$), $\alpha_f \le 1$ on all $20$ active faces $\mathcal{A}$, and $\alpha_f \le \gamma$ on all $|F| - 21$ remaining faces in $F \setminus (\mathcal{A} \cup \{p_0\})$. Note that even if some $\alpha_f < 0$, $t^{\alpha_f} < 1 < t^\gamma$ and $D(x)$ is strictly increasing on $[0, \infty)$, so $\sum_{\ell_f \ge 0} d_{\ell_f} c_{\ell_f} t^{\alpha_f \ell_f} \le D(t^{\alpha_f}) \le D(t^\gamma)$ holds unconditionally. Taking absolute values, bounding $|\chi_\ell| \le d_\ell$, dropping label constraints, applying $\sum_{\ell \ge 0} d_\ell c_\ell x^\ell \le D(x)$ (`#6372` §2), and reinserting each expanded weight via $k_s \ge l = e^{-20}/2$ yields $J_p \le U_m^{(F, \gamma)}$.

**Stabilization across all periods.** For every certificate link $(s, \mu)$ in `certificates.json`, the unwrapped coordinate box ensures that all $6$ incident plaquettes lie in $[-2, 3]^2 \times [-2, 2]^2$. Five consecutive unit intervals are pairwise distinct modulo $L_\mu$ for every $L_\mu \ge 5$, and four consecutive unit intervals are pairwise distinct modulo $L_\mu$ for every $L_\mu \ge 4$. Thus the link-face incidence graph stabilizes identically once each non-4 axis reaches $5$; `verify.py` confirms all $16$ periodic tori in $\{4, 5\}^4$, larger rectangular/cubic tori $(6,6,6,6)$, $(7,5,4,4)$, $(4,7,5,4)$, $(10,10,10,10)$, all $8$ unwrapped 5-step kinetic cylinders in $\{4, 5\}^3$ (plus $L=8$), and all $8$ unwrapped 4-step spatial cylinders in $\{4, 5\}^3$ (plus $L=8$).

**Cylinder domination and asymptotics (Parts 2–3).** In the unwrapped 5-step kinetic cylinder ($t \in [-2, 3]$ along axis $0$), $T_s^2 D_s T_s^2$ inserts $g_m$ on a single temporal plaquette spanning $[0, 1]$ while keeping the spatial half-weights $W_s^{1/2}$ on slices $t = -2$ and $t = 3$ fixed. All temporal links in $[-2, 2]$ and all spatial links in $[-1, 2]$ are Haar-integrated interior variables. Since Regime B1/B2 places zero integrated spatial links and zero expanded spatial plaquettes on $t = -2$ or $t = 3$, and the temporal axis is unwrapped (always length $\ge 5$ regardless of $L_1, L_2, L_3 \ge 4$), $\gamma = 3/10$ applies uniformly for **all** $L \ge 4$. In the unwrapped 4-step spatial cylinder ($t \in [-2, 2]$ along axis $2$), $T_s^2 H_s T_s^2$ inserts $g_m$ on a spatial plaquette at $t = 0$ with fixed boundary slices $t = \pm 2$; all temporal links in $[-2, 1]$ and spatial links in $[-1, 1]$ are interior, yielding $\gamma = 1/3$ when $L_0 = L_1 = 4$ and $\gamma = 3/10$ when $\max(L_0, L_1) \ge 5$. Taking logarithms gives $\log U_m^{(F, \gamma)} = -6m\log(m/c) + O(m^\gamma)$ since $\log((4t^6)^{-m} D(4t) D(t)^{20}) = -6m\log m + m(6\log 40 - \log 4 + 6) + O(\log m) = -6m\log(m/c) + O(\log m)$. Combining with `#6372` §§4–6 completes Parts 2–3.

**Dual Impossibility Barriers (Part 4).**
- *Barrier A ($(\mathbb{Z}/4\mathbb{Z})^4$):* Let $S$ be the $15$ plaquettes in the $(0,1)$-torus at $x_2 = x_3 = 0$ other than $p_0$. Every link of $(\mathbb{Z}/4\mathbb{Z})^4$ belongs to either $2$ faces of $S \cup \{p_0\}$ (if in-plane) or $0$ faces (if out-of-plane). For any transfer link $e \notin E_0$ (which cannot be owned by $p_0$) and any owner $f_0$, the net change to $\sum_{f \in S} \alpha_f$ from $y_{e, f_0}$ is $0$ (if $e$ out-of-plane or $f_0 \in S$) or $+2 y_{e, f_0} \ge 0$ (if $e$ in-plane and $f_0 \notin S$). Each $e \in E_0$ belongs to exactly one face of $S$, so
  $$
  5 = \sum_{e \in E_0} y_{e, p_0} \le \sum_{f \in S} \alpha_f \le 15\gamma \implies \gamma \ge \frac{1}{3}.
  $$
- *Barrier B ($\mathbb{Z}^4$ / any torus $L_\mu \ge 4$):* For each $e \in E_0$ and each transverse direction $\pm e_\perp$ ($\perp \in \{2, 3\}$), let $C(e, \pm e_\perp)$ be the boundary ($6$ faces) of the unit 3-cube obtained by sweeping the coplanar first face $f_{\mathrm{cp}}(e)$ along $\pm e_\perp$. There are $16$ such cubes. Each cube $C$ omits $p_0$, touches every link of $\mathbb{Z}^4$ in either $0$ or $2$ faces, meets $E_0$ only at $e$, and contains exactly $1$ face of $F_1^{\mathrm{tr}}$, $1$ face of $F_1^{\mathrm{cp}}$, and $4$ other non-active faces. For every transfer link $e' \notin E_0$ and owner $f_0$, the contribution to $\sum_{f \in C} \alpha_f$ is $0$ (if $e'$ not on $C$ or $f_0 \in C$) or $+2 y_{e', f_0} \ge 0$ (if $e'$ on $C$ and $f_0 \notin C$), while $e \in E_0$ contributes $2 y_{e, p_0}$ (once to $F_1^{\mathrm{tr}}$, once to $F_1^{\mathrm{cp}}$). Each $e \in E_0$ belongs to $4$ cubes and each $f \in F_1^{\mathrm{tr}}$ belongs to $1$ cube. Summing over all $16$ cubes gives
  $$
  40 = 8 \sum_{e \in E_0} y_{e, p_0} \le \sum_{C} \sum_{f \in C} \alpha_f \le \sum_{f \in F_1^{\mathrm{tr}}} \alpha_f + 80\gamma \le 16 + 80\gamma \implies \gamma \ge \frac{24}{80} = \frac{3}{10}.
  $$
Both combinatorial incidence identities are verified directly in `verify.py`. $\square$

---

## 3. Theorem 2: Degree-31 Exact Rational Spatial Polynomials and Two-Cube Tests

### 3.1. Conditioning Framework

By the four-link conditioning estimate of `#5945` (`local.md` §§1, 4), let $b_j$ ($0 \le j \le 100$) be the exact rational Taylor-100 character coefficients of $k(g) = \exp(10\chi_1(g))$, with $z_* = b_0$ and $\delta = e^{20} 20^{101}/101!$. For any spatial polynomial $w = \sum_{j=0}^{d_S} w_j \chi_j$ with strictly positive rational coefficients $w_j > 0$, $w_0 = z_*$, and $|w/k - 1| \le \varepsilon$ on $SU(2)$, define $R_j = I_{j+1}(100)/I_1(100)$ and $S_j = \min\bigl(1, R_j + ((1+\varepsilon)/(1-\varepsilon))^4 - 1\bigr)$. Letting $I_L(d_T, w)$ be the exact rational four-torus partition function on $(\mathbb{Z}/L\mathbb{Z})^4$ with temporal weight $\sum_{j=0}^{d_T} b_j \chi_j$ and spatial weight $w$, set
$$
X_{16} = \frac{3 \cdot 16^4}{z_*} \left[\delta + \sum_{j=0}^{100} d_j |b_j - w_j|\, S_j^4\right], \qquad
Y_{16} = \frac{3 \cdot 16^4}{z_*} \left[\delta + \sum_{j=d_T+1}^{100} d_j b_j\, R_j^2 S_j^2\right].
$$
Since $X_{16} = 16 X_8$ and $Y_{16} = 16 Y_8$,
$$
\frac{Z_{16}}{Z_8^{16}} \ge e^{-2X_{16}} (1 - Y_{16}/16)^{16}\, \frac{I_{16}}{I_8^{16}} \ge (1 - 2X_{16})(1 - Y_{16})\, \frac{I_{16}}{I_8^{16}}.
$$
Thus whenever $(1 - 2X_{16})(1 - Y_{16}) \ge M/10000 > 97/100$, the single finite rational inequality $M\, I_{16} \ge 9700\, I_8^{16}$ implies $Q_8 = Z_{16}/Z_8^{16} \ge 97/100$, and hence $\lambda_1(L)/\lambda_0(L) \le \exp(-5/2048)$ for every cubic spatial torus of side $L \ge 8$ (by `#4310` Theorem 1).

### 3.2. Construction and Pure-`Fraction` Certification

Starting from the exact rational greedy Laurent-subtraction polynomial $w_{\mathrm{gr}}$ of degree $d_S$ preserving $w_j = b_j$ for $0 \le j \le j_0$ (with vanishing order $p = d_S - j_0 - 2$ at $s = 1 + \cos\theta = 0$, leaving $A_0, \dots, A_{j_0+2}$ and hence $w_0, \dots, w_{j_0}$ identically untouched), we apply iterative high-precision (`mpmath`, 90 dps) residual linear programming in the triangular basis $\psi_k(\theta) = (2 + \chi_1(\theta))^q \chi_k(\theta)$ ($q = \min(k - j_0 - 1, d_S - k)$, $j_0 < k \le d_S$) to minimize $2 X_{16}$ subject to $w_j \ge 0$ and $\max_s |w(s)/k(s) - 1| \le \varepsilon_{\mathrm{target}}$, then round the basis coefficients $\alpha_k$ to exact rational fractions with common denominator $10^{15}$ (raw unreduced numerators stored in `data/certificates.json`).

In `verify.py`, we reconstruct $w$ in pure `fractions.Fraction` arithmetic, assert $w_j > 0$ for all $0 \le j \le d_S$ and $w_j = b_j$ for all $0 \le j \le j_0$, convert $w(\theta) = P(s)$ into $s = 1 + \cos\theta \in [0, 2]$, and certify $\max_{s \in [0, 2]} |P(s) e^{20 - 20s} - 1| \le \varepsilon_{\mathrm{cert}}$ via adaptive rational Taylor-interval subdivision: on each $[a, b] \subset [0, 2]$ with center $c$ and half-width $r$ satisfying $20r \le 1/2$, we shift $P(c + u) = Q(u)$, multiply by the degree-$12$ Taylor polynomial of $e^{-20u}$ (Lagrange remainder $\le 2(20r)^{13}/13!$), bracket $e^{20-20c}$ to Taylor order $80$, and verify $r_0 - \mathrm{tail}_R > 0$ and $\max(|v_{\mathrm{lo}} - 1|, |v_{\mathrm{hi}} - 1|) \le \varepsilon_{\mathrm{cert}}$. Exact rational upper bounds on $R_j = I_{j+1}(100)/I_1(100)$ use $170$ series terms plus exact geometric tail $2500/(171(172+j))$ rounded up on a $10^{-16}$ grid.

### 3.3. Certified Pairs Table

| Polynomial | $d_S$ | $j_0$ | Certified $\varepsilon_{\mathrm{cert}}$ | Adaptive worst err | Intervals | $2X_{16}$ |
|---|---:|---:|---:|---:|---:|---:|
| $w^{(31)}$ | `31` | `8` | `41/10000` (`0.00410`) | `0.00408082` | `125` | `7.52279054e-03` |
| $w^{(32)}$ | `32` | `11` | `13/10000` (`0.00130`) | `0.00129981` | `108` | `1.03276080e-03` |
| $w^{(33)}$ | `33` | `12` | `1/2500` (`0.00040`) | `0.00039982` | `100` | `1.62814760e-04` |
| $w^{(34)}$ | `34` | `13` | `3/10000` (`0.00030`) | `0.00028872` | `92` | `4.08138192e-06` |
| $w^{(34h)}$ | `34` | `16` | `11/10000` (`0.00110`) | `0.00109640` | `107` | `7.98632613e-07` |

Every certified pair $(d_T, d_S)$ below implies $Q_8 = Z_{16}/Z_8^{16} \ge 97/100$ (and hence $\lambda_1(L)/\lambda_0(L) \le \exp(-5/2048)$ for all cubic spatial tori $L \ge 8$):

| $(d_T, d_S)$ | Poly | One-link basis | vs. `#5945` (`5,525`) | $(1-2X_{16})(1-Y_{16})$ | $e^{-2X_{16}}(1-Y_{16}/16)^{16}$ | Sufficient rational inequality | vs. `#7187` |
|---|---|---:|---:|---:|---:|---|---|
| `(24, 34)` | `34` | `5,525` | `0.0%` | `0.999950` | `0.999950` | $9999\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.999928`) |
| `(24, 34)` | `34h` | `5,525` | `0.0%` | `0.999934` | `0.999934` | $9999\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.999928`) |
| `(23, 34)` | `34` | `4,900` | `-11.3%` | `0.999656` | `0.999656` | $9996\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.999525`) |
| `(22, 34)` | `34` | `4,324` | `-21.7%` | `0.997667` | `0.997669` | $9976\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.996953`) |
| `(21, 34)` | `34` | `3,795` | `-31.3%` | `0.985060` | `0.985165` | $9850\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.981440`) |
| `(23, 33)` | `33` | `4,900` | `-11.3%` | `0.999485` | `0.999486` | $9994\,I_{16} \ge 9700\,I_8^{16}$ | **new pair** |
| `(22, 33)` | `33` | `4,324` | `-21.7%` | `0.997441` | `0.997444` | $9974\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.993865`) |
| `(21, 33)` | `33` | `3,795` | `-31.3%` | `0.984561` | `0.984670` | $9845\,I_{16} \ge 9700\,I_8^{16}$ | **new pair ($d_S$: -1 at `d_T=21`)** |
| `(23, 32)` | `32` | `4,900` | `-11.3%` | `0.998495` | `0.998495` | $9984\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.992140`, `5.2×` smaller defect) |
| `(22, 32)` | `32` | `4,324` | `-21.7%` | `0.995925` | `0.995930` | $9959\,I_{16} \ge 9700\,I_8^{16}$ | tighter (`0.974587`, `6.2×` smaller defect) |
| `(21, 32)` | `32` | `3,795` | `-31.3%` | `0.980428` | `0.980589` | $9804\,I_{16} \ge 9700\,I_8^{16}$ | **new pair ($d_S$: -2 at `d_T=21`)** |
| `(24, 31)` | `31` | `5,525` | `0.0%` | `0.992314` | `0.992343` | $9923\,I_{16} \ge 9700\,I_8^{16}$ | **new record $d_S=31$** |
| `(23, 31)` | `31` | `4,900` | `-11.3%` | `0.991509` | `0.991537` | $9915\,I_{16} \ge 9700\,I_8^{16}$ | **new record $d_S=31$** |
| `(22, 31)` | `31` | `4,324` | `-21.7%` | `0.986908` | `0.986951` | $9869\,I_{16} \ge 9700\,I_8^{16}$ | **new record $d_S=31$** |

Additionally, exact rational evaluation of `#5945` `local.md` (2) at $L = 16, n = 23$ certifies $1 - F_{23} < 19/1000000 = 1.9 \times 10^{-5}$ (printed as `0.00001900` rounded to 8 decimals). $\square$

---

## 4. Theorem 3: Sharpened Two-Cube Sufficient Gap Threshold

Recall `#4310` §§3–4: on any periodic four-dimensional lattice with positive symmetric transfer matrices along every axis, set $A_n = -\log Q_n = (2n)^4(F(n^4) - F((2n)^4))$. At fixed transverse sides and reference length $n$, with $r_i = (\lambda_i/\lambda_0)^n$, $R = \sum_{i \ge 1} r_i$, and $S(t) = \sum_{i \ge 1} r_i^t$, the quantity $\ell = \log(1+R) - \frac{1}{2}\log(1+S(2)) \le d$ satisfies
$$
\ell_1(R) := \log(1+R) - \frac{1}{2}\log(1+R^2) \le \ell \le d
$$
because $S(2) \le R^2$. On $[0, 1)$,
$$
\ell_1'(r) = \frac{1}{1+r} - \frac{r}{1+r^2} = \frac{1 - r}{(1+r)(1+r^2)} > 0 \qquad \forall r \in [0, 1).
$$
Hence $\ell_1$ is strictly increasing on $[0, 1]$ with $\ell_1(0) = 0$ and $\ell_1(1) = \frac{1}{2}\log 2 \approx 0.34657$. Therefore, for every $d \in [0, 1/4)$, there is a unique root $u_{\mathrm{ex}}(d) \in [0, 1/2)$ of $\ell_1(u_{\mathrm{ex}}(d)) = d$, and $R \le u_{\mathrm{ex}}(d)$ holds strictly more tightly than `#4310`'s quadratic bound $u(d) = (1 - \sqrt{1-4d})/2$ (which used $\ell_1(r) \ge r - r^2$ and was restricted to $d < 1/7$).

For $2 \le t < w$ and $u_{\mathrm{ex}}(d) \le 1/5$, the exact same monotonicity lemma of `#4310` §3 gives
$$
\frac{\log(1+S(t))}{t} - \frac{\log(1+S(w))}{w} \le \frac{S(t)}{t} - \frac{S(w)}{w} \le H_{t,w}\bigl(u_{\mathrm{ex}}(d)\bigr), \qquad H_{t,w}(u) = \frac{u^t}{t} - \frac{u^w}{w}.
$$
Stepping each side from $2n$ to $4n$ in $n_{\mathrm{sub}}$ equal increments of size $2/n_{\mathrm{sub}}$ (which are all integers whenever $(n_{\mathrm{sub}}/2) \mid N$) yields the valid update $h \leftarrow h + (16/v) H_{t,w}(u_{\mathrm{ex}}(d))$ with $d = v(A+h)/16$, updating $A_{2n} \le 16h$.

In `verify.py`, we bracket $\ell_1(r)$ strictly from below by alternating Taylor polynomials of $\log(1+r)$ (order $24$) and $\log(1+r^2)$ (order $15$), bisect to obtain an exact rational upper bound $u \ge u_{\mathrm{ex}}(d)$ on a $10^{-8}$ grid (asserting $u \le 1/5$), compute an exact integer-power upper bound $r \ge u^{1/n_{\mathrm{sub}}}$ on a $10^{-9}$ grid (asserting $r^{n_{\mathrm{sub}}} \le 1/5$), and evaluate $H_{t,w}(r^{n_{\mathrm{sub}}})$ exactly in `fractions.Fraction`. Combining with the quadratic tail bound $A \le 1/2048 \implies A_{2n} \le 960 A^2 \implies A_{2^j N} \le e^{-5 \cdot 2^{j-k}}/960$ for $j \ge k$ (`#4310` §4) and $A_j \le 1/13 < e^{-5/2}$ for $0 \le j < k$ yields:

- **$Q_N \ge 3879/4000 = 0.96975$** (defect $0.03025 > 0.03000$ of `#4310`), $8 \mid N$, $n_{\mathrm{sub}} = 16$, $k = 8$: $A_8 \le 0.000317100 \le 1/2048 \implies \lambda_1(L)/\lambda_0(L) \le \exp(-5/(256N))$ for all cubic $L \ge N$.
- **$Q_N \ge 19393/20000 = 0.96965$** (defect $0.03035$), $8 \mid N$, $n_{\mathrm{sub}} = 16$, $k = 10$: $A_{10} \le 0.000035319 \le 1/2048 \implies \lambda_1(L)/\lambda_0(L) \le \exp(-5/(1024N))$ for all cubic $L \ge N$.
- **$Q_N \ge 606/625 = 0.96960$** (defect $0.03040$), $32 \mid N$, $n_{\mathrm{sub}} = 64$, $k = 10$: $A_{10} \le 0.000000046 \le 1/2048 \implies \lambda_1(L)/\lambda_0(L) \le \exp(-5/(1024N))$ for all cubic $L \ge N$.

(Note: for $L \in [N, 2N)$ and larger, $\ell \le A_n/2$ gives $(\lambda_1/\lambda_0)^n \le R \le A_n$, since $\ell_1(A) \ge A - A^2 \ge A/2$ for $0 \le A \le 1/2$. For $L < N$, `#4310`'s unconditional minorization bound $e^{-120(N-1)^3}$ still applies.) $\square$

---

## 5. Verification

Requires Python 3.10+ standard library only (zero external dependencies):
```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 -I -B -W error verify.py --tamper
```
`verify.sh` output matches `check_output.txt` byte-for-byte (`ALL_CHECKS_PASSED`), and `--tamper` rejects `16/16` negative controls (`TAMPER_TESTS_REJECTED=16/16`). Running under `python3 -O` is rejected with exit code `2`.
