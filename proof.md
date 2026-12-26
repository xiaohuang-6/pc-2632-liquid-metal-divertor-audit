# Analytic Proofs, Certified Bounds, and Primary-Literature Reconciliations for PC-2632

This document proves and certifies four self-contained theorems governing the dimensionless one-dimensional liquid-metal divertor screening system archived for **PC-2632** (`archive/solve.cpp`, function `film()`, lines 73–91) and its physical extensions (vapor shielding, exact open-channel Hartmann magnetohydrodynamics, and free-surface stability). Every symbolic derivation, interval enclosure, and ODE/BVP check is reproduced live by `src/certify_theorems.py` (SymPy + 80-digit `python-flint` Arb and `mpmath`, plus `scipy.integrate.solve_bvp`) and stored in `data/theorem_certs.json`.

> **Honest scope:** These theorems rigorously analyze the PC-2632 PDE/finite-volume screening model and classical reduced-order MHD/free-surface stability laws. They do **not** establish a reactor-qualified engineering operating window, 3D tokamak SOL plasma detachment, substrate corrosion lifetime, high-Z core dilution limits, or tritium inventory balance for a full fusion power plant (`PC-002632` remains open).

---

## 0. Exact System Audited (`archive/solve.cpp`, `film()`)

On $x \in [0, 1]$ with $N = 96$ cells ($\Delta x = 1/96$), $n = 24{,}000$ steps ($\Delta t = 0.001$, $t \in [0, 24]$), initial state $h_i^0 = 1$, $E_i^0 = 0.2$ ($T_i^0 = 0.2$), and inlet boundary $f_0 = d/(1+B^2)$, $q_0 = T_{\mathrm{in}} f_0$ ($T_{\mathrm{in}} = 0.2$), the archived solver advances:

$$
h_i^{n+1} = h_i^n + \Delta t\left(\frac{f_i^n - f_{i+1}^n}{\Delta x} - \mathcal{E}_i^n\right),
$$

$$
E_i^{n+1} = E_i^n + \Delta t\left(\frac{q_i^n - q_{i+1}^n}{\Delta x} + Q_i^n - \kappa T_i^n - (L + T_i^n)\mathcal{E}_i^n\right),
$$

where $\kappa = 0.55$, $L = 2$, $T_i^n = E_i^n / h_i^n$, $f_{i+1}^n = f(h_i^n; B, d)$, $q_{i+1}^n = f_{i+1}^n T_i^n$, and:

- **Flux:** $f(h; B, d) = \dfrac{d h^2}{h + B^2}$, with $B \sim U[0.1, 2.1]$ and $d \sim U[0.7, 1.1]$;
- **Evaporation:** $\mathcal{E}(h, T) = \min\!\left(\alpha h,\, c_0 \exp(\min(8,\, \beta(T - 1)))\right)$ with $\alpha = 0.1$, $c_0 = 0.005$, $\beta = 5$;
- **Heat load:** $Q_i^n = Q_0 \left[1 + 0.2\tanh F_{n+1} + 2 b \exp\!\left(-\left(\frac{(n \bmod 1000) - 300}{60}\right)^2\right)\right] \exp\!\left(-\left(\frac{i\Delta x - 0.5}{0.23}\right)^2\right)$, with $Q_0 = 0.5 + 0.35 a$ ($a \in \{0,1,2,3\}$), $b \in \{0,1\}$, and $F_{n+1} = 0.995 F_n + 0.1 \xi_n$, $\xi_n \sim \mathcal{N}(0, 1)$, $F_0 = 0$.

Notice the RNG seed is `1000003 * 2632 + rep`, **independent of control case** $c = a + 4b$. Thus $(B, d, \{F_n\})$ are identically shared across all 8 controls for each replicate index (`crn_max_dB = 0`, `crn_max_ddrive = 0`), enabling Common-Random-Number (CRN) variance reduction of up to **117.2×** (10.83× SE reduction) on paired pulse contrasts (`peakT`, $a=2$).

In the continuum limit ($\Delta x, \Delta t \to 0$), substituting $\partial_t h + \partial_x f(h) = -\mathcal{E}$ into $\partial_t (hT) + \partial_x (T f(h)) = Q - \kappa T - (L+T)\mathcal{E}$ cancels $-T\mathcal{E}$ identically, yielding the thermodynamically consistent enthalpy-temperature form:

$$
h\big(\partial_t T + u(h)\partial_x T\big) = Q(x,t) - \kappa T - L\,\mathcal{E}(h, T), \qquad u(h) = \frac{f(h)}{h} = \frac{d h}{h + B^2}.
$$

---

## Theorem 1 (Convex Conservation Law, Exact Dry-Out Potential, Discrete Invariant Region & Negative-$T$ Pathology)

Let $B > 0$, $d > 0$, $\alpha > 0$, and $h > 0$.

1. **(Strict monotonicity, convexity, and wave speed)** The flux $f(h; B, d) = d h^2/(h + B^2)$ satisfies

   $$
   f'(h) = \frac{d h(h + 2B^2)}{(h + B^2)^2} \in (0, d), \qquad f''(h) = \frac{2 d B^4}{(h + B^2)^3} > 0,
   $$

   and the kinematic characteristic velocity $c(h) = f'(h)$ satisfies

   $$
   \frac{c(h)}{u(h)} = 1 + \frac{B^2}{h + B^2} \in (1, 2).
   $$

   Consequently, characteristics propagate strictly rightward (making the upwind flux $f_{i+1} = f(h_i)$ monotone), and $c(h)/u(h) \to 2$ as $h \to 0$ (thin-film depletion waves travel nearly twice as fast as bulk fluid particles).

2. **(Exact closed-form dry-out potential & impossibility of dry-out in `PC-2632`)** Define the potential

   $$
   \Phi_B(h) := \ln(h + B^2) - \frac{B^2}{h + B^2}, \qquad \Phi_B'(h) = \frac{h + 2B^2}{(h + B^2)^2} = \frac{f'(h)}{d h} > 0.
   $$

   Under saturated evaporation $\mathcal{E}(h, T) = \alpha h$, the steady ODE $\partial_x f(h) = -\alpha h$ integrates in exact closed form to $\Phi_B(h(x)) = \Phi_B(1) - \frac{\alpha}{d} x$. Therefore, unlike linear advection $f(h) = u h$ (which decays exponentially without vanishing), the saturated film hits $h = 0$ at the **finite dry-out length**

   $$
   x_{\mathrm{dry}}(B, d, \alpha) = \frac{d}{\alpha}\big(\Phi_B(1) - \Phi_B(0)\big) = \frac{d}{\alpha}\left[\ln\!\left(1 + \frac{1}{B^2}\right) + \frac{1}{1 + B^2}\right].
   $$

   Because $x_{\mathrm{dry}}(B, d, \alpha)$ is strictly increasing in $d$ and strictly decreasing in $B$, over the entire sampled box $(B, d) \in [0.1, 2.1] \times [0.7, 1.1]$ with $\alpha = 0.1$, its 80-dps Arb minimum occurs at $(B, d) = (2.1, 0.7)$:

   $$
   x_{\mathrm{dry}}(2.1, 0.7, 0.1) = 2.72452100864033224896629170345\ldots > 1,
   $$

   yielding the uniform continuum lower bound

   $$
   h_{\mathrm{sat}}(1; B, d) = \Phi_B^{-1}\!\left(\Phi_B(1) - \frac{\alpha}{d}\right) \ge h_{\mathrm{sat}}(1; 2.1, 0.7) = 0.597438831310362206655800441619\ldots
   $$

3. **(Discrete invariant region, monotone comparison, and global balances)** Let $\lambda := d \frac{\Delta t}{\Delta x} + \alpha \Delta t$. Whenever $\lambda \le 1$ (for `PC-2632`, $\max \lambda = 1.1 \times 96 \times 0.001 + 0.1 \times 0.001 = 0.1057 < 1$):
   - **Invariant thickness:** $0 \le h_i^n \le 1$ for all $i, n$ (by induction: $h_i^{n+1} \ge h_i^n(1 - \frac{\Delta t}{\Delta x}\frac{d h_i^n}{h_i^n+B^2} - \alpha\Delta t) \ge h_i^n(1 - \lambda) \ge 0$, and by the mean value theorem $f(1) - f(h_i^n) \le d(1 - h_i^n)$, so $h_i^{n+1} \le (1 - d\frac{\Delta t}{\Delta x}) h_i^n + d\frac{\Delta t}{\Delta x} \le 1$).
   - **Discrete monotone comparison:** Write $h_i^{n+1} = \Psi(h_{i-1}^n, h_i^n, \mathcal{E}_i^n)$. We have $\partial \Psi/\partial h_{i-1} = \frac{\Delta t}{\Delta x} f'(h_{i-1}) > 0$, $\partial \Psi/\partial h_i = 1 - \frac{\Delta t}{\Delta x} f'(h_i) \ge 1 - d\frac{\Delta t}{\Delta x} > 0$, and $\partial \Psi/\partial \mathcal{E}_i = -\Delta t < 0$. Comparing any trajectory with $\mathcal{E}_i^n \le \alpha h_i^n$ against the exact discrete steady saturated profile $h_i^{\mathrm{sat}}$ solving $f(h_i^{\mathrm{sat}}) + \alpha\Delta x\, h_i^{\mathrm{sat}} = f(h_{i-1}^{\mathrm{sat}})$ ($h_{-1}^{\mathrm{sat}} = 1$) gives, by induction (since $h_i^0 = 1 \ge h_i^{\mathrm{sat}}$ and $h_i^{\mathrm{sat}}$ is a fixed point of $\Psi(\cdot, \cdot, \alpha h_i^{\mathrm{sat}})$),

     $$
     h_i^n \ge h_i^{\mathrm{sat}} \ge h_{N-1}^{\mathrm{sat}} \quad \forall\, i \in \{0,\dots,N-1\},\ \forall\, n \ge 0,\ \forall\, Q_i^n \ge 0.
     $$

     At $(B, d) = (2.1, 0.7)$, $N = 96$: $h_{95}^{\mathrm{sat}} = 0.598455867357304\ldots$, exceeding $h_{\mathrm{sat}}(1) = 0.597438831310362\ldots$ by $+0.001017036046942$ because upwind cell evaluation uses $-\alpha h_i > -\alpha h(x)$ on a decreasing profile.
   - **Telescoping global conservation:** Summing over $i = 0, \dots, N-1$ and $t = 0, \dots, n-1$ gives exact discrete identities for total mass $H = \Delta x \sum_i h_i$ and total enthalpy $E_{\mathrm{tot}} = \Delta x \sum_i E_i$.

4. **(Negative-temperature pathology)** Because $\mathcal{E}(h, 0) = \min(\alpha h, c_0 e^{-5}) = 3.3689734995427335\times 10^{-5} > 0$ (for $h \ge 3.37\times 10^{-4}$) does not vanish at $T = 0$, the archived scheme lacks positivity of $T$ when $Q = 0$ and $T_{\mathrm{in}} = 0$.

### Proof & Certification Summary

- SymPy verifies $f'$, $f''$, $c/u$, $\Phi_B' = f'/(dh)$, and $x_{\mathrm{dry}}$ identically (`theorem1.flux_identities_sympy = "EXACT"`, `theorem1.Phi_B_antiderivative_sympy = "EXACT"`).
- **Zero violations across all 8,192 archived rows:** `viol_cont = 0`, `viol_disc = 0`, with minimum margin `minFilm - h_sat(1) = +0.085824` (case 7, rep 176; discrete margin `+0.085784`). Therefore, the `0.1*h` cap mathematically guarantees $h \ge 0.597439$ (continuum) / $0.598456$ (discrete $N = 96$) over the sampled box $(B, d) \in [0.1, 2.1] \times [0.7, 1.1]$, ruling out dry-out ($h = 0$), though it does **not** force or imply the larger observed minimum `minFilm >= 0.831865` (separately, removing the cap in `case 7` lowers `minFilm_min` from `0.831827` to `0.576261`).
- **Global conservation across all 8,192 replays:** `max|mass_err| = 1.423e-11`, `max|energy_err| = 4.778e-12`.
- **Negative-$T$ witness (`data/witnesses.json`):** At $Q = 0$, $T_{\mathrm{in}} = 0$, $B = 1.0$, $d = 0.8$, after 2,000 steps the original scheme yields $T_{\min} = T_{\mathrm{out}} = -8.168946\times 10^{-5} < 0$.
- **Inlet cooling below $T_{\mathrm{in}}$:** Even inside the archived ensemble (`case 0`), $T$ cools down to $0.117401 < T_{\mathrm{in}} = 0.2$ near the weakly heated inlet because $Q(0) \approx 0.00886\,Q_0 < \kappa T_{\mathrm{in}} = 0.11$.

---

## Theorem 2 (Exact Lambert-$W$ Equilibrium, Clamp Slope Jump, Unclamped Dry-Out Bound & Vapor-Shielding Fixed Point)

Consider the thermal source balance $Q = \kappa T + L \mathcal{E}(h, T)$ ($\kappa = 0.55$, $L = 2$, $c_0 = 0.005$, $\beta = 5$, $\alpha = 0.1$).

1. **(Exact unsaturated equilibrium via Lambert $W_0$)** Whenever $c_0 e^{\beta(T-1)} < \alpha h$ and $\beta(T-1) < 8$, the zero-advection equilibrium $\kappa T + L c_0 e^{\beta(T-1)} = Q$ has the unique closed-form solution

   $$
   T_{\mathrm{eq}}(Q) = \frac{Q}{\kappa} - \frac{1}{\beta} W_0\!\left(\frac{\beta L c_0}{\kappa}\exp\!\left(\beta\left(\frac{Q}{\kappa} - 1\right)\right)\right).
   $$

   *Proof:* Multiply $\kappa(Q/\kappa - T) = L c_0 e^{\beta(T-1)}$ by $\frac{\beta}{\kappa} e^{\beta(Q/\kappa - T)}$ to obtain $w e^w = z$ with $w = \beta(Q/\kappa - T) > 0$ and $z = \frac{\beta L c_0}{\kappa} e^{\beta(Q/\kappa - 1)} > 0$. Since $w e^w$ is strictly increasing on $[0,\infty)$, the unique positive solution is $w = W_0(z)$. $\square$

2. **(Exact clamp threshold and $31/11$ slope-jump runaway)** At film depth $h$, the evaporation cap $\mathcal{E} = \alpha h$ activates exactly at

   $$
   T_{\mathrm{clamp}}(h) = 1 + \frac{1}{\beta}\ln\!\left(\frac{\alpha h}{c_0}\right), \qquad Q_{\mathrm{clamp}}(h) = \kappa T_{\mathrm{clamp}}(h) + \alpha L h.
   $$

   At $h = 1$: $T_{\mathrm{clamp}}(1) = 1.599146454710798\ldots$ and $Q_{\mathrm{clamp}}(1) = 1.079530550090939\ldots$. The marginal thermal sensitivity $dT_{\mathrm{eq}}/dQ$ jumps discontinuously across $Q_{\mathrm{clamp}}(h)$ from

   $$
   \left.\frac{dT_{\mathrm{eq}}}{dQ}\right|_{-} = \frac{1}{\kappa + \beta L \alpha h} \quad\text{to}\quad \left.\frac{dT_{\mathrm{eq}}}{dQ}\right|_{+} = \frac{1}{\kappa}.
   $$

   At $h = 1$, this jumps from $1/1.55 \approx 0.645161$ to $1/0.55 \approx 1.818182$ — an **exact factor of $31/11 \approx 2.818182\times$** loss of evaporative buffering. (Note: the secondary cap $\beta(T-1) = 8$ lies at $T = 2.6$, never reached in the archived ensemble where `maxT = 2.495966` and `clamp_exp_runs = 0`.)

3. **(Strict sufficient wet-coverage bound without the `0.1*h` cap)** Suppose the artificial `0.1*h` and `exp(8)` caps are removed, leaving strictly increasing $\mathcal{E}(T) = c_0 e^{\beta(T-1)}$, with uniform steady heat flux $Q > 0$ and inlet flux $f_0 = d/(1+B^2)$ at $T_{\mathrm{in}} = 0.2$. Define $T_{\mathrm{dry}}^{\mathrm{eq}} := 1 + \frac{1}{\beta}\ln(f_0/c_0)$ and

   $$
   Q_{\mathrm{dry}}^{\mathrm{eq}}(B, d) := \kappa T_{\mathrm{dry}}^{\mathrm{eq}} + L f_0.
   $$

   If $Q < Q_{\mathrm{dry}}^{\mathrm{eq}}(B, d)$ and $T_{\mathrm{in}} \le T_{\mathrm{eq}}(Q)$, then at any steady maximum of $T(x)$ we have $\partial_x T \ge 0$, so $\kappa T + L \mathcal{E}(T) \le Q$, hence $T(x) \le T_{\mathrm{eq}}(Q) < T_{\mathrm{dry}}^{\mathrm{eq}}$ and $\mathcal{E}(T(x)) < f_0$ for all $x \in [0, 1]$. Thus $f(1) = f_0 - \int_0^1 \mathcal{E}(x)\,dx > 0$: **no dry-out can occur below $Q_{\mathrm{dry}}^{\mathrm{eq}}$**. Because cold inlet liquid ($T_{\mathrm{in}} = 0.2$) additionally removes sensible heat by advection before reaching $T_{\mathrm{dry}}^{\mathrm{eq}}$, the true 1D dry-out threshold $Q_{\mathrm{dry}}^{\mathrm{num}}$ strictly exceeds $Q_{\mathrm{dry}}^{\mathrm{eq}}$ (confirmed 5/5 in `data/witnesses.json`, e.g. at $(B,d) = (2.1, 0.7)$: $Q_{\mathrm{dry}}^{\mathrm{eq}} = 1.1667 < Q_{\mathrm{dry}}^{\mathrm{num}} \in [1.293206, 1.293207]$; at $(0.5, 0.9)$: $Q_{\mathrm{dry}}^{\mathrm{eq}} = 2.5367 < Q_{\mathrm{dry}}^{\mathrm{num}} \in [3.725983, 3.725985]$).

4. **(Self-consistent vapor-shielding fixed point)** Replace rigid loading $Q_0$ by attenuated loading $Q_{\mathrm{net}}(T) = Q_0 / (1 + \gamma_s \mathcal{E}(T))$ ($\gamma_s > 0$). Equilibrium requires $F(T) := (\kappa T + L \mathcal{E}(T))(1 + \gamma_s \mathcal{E}(T)) = Q_0$. On any interval where $\mathcal{E} \in C^1$ is positive and strictly increasing ($\mathcal{E}' > 0$), $F'(T) > 0$, yielding a **unique** equilibrium $T_*(Q_0)$ with strictly suppressed sensitivity

   $$
   \frac{dT_*}{dQ_0} = \frac{1}{(1 + \gamma_s \mathcal{E})(\kappa + L \mathcal{E}') + \gamma_s Q_{\mathrm{net}} \mathcal{E}'} < \frac{1}{\kappa + L \mathcal{E}'}.
   $$

   - For unbounded exponential evaporation $\mathcal{E}(T) = c_0 e^{\beta(T-1)}$ on $\mathbb{R}$, as $Q_0 \to \infty$ we have $L \gamma_s \mathcal{E}(T_*)^2 \sim Q_0$, proving exact **logarithmic clamping**:

     $$
     T_*(Q_0) = 1 + \frac{1}{2\beta}\ln\!\left(\frac{Q_0}{L \gamma_s c_0^2}\right) + o(1).
     $$

     At $\gamma_s = 5$ and $Q_0 = 10^{16}$ (80-dps `mpmath`), $T_* = 5.5135411074$ versus $T_{\mathrm{asym}} = 5.5135411128$ (difference $-5.43\times 10^{-9}$, ratio $0.999999999016$).
   - For Hertz–Knudsen Arrhenius evaporation $\mathcal{E}_{\mathrm{HK}}(T) = A T^{-1/2} e^{-B_v/T}$ matched in value ($0.005$) and logarithmic slope ($5$) at $T = 1$ ($B_v = 5.5$, $A = 0.005 e^{5.5}$), $\lim_{T\to 0^+} \mathcal{E}_{\mathrm{HK}}(T) = 0$ (eliminating the negative-$T$ pathology of Theorem 1.4!), and $\mathcal{E}_{\mathrm{HK}}'(T) = \mathcal{E}_{\mathrm{HK}}(T)(B_v/T^2 - 1/(2T)) > 0$ strictly on the physical monotone interval $T \in (0, 2B_v) = (0, 11.0)$, giving uniqueness up to $Q_0^{\max} = 13.766257$ at $\gamma_s = 5$. (For $T > 2B_v$, the constant-$\Delta H_{\mathrm{vap}}$ formula turns downward past the physical critical-point breakdown.)

### Certification Summary

- Lambert-$W_0$ residual at 80 dps across $Q \in \{0.2, 0.5, 0.85, 1.0, 1.0795\}$: `<= 2.11e-81` (`0.0` at $Q = 0.5, 0.85, 1.0$).
- Exact `slope_jump_ratio = 31/11` verified to `< 1e-78`.
- **Archived clamp impact (`replay_audit.json`):** `818 / 8,192` runs (`c=3: 212`, `c=6: 167`, `c=7: 439` = `42.9%` of `c=7`) and `165,547,443` cell-steps hit the `0.1*h` clamp! Removing the cap in `ablation.json` (`c=7`) drops `peakT_max` from `2.495551` to `2.053358` (`-17.7%`) while deepening `minFilm_min` from `0.831827` to `0.576261` (**2.52×** deeper thinning).

---

## Theorem 3 (Exact Open-Channel Hartmann MHD Velocity Law, Wall-Conductance Dichotomy & Dry-Out Universality)

Consider a steady, laminar, fully developed conducting liquid film of depth $h > 0$, viscosity $\mu > 0$, and electrical conductivity $\sigma > 0$, driven by effective body force $f_0 = \rho g \sin\theta > 0$ along an inclined plate ($y = 0$, no-slip $u(0) = 0$) with a stress-free top ($y = h$, $u'(h) = 0$) under a transverse magnetic field $B > 0$ and side/backing wall conductance ratio $c_w = \sigma_w t_w / (\sigma h) \ge 0$ (circuit closure $\int_0^h \sigma(E_z + uB)\,dy + \sigma_w t_w E_z = 0$). Set $\mathrm{Ha} := B h \sqrt{\sigma/\mu}$ and $G(\mathrm{Ha}) := \frac{\tanh \mathrm{Ha}}{\mathrm{Ha}}$.

1. **(Exact closed-form velocity and volumetric flux)** The unique solution satisfies $E_z = -\bar{u} B/(1 + c_w)$ and

   $$
   u(y) = \left(\frac{f_0}{\sigma B^2} + \frac{\bar{u}}{1 + c_w}\right)\left(1 - \frac{\cosh(\mathrm{Ha}(1 - y/h))}{\cosh \mathrm{Ha}}\right),
   $$

   with volumetric flux per unit width $f_{\mathrm{MHD}}(h; B, c_w) = \bar{u} h$ given by

   $$
   f_{\mathrm{MHD}}(h; B, c_w) = \frac{f_0 h^3}{\mu} \cdot \frac{(1 + c_w)\big(1 - G(\mathrm{Ha})\big)}{\mathrm{Ha}^2\big(c_w + G(\mathrm{Ha})\big)}.
   $$

   *Proof:* Direct substitution yields $\mu u'' - \sigma B^2 u = -f_0 - \sigma B^2 \bar{u}/(1+c_w)$, $u(0) = 0$, $u'(h) = 0$; averaging over $[0, h]$ gives $\bar{u} = (\frac{f_0}{\sigma B^2} + \frac{\bar{u}}{1+c_w})(1 - G(\mathrm{Ha}))$, which solves linearly for $\bar{u}$ using $\sigma B^2 = \mu \mathrm{Ha}^2 / h^2$; circuit closure holds identically. Verified symbolically in SymPy (`theorem3.ode_bc_mean_circuit_sympy = "EXACT"`). $\square$

2. **(Exact asymptotics and wall-conductance dichotomy)**
   - **Zero-field limit ($\mathrm{Ha} \to 0$):** Expanding in SymPy yields the exact coefficient

     $$
     \frac{f_{\mathrm{MHD}}}{f_0 h^3/(3\mu)} = 1 - \frac{6 c_w + 1}{15(c_w + 1)}\,\mathrm{Ha}^2 + O(\mathrm{Ha}^4),
     $$

     recovering Nusselt/Poiseuille scaling $f \propto h^3$ (`-1/15` for $c_w = 0$; `-2/5` as $c_w \to \infty$).
   - **Strong-field insulating limit ($c_w = 0$, $\mathrm{Ha} \to \infty$):** $f_{\mathrm{MHD}} \sim \dfrac{f_0 h^2}{B\sqrt{\sigma\mu}}$ (exponent $h^2 B^{-1}$, **not** `solve.cpp`'s $h^2 B^{-2}$).
   - **Strong-field conducting limit ($c_w \to \infty$, $\mathrm{Ha} \to \infty$):** $f_{\mathrm{MHD}} \sim \dfrac{f_0 h}{\sigma B^2}$ (exponent $h^1 B^{-2}$, **not** `solve.cpp`'s $h^2 B^{-2}$).
   - **Exact insulating-to-conducting flux ratio:** Identically for **all** $\mathrm{Ha} > 0$,

     $$
     \frac{f_{\mathrm{MHD}}(h; B, c_w = 0)}{f_{\mathrm{MHD}}(h; B, c_w = \infty)} = \frac{1}{G(\mathrm{Ha})} = \mathrm{Ha}\coth\mathrm{Ha}.
     $$

     At $\mathrm{Ha} = 40$ ($B \approx 0.5\text{ T}$ for GaInSn in `arXiv:2505.08512`), this ratio is $40.000000$; at $\mathrm{Ha} = 100$, $100.000000$; at $\mathrm{Ha} = 130$ ($B \approx 1.61\text{ T}$), $130.000000$. This quantifies the severe MHD drag penalty behind DOE Roadmap Gap B4's call for liquid-lithium-compatible insulating substrates.

3. **(Exact finite-distance dry-out for all finite $B$ and $c_w$, vs. large-$\mathrm{Ha}$ approximation)** Under $\partial_x f(h) = -\alpha h$ with $h(0) = h_0 > 0$, $h$ reaches $0$ at a finite distance $x_{\mathrm{dry}} < \infty$ if and only if $\int_0^{h_0} \frac{f'(h)}{h}\,dh < \infty$. Because $\mathrm{Ha}(h) = B h \sqrt{\sigma/\mu}$ is **proportional to $h$**, for **every fixed finite $B > 0$ and every wall conductance ratio $c_w \in [0, \infty]$** (including perfectly conducting walls $c_w = \infty$), $\mathrm{Ha}(h) \to 0$ as $h \to 0$ and hence the exact Hartmann flux obeys $f_{\mathrm{MHD}}(h; B, c_w) \sim \frac{f_0 h^3}{3\mu}$ (not $h/B^2$). Consequently, $f_{\mathrm{MHD}}'(h)/h \sim \frac{f_0}{\mu} h$ is integrable at $h = 0$, so **exact finite-$B$ open-channel Hartmann films always reach $h = 0$ at a finite distance** — just like Poiseuille ($h^3$), insulating large-$\mathrm{Ha}$ ($h^2/B$), and `solve.cpp` ($h^2/(h+B^2)$). Explicitly, with $L_{\mathrm{cond}} = f_0/(\alpha \sigma B^2)$ and $\mathrm{Ha}_0 = B h_0 \sqrt{\sigma/\mu}$:
   - For exact conducting walls ($c_w = \infty$), $f_{\mathrm{MHD}}(h) = \frac{f_0}{\sigma B^2}\!\left(h - \frac{\tanh(\kappa h)}{\kappa}\right)$ ($\kappa = B\sqrt{\sigma/\mu}$), so $f_{\mathrm{MHD}}'(h) = \frac{f_0}{\sigma B^2}\tanh^2(\kappa h)$ and

     $$
     x_{\mathrm{dry}}^{\mathrm{cond}}(\mathrm{Ha}_0) = L_{\mathrm{cond}}\int_0^{\mathrm{Ha}_0} \frac{\tanh^2 u}{u}\,du < \infty.
     $$

   - For exact insulating walls ($c_w = 0$), $f_{\mathrm{MHD}}(h) = \frac{f_0}{\sigma B^2}\,h(\kappa h\coth(\kappa h) - 1)$, yielding a strictly larger finite $x_{\mathrm{dry}}^{\mathrm{insul}}(\mathrm{Ha}_0) = L_{\mathrm{cond}}\int_0^{\mathrm{Ha}_0}\frac{2u\coth u - u^2\operatorname{csch}^2 u - 1}{u}\,du$ (scaling as $2\,\mathrm{Ha}_0 L_{\mathrm{cond}}$ as $\mathrm{Ha}_0 \to \infty$).
   - **Large-$\mathrm{Ha}$ approximation only:** The exponential, never-dry decay $h(x) = h_0 \exp(-\alpha \sigma B^2 x / f_0)$ holds **only inside the asymptotic large-$\mathrm{Ha}$ approximation** $f \approx f_0 h / (\sigma B^2)$, which requires $\mathrm{Ha}(h) \gg 1$ ($h \gg B^{-1}\sqrt{\mu/\sigma}$) and breaks down before $h = 0$. As $\mathrm{Ha}_0 \to \infty$ (i.e., $B \to \infty$), $x_{\mathrm{dry}}^{\mathrm{cond}}/L_{\mathrm{cond}} \sim \ln\mathrm{Ha}_0 + O(1)$ diverges only logarithmically, reflecting the transient exponential slowing while $\mathrm{Ha}(h) \gg 1$.

4. **(Local thinning elasticity, explicit Hartmann variant choices, and comparison with `arXiv:2505.08512`)** For small evaporative flux loss $\Delta f$ at fixed inlet flux $f_0$, $\Delta h / h_0 \approx \Delta f / (p f_0)$ where $p = d\ln f / d\ln h$. Thus insulating Hartmann ($p \to 2$) experiences roughly **half** the fractional thinning of conducting Hartmann ($p \to 1$). **Explicit modeling choices in `src/solve_fixed.cpp`:** All Hartmann ablation variants set the Hartmann-number scale $\mathrm{Ha}(h) = 2Bh$ (`ha_scale = 2.0`), with dimensionless flux normalized so $f_{\mathrm{MHD}}(1; \mathrm{Ha}\to 0) = d$. Moreover, the original `hartmann_insul` and `hartmann_cond` variants **additionally reset the bulk driving force** `drive_h` per sample so that $f_{\mathrm{MHD}}(1, B, \text{drive\_h}) = f_0 = d/(1 + 1.1^2)$ (canceling the $B$-dependence of the flux at $h = 1$ to isolate the local elasticity $p = d\ln f/d\ln h$). Under that rescaling at `c=7`, `hartmann_insul` gives `minFilm_min = 0.953698` (thinning `0.046302`) and `hartmann_cond` gives `0.927422` (thinning `0.072578`). Without the `drive_h` reset (keeping one driving force `drive_h = d` for both laws and $\mathrm{Ha} = 2Bh$):
   - Common fixed inlet $f_0 = d/(1 + 1.1^2)$: `hartmann_insul_unrescaled_f0B1p1` gives `minFilm_min = 0.737391` (`minFilm_mean = 0.808839`, `peakT_max = 1.736004`), and `hartmann_cond_unrescaled_f0B1p1` gives `0.367224` (`minFilm_mean = 0.851100`, `peakT_max = 2.077955`).
   - Each law's own flux at $h = 1$, $f_0 = f_{\mathrm{MHD}}(1, B, d)$: `hartmann_insul_self_f0` gives `minFilm_min = 0.978850` (`minFilm_mean = 0.996660`, `peakT_max = 1.533670`), and `hartmann_cond_self_f0` gives `0.067524` across 1,024 replicates (`minFilm_mean = 0.849539`, `peakT_max = 2.105064`, `evap_mean = 0.610525`, `dryouts = 0`; strong conducting drag at high $B$ throttles the inlet and drives extreme thinning).
   Thus values above `0.92` apply strictly to the inlet-flux-matched (`drive_h`-reset) elasticity controls, not to unrescaled field sweeps where insulating/conducting drag changes the bulk transport speed relative to inlet supply.

   Meanwhile, comparing against **Wang et al. (2025), `arXiv:2505.08512`** (Ga⁶⁷In²⁰·⁵Sn¹²·⁵ with $\rho = 6360\text{ kg/m}^3$, $\gamma = 0.533\text{ N/m}$, $\nu = 2.98\times 10^{-7}\text{ m}^2/\text{s}$, $\sigma = 3.1\times 10^6\text{ S/m}$, inlet opening $l = 2\text{ mm}$, giving $\mu = 1.89528\times 10^{-3}\text{ Pa}\cdot\text{s}$ and $\mathrm{Ha}/B = 80.886\text{ T}^{-1}$, so $\mathrm{Ha} = 40.44$ at $0.5\text{ T}$ and $130.23$ at $1.61\text{ T}$):
   - Any 1D fully-developed drag law predicts monotonic **thickening** ($\delta/\delta_0 \ge 1$) at constant flux as $B$ increases.
   - Experimentally, on insulating **MIFILM** microstructured substrates, 2D turbulence-to-quasi-2D flow rearrangement initially **accelerates and thins** the film ($\delta_{\mathrm{rel}} = 0.101 N^{-0.25} - 0.203$, crossing zero at $N = (0.101/0.203)^4 = 0.06128$ and stabilizing for $N > N_{\mathrm{cr}} = 1$). On **conductive flat** substrates, MHD drag dominates for $N > 1$ ($\delta_{\mathrm{rel}} = 0.0386 N - 0.0109$, crossing zero at $N = 0.2824$).
   - Crucially, in `solve.cpp`, `f[0] = d/(1+B^2)` is the model's **own** flux $dh^2/(h+B^2)$ evaluated at the initial depth $h = 1$ — i.e., a consistent $B$-dependent inlet boundary condition (a **modeling choice**, **not** an implementation defect or bug). Still, because both `f[0]` and bulk `f(h; B, d)` depend on $B$, the ensemble exhibits strong field correlation `corr(B, peakT) = +0.9557` (`c=7`). Isolating **only** the inlet flux (`const_f0_only_left`: fixing `f[0] = d/(1+1.1^2)` while keeping bulk `B`, the `0.1*h`/`exp(8)` caps, left-face `x`, and explicit Forward Euler) reduces `c=7` `peakT_max` from `2.495966` to `2.035717` (**−18.4%**), raises `peakT_mean` from `1.546819` to `1.614947` (`+4.4%`), and lowers `minFilm_min` from `0.831865` to `0.434130` (because decoupling `f[0]` from bulk $B$ creates an inlet/bulk transport mismatch whenever bulk $B < 1.1$). Setting **both** `f[0]` and bulk $B=1.1$ while keeping the caps (`const_f0_bulk_B1p1_left`) yields `peakT_max = 1.705108` (−31.7%) and `minFilm_min = 0.940186`; the multi-change `const_flux` variant (which additionally removes the evaporation cap via implicit source splitting and uses cell-centered heating) yields `peakT_max = 1.694715` (**−32.1%** vs. `orig_cell_center` `2.495551`) and `minFilm_min = 0.934400`. (For reference, `bulk_B1p1_only_left` gives `peakT_max = 2.669542` and `minFilm_min = 0.505171`, while `unclamped_only_left` gives `2.053042` and `0.576453`.)
   - **Exact finite-$B$ dry-out values certified (`data/theorem_certs.json`):** With $L_{\mathrm{cond}} = f_0/(\alpha\sigma B^2)$, exact conducting ($c_w = \infty$) vs. insulating ($c_w = 0$) dimensionless dry-out lengths are finite at every $\mathrm{Ha}_0$: `Ha0 = 1`: `0.3787 / 0.4745`; `Ha0 = 5`: `1.8190 / 6.6978`; `Ha0 = 10`: `2.5121 / 16.0043`; `Ha0 = 40`: `3.8984 / 74.6180`; `Ha0 = 100`: `4.8147 / 193.7017` (showing the slow logarithmic growth $\ln\mathrm{Ha}_0 + O(1)$ of the conducting case vs. $2\,\mathrm{Ha}_0$ for insulating walls).

---

## Theorem 4 (Exact Free-Surface Stability Thresholds & MIFILM Wetting Check)

1. **(MHD-damped Rayleigh–Taylor dispersion & capillary pore stabilization)** Under destabilizing normal acceleration $g_{\mathrm{eff}} > 0$ (e.g., vapor recoil, $\mathbf{J}\times\mathbf{B}$, or inverted gravity), replacing the Poiseuille mobility $h^2/(3\mu)$ with the exact Hartmann mobility $M(h; B, c_w) = f_{\mathrm{MHD}}/(f_0 h)$ from Theorem 3 yields the long-wave lubrication growth rate

   $$
   \omega(k) = h\,M(h; B, c_w)\big(\rho g_{\mathrm{eff}} k^2 - \gamma k^4\big),
   $$

   with exact cutoff $k_c = \sqrt{\rho g_{\mathrm{eff}}/\gamma}$, fastest-growing mode $k_* = k_c/\sqrt{2}$, and $\omega_{\max} = h M \rho^2 g_{\mathrm{eff}}^2 / (4\gamma)$. On a circular capillary pore of radius $R_p$ with pinned contact line ($\eta(R_p) = 0$), the lowest axisymmetric mode gives $k_1 = j_{0,1}/R_p$ ($j_{0,1} = 2.40482555769577277\ldots$), and the lowest volume-conserving ($\int \eta\,dA = 0$, $\eta = J_1(kr)\cos\theta$) mode gives $k_1 = j_{1,1}/R_p$ ($j_{1,1} = 3.83170597020751232\ldots$), yielding complete RT stabilization for $g_{\mathrm{eff}} < g_{\mathrm{eff}}^{\mathrm{crit}} = \gamma k_1^2 / \rho$. Evaluating on GaInSn properties from `arXiv:2505.08512` (capillary length $\ell_c = \sqrt{\gamma/(\rho g)} = 2.9233\text{ mm}$):
   - OLMAT-scale pore ($30\ \mu\text{m}$ diameter, $R_p = 15\ \mu\text{m}$, from `10.1007/s10894-023-00373-9`): $g_{\mathrm{eff}}^{\mathrm{crit}} = 2.154\times 10^6\text{ m/s}^2$ ($j_{0,1}$) and $5.469\times 10^6\text{ m/s}^2$ ($j_{1,1}$);
   - MIFILM pillar half-spacing ($L = 500\ \mu\text{m}$, $R_p = 250\ \mu\text{m}$, `arXiv:2505.08512`): $1.969\times 10^4\text{ m/s}^2$ ($j_{1,1}$);
   - Unpinned $10\text{ mm}$ open slot ($k_1 = \pi/0.01\text{ m}^{-1}$): $8.271\text{ m/s}^2 < g = 9.807\text{ m/s}^2$ (RT-unstable under gravity alone!).

2. **(Kelvin–Helmholtz shear threshold)** For a dense liquid ($\rho_l$) sheared by parallel plasma/vapor flow ($\rho_p$, relative velocity $U_{\mathrm{rel}}$) under stabilizing normal acceleration $g_{\mathrm{eff}} > 0$ and surface tension $\gamma$, the classical inviscid dispersion is stable for all $k > 0$ iff

   $$
   U_{\mathrm{rel}}^2 \le U_{\mathrm{crit}}^2 = \frac{2(\rho_l + \rho_p)}{\rho_l \rho_p}\sqrt{\gamma(\rho_l - \rho_p) g_{\mathrm{eff}}},
   $$

   attained at $k_{\mathrm{KH}} = \sqrt{(\rho_l - \rho_p)g_{\mathrm{eff}}/\gamma}$. On a pinned domain enforcing $k \ge k_1 > k_{\mathrm{KH}}$, the threshold increases to $U_{\mathrm{crit}}^2(k_1) = \frac{\rho_l+\rho_p}{\rho_l\rho_p}\big(\frac{(\rho_l-\rho_p)g_{\mathrm{eff}}}{k_1} + \gamma k_1\big)$.

3. **(Exact nonlinear thermocapillary/Marangoni dry-patch criterion)** For a steady, zero-flux thin film subject to a surface-tension temperature gradient $\gamma_T = d\gamma/dT = -|\gamma_T| < 0$, the exact lubrication balance reads

   $$
   -\frac{h^2}{2\mu}|\gamma_T| T'(x) - \frac{h^3}{3\mu}\rho g h'(x) + \frac{h^3}{3\mu}\gamma h'''(x) = 0 \iff h''' - \frac{\rho g}{\gamma} h' = \frac{3|\gamma_T|}{2\gamma}\frac{T'(x)}{h}.
   $$

   - **Exact hydrostatic solution ($\gamma h'''$ negligible, $\mathrm{Bo}_{\mathrm{eff}} = \rho g \ell^2/\gamma \gg 1$):** Integrating directly yields the closed-form rupture law (verified identically in SymPy: `theorem4.marangoni_hydrostatic_ode_sympy = "EXACT"`):

     $$
     h(x)^2 = h_0^2 - \frac{3|\gamma_T|}{\rho g}\big(T(x) - T_0\big) \implies \Delta T_{\mathrm{dry}}^{\mathrm{Ma}} = \frac{\rho g h_0^2}{3|\gamma_T|}.
     $$

   - **Full nonlinear capillary-Marangoni BVP (`scipy.integrate.solve_bvp`):** Scaling $x$ by hotspot half-width $\ell$ and $h$ by $h_0$ with $T(x) = T_0 + \Delta T e^{-x^2}$ defines $\mathcal{M}_* := \frac{3|\gamma_T|\Delta T\,\ell^2}{2\gamma h_0^2}$ and $\mathrm{Bo}_{\mathrm{eff}} := \frac{\rho g \ell^2}{\gamma}$. At $\mathrm{Bo}_{\mathrm{eff}} = 100, \mathcal{M}_* = 30$, the full BVP yields $h(0) = 0.641100$, agreeing with the exact hydrostatic value $\sqrt{1 - 2\mathcal{M}_*/\mathrm{Bo}_{\mathrm{eff}}} = \sqrt{0.4} = 0.632456$ to $0.008645$ (capillary smoothing slightly resists thinning). At $\mathrm{Bo}_{\mathrm{eff}} = 0, 1, 10$, continuation tracks steady solutions up to $\mathcal{M}_* = 0.1$ ($h(0) = 0.7964$), $0.6$ ($0.5419$), and $4.0$ ($0.5421$), respectively.

4. **(Cassie–Baxter wetting check & minor upstream typo note in `arXiv:2505.08512`)** Using Eq. (5) of `arXiv:2505.08512` ($\cos\theta^* = f_s\cos\theta_1 + (1-f_s)$) with the reported flat-substrate angle $\theta_1 = 141.5^\circ$ (Fig. 3a) and solid-fraction sweep $f_s \in [0.08, 0.34]$ gives $\theta^* \in [30.98^\circ, 66.80^\circ]$ — consistent with the reported large-pillar contact angles ($\approx 37^\circ$–$40.6^\circ$), while the abstract's "approximately $20^\circ$" refers to the lower end below the ideal isotropic Cassie–Baxter curve (as the authors note, protruding liquid–liquid edges bias backlit fits lower). We also note three minor editorial typos in the arXiv v1 LaTeX source of `arXiv:2505.08512`: (i) Eq. (1) writes $P_c = \gamma f \cos\theta / ((1-f)(A/L))$, which evaluates to $-1390.4\text{ Pa}$ at $\theta = 141.5^\circ, R = 150\ \mu\text{m}, f = 0.2$ and requires $-\cos\theta$ (or $|\cos\theta|$) for breakthrough pressure magnitude; (ii) Sec. 2.1 writes "varying the spacing $d$" (where $L$ is spacing and $d$ is overhang thickness); and (iii) Fig. 4's caption prints "solid friction" for "solid fraction", while Sec. 3.1 cites `Ha = 0–110` versus Sec. 3.3's `Ha = 0–130`.

---

## Primary-Literature Reconciliation Table

| Source | Verified venue / ID | Direct observation opened | Key verified findings relevant to PC-2632 |
|---|---|---|---|
| DOE (Oct 2025) | `fusion-s&t-roadmap-101625.pdf` | HTTP 200 verified | Poses liquid-metal divertor operating-window challenge |
| DOE (June 2026) | `energy.gov/documents/fusion-science-and-technology-roadmap` | HTTP 200 verified (3.6 MB PDF) | Restates as open (Part II, Core Challenge B, gap B4, p. 44, per problem card) |
| Morgan et al. (2017) | *Nucl. Mater. Energy* **12**, 210–215 (`10.1016/j.nme.2017.01.017`) | Crossref metadata verified (full text paywalled; no abstract text available) | CPS steady-state high heat/particle flux reference (no unverified numbers quoted) |
| Li et al. (2022) | *Plasma Sci. Technol.* **24**, 095104 (`10.1088/2058-6272/ac6650`) | Crossref + OSTI abstracts opened | EAST flowing liquid Li limiter: ~52% lower heat flux on limiter probe vs. fast-reciprocating probe; ~42% of parallel heat flux dissipated via enhanced Li radiation in LIMIT discharge |
| de Castro et al. (2023) | *J. Fusion Energy* **42**, 45 (`10.1007/s10894-023-00373-9`) | Crossref abstract opened | OLMAT: 5–58 MW/m² H NBI (≤33 keV, 30–150 ms); 3D-printed W CPS (~30 µm pore, 37% porosity) with liquid Sn tested up to 58 ± 14 MW/m² |
| Oyarzabal et al. (2025) | *J. Fusion Energy* **44**, 3 (`10.1007/s10894-025-00474-7`) | Crossref abstract opened | OLMAT simultaneous 100 ms NBI + 2 ms laser pulses: Sn fails to shield W from laser-induced ejection/melting (worst case without plasma vapor shielding), refills craters during subsequent NBI-only pulses |
| Wang et al. (2025) | `arXiv:2505.08512` (v1) | Full LaTeX source opened | GaInSn on MIFILM up to $B = 1.61\text{ T}$ ($\mathrm{Ha} \le 130$); $\delta_{\mathrm{rel}} = 0.101 N^{-0.25} - 0.203$ (insulating MIFILM) vs. $0.0386 N - 0.0109$ (conductive flat); $N_{\mathrm{cr}} = 1$ |
| Emdee et al. (2021) | `arXiv:2103.14135` (v1) | Full LaTeX source opened | NSTX-U SOLPS-ITER Li vapor box: $10^{21}$–$10^{23}\text{ Li/s}$ (431–586 °C, 0.64 m²); target $T_e \sim 0.3\text{ eV}$ at $10^{23}\text{ Li/s}$ (1.15 g/s); upstream Li <2% with $10^{21}\text{ D}_2$/s PFR puff (vs. ~8% without); peak heat flux reduced 6× (abstract) / 8× (Sec. 3.6) / ~80% (Fig. 8 caption) |
