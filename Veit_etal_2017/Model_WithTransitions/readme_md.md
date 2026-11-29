# Three-Population Wilson–Cowan Model with Dynamic Transitions (`WCVeit2017_3pop`)

A MATLAB implementation of a three-population Wilson–Cowan firing-rate model—Excitatory (**E**), Somatostatin (**SOM**), and Parvalbumin (**PV**)—adapted from **Veit et al. (2017)** (*Nature Neuroscience*), with Ornstein–Uhlenbeck (OU) filtered input noise (adapted from **Krishnakumaran et al., 2025**) and dynamic stochastic pathway gating ($\alpha_t$).

---

## 1. Overview & Regime Modes

The model simulates firing rates ($r_E, r_{\text{SOM}}, r_{\text{PV}}$) and a composite Local Field Potential (LFP) proxy under noisy feedforward ($\text{L4}$) and lateral surround ($\text{L2/3}$) drives:

* **Isolated Sub-Circuit Regimes ($\alpha = 0$ or $\alpha = 1$):** Disables either $\text{SOM}$ ($\alpha = 0$) or $\text{PV}$ ($\alpha = 1$) synaptic weights and external drives, bypassing dynamic $\alpha_t$ gating.
* **Gated Mixed / Collective Regimes ($\alpha \in (0, 1)$, default $\alpha = 0.5$):** Keeps both $W_{E,\text{SOM}} > 0$ and $W_{E,\text{PV}} > 0$, activating time-varying logistic gating ($\alpha_t$) driven by a smoothed differential OU noise envelope (`burst_ou`).

---

## 2. Repository Files

```text
.
├── run_test_WCVeit2017_3pop.m        # Runner script setting alpha, drives, and L4 weight overrides
├── test_WCVeit2017_3pop.m            # Simulation function: OU noise, burst_ou, Heun solver, LFP proxy, plots
├── eqn_WCVeit2017_3pop.m             # Coupled 3-population ODEs with dynamic alpha_t gating
└── getGammaAndHarmonicProperties.m   # FFT spectral peak and harmonic extraction helper
```

*(Note: Ensure filenames on your MATLAB path match the internal function names without version suffixes such as `_4` or `_3`.)*

* **`run_test_WCVeit2017_3pop.m`**: Clears the workspace (`clearvars; clc`), sets `alpha = 0.5`, `iEL4 = 1.2`, `surroundSize = 2.5`, and `newWCParams` (`W_EE_L4 = 1.0`, `W_SOM_L4 = 0.0`, `W_PV_L4 = 0.0`), and calls `test_WCVeit2017_3pop`.
* **`test_WCVeit2017_3pop.m`**:
  * Loads baseline parameters via local subfunction `defaultParams_JS3pop_DualGamma(alpha)` and applies `newWCParams` overrides.
  * Zeroes `W_SOM_L4`/`W_SOM_L23` when `alpha == 0` and `W_PV_L4`/`W_PV_L23` when `alpha == 1`.
  * Generates low-pass filtered OU noise fluctuations (`nL4`, `nL23`) and the Z-scored differential envelope (`burst_ou`).
  * Integrates the 3-ODE system over $t \in [0, 2000]\text{ ms}$ ($\Delta t = 0.05\text{ ms}$) using a 2nd-order Heun predictor–corrector scheme.
  * Computes steady-state mean rates ($t \ge 1000\text{ ms}$), linearly interpolates rates onto a $1\text{ ms}$ grid (`1001:2000 ms`), builds `lfp_proxy`, queries `[20, 45)` Hz and `[45, 80)` Hz peaks via `getGammaAndHarmonicProperties`, and generates figures when `displayFlag` is true.
* **`eqn_WCVeit2017_3pop.m`**: Evaluates $\frac{d\mathbf{y}}{dt}$ with half-wave rectified noisy drives, conditional $\alpha_t$ pathway gating (`g_SOM`, `g_PV`, `tau_SOM_eff`), and threshold-linear / threshold-cubic activation functions.
* **`getGammaAndHarmonicProperties.m`**: Computes the unnormalised FFT magnitude (`abs(fft(x))` across `0:1/T:(Fs-1/T)`), searched within the specified half-open frequency bounds `[gammaRangeHz(1), gammaRangeHz(2))` to return peak frequency, amplitude, second-harmonic amplitude, and phases.

---

## 3. Model Equations & Numerical Implementation

### 3.1 Three-Population Rate Equations & Dynamic Gating (`eqn_WCVeit2017_3pop.m`)

$$\tau_E \frac{dr_E}{dt} = -r_E + G_E\big(\text{inp}_E(t)\big)$$

$$\tau_{\text{SOM,eff}}(t) \frac{dr_{\text{SOM}}}{dt} = -r_{\text{SOM}} + G_{\text{SOM}}\big(\text{inp}_{\text{SOM}}(t)\big)$$

$$\tau_{\text{PV}} \frac{dr_{\text{PV}}}{dt} = -r_{\text{PV}} + G_{\text{PV}}\big(\text{inp}_{\text{PV}}(t)\big)$$

#### Conditional Dynamic Stochastic Gating
Whenever `wcParams.W_E_SOM > 0 && wcParams.W_E_PV > 0 && numel(noise) >= 3`—which holds for every $\alpha \in (0, 1)$ when baseline weights are unzeroed, since $k_{\text{SOM}} = \min(1, 2\alpha) > 0$ and $k_{\text{PV}} = \min(1, 2(1-\alpha)) > 0$—the model applies logistic gating ($\beta_{\text{burst}} = 17.5$):

$$\alpha_t(t) = \frac{1}{1 + \exp\big(-\beta_{\text{burst}} \cdot \text{burst\_ou}(t)\big)}$$

$$g_{\text{SOM}}(t) = \alpha_t(t), \qquad g_{\text{PV}}(t) = 1.0 - \alpha_t(t), \qquad \tau_{\text{SOM,eff}}(t) = \tau_{\text{SOM}}\,g_{\text{SOM}}(t) + \tau_E\,g_{\text{PV}}(t)$$

Otherwise (e.g., when $\alpha = 0$ or $\alpha = 1$), the `else` branch sets $g_{\text{SOM}} = 1.0$, $g_{\text{PV}} = 1.0$, and $\tau_{\text{SOM,eff}} = \tau_{\text{SOM}}$, ignoring `noise(3)`.

#### Net Inputs & Activation Functions

$$\text{inp}_E = W_{EE}\,r_E - \big(g_{\text{SOM}}\,W_{E,\text{SOM}}\big)r_{\text{SOM}} - \big(g_{\text{PV}}\,W_{E,\text{PV}}\big)r_{\text{PV}} + W_{EE,\text{L4}}\,i_{E,\text{L4}}(t) + W_{EE,\text{L23}}\,i_{E,\text{L23}}(t)$$

$$\text{inp}_{\text{SOM}} = \big(g_{\text{SOM}}\,W_{\text{SOM},E}\big)r_E - W_{\text{SOM},\text{SOM}}\,r_{\text{SOM}} - W_{\text{SOM},\text{PV}}\,r_{\text{PV}} + \big(g_{\text{SOM}}\,W_{\text{SOM},\text{L4}}\big)i_{E,\text{L4}}(t) + \big(g_{\text{SOM}}\,W_{\text{SOM},\text{L23}}\big)i_{E,\text{L23}}(t)$$

$$\text{inp}_{\text{PV}} = \big(g_{\text{PV}}\,W_{\text{PV},E}\big)r_E - \big(g_{\text{SOM}}\,W_{\text{PV},\text{SOM}}\big)r_{\text{SOM}} - W_{\text{PV},\text{PV}}\,r_{\text{PV}} + \big(g_{\text{PV}}\,W_{\text{PV},\text{L4}}\big)i_{E,\text{L4}}(t) + \big(g_{\text{PV}}\,W_{\text{PV},\text{L23}}\big)i_{E,\text{L23}}(t)$$

where $i_{E,\text{L4}}(t) = \max(0, e_{\text{L4}} + n_{\text{L4}}(t))$ and $i_{E,\text{L23}}(t) = \max(0, e_{\text{L23}} + n_{\text{L23}}(t))$. Activation functions are threshold-linear for $E$ and $\text{SOM}$ ($G_P(x) = \min(1, \max(0, m_P(x - \theta_P)))$) and threshold-cubic for $\text{PV}$ ($G_{\text{PV}}(x) = \min(1, m_{\text{PV}}(x - \theta_{\text{PV}})^3)$ for $x \ge \theta_{\text{PV}}$, else $0$).

### 3.2 Drives, OU Noise & `burst_ou` (`test_WCVeit2017_3pop.m`)

* **Mean Drives:** $e_{\text{L4}} = \text{iEL4}$ (default `1.2`), and for `surroundSize` $S$:
  $$e_{\text{L23}} = \begin{cases} 1.4 + 0.2\,(S - 1), & S \ge 1 \\ 0, & S < 1 \end{cases}$$
* **OU Low-Pass Filter:** Seeded Gaussian white noise ($\xi_k \sim \mathcal{N}(0, 1)$, `rng(1)`) is filtered via forward Euler ($\Delta t_{\text{sec}} = 5 \times 10^{-5}\text{ s}$, $\Delta t = 0.05\text{ ms}$) with $\theta_{\text{L4}} = 16\text{ Hz}$ ($\tau_{\text{L4}} = \frac{1}{2\pi \cdot 16}\text{ s}$), $\theta_{\text{L23}} = 1\text{ Hz}$ ($\tau_{\text{L23}} = \frac{1}{2\pi \cdot 1}\text{ s}$), and $\sigma_{\text{mult,L4}} = \sigma_{\text{mult,L23}} = 1$:
  $$i_P(k+1) = i_P(k) + \frac{-i_P(k) + e_P + \sigma_{\text{mult},P}\,e_P\,\xi_k}{\tau_P}\,\Delta t_{\text{sec}}, \qquad n_P(k) = i_P(k) - e_P$$
* **Differential Envelope (`burst_ou`):** Computed from `raw_diff = nL23 - nL4` by subtracting a $400\text{ ms}$ moving average (`hp_diff`), applying cascaded $150\text{ ms}$ and $110\text{ ms}$ moving averages, and Z-scoring over $t \ge 1000\text{ ms}$.

### 3.3 Default Parameters (`defaultParams_JS3pop_DualGamma`)

With $k_{\text{SOM}} = \min(1, 2\alpha)$ and $k_{\text{PV}} = \min(1, 2(1 - \alpha))$ (default $\alpha = 0.5$ when empty):

| Parameter | Code Field | Default Value |
| :--- | :--- | :--- |
| $W_{EE}$ | `W_EE` | `16.0` |
| $W_{E,\text{PV}},\; W_{\text{PV},E},\; W_{\text{PV},\text{PV}}$ | `W_E_PV`, `W_PV_E`, `W_PV_PV` | `35.0 * k_PV`, `20.0 * k_PV`, `1.0 * k_PV` |
| $W_{E,\text{SOM}},\; W_{\text{SOM},E},\; W_{\text{SOM},\text{SOM}}$ | `W_E_SOM`, `W_SOM_E`, `W_SOM_SOM` | `35.0 * k_SOM`, `3.5 * k_SOM`, `0.025 * k_SOM` |
| $W_{\text{SOM},\text{PV}},\; W_{\text{PV},\text{SOM}}$ | `W_SOM_PV`, `W_PV_SOM` | `0.0`, `1.0 * (k_SOM * k_PV)` |
| $W_{EE,\text{L4}},\; W_{\text{SOM},\text{L4}},\; W_{\text{PV},\text{L4}}$ | `W_EE_L4`, `W_SOM_L4`, `W_PV_L4` | `0.0` (overridden in `run_test`) |
| $W_{EE,\text{L23}},\; W_{\text{SOM},\text{L23}},\; W_{\text{PV},\text{L23}}$ | `W_EE_L23`, `W_SOM_L23`, `W_PV_L23` | `0.0`, `1.0 * k_SOM`, `0.4 * k_PV` |
| $\tau_E,\; \tau_{\text{PV}},\; \tau_{\text{SOM}}$ | `tau_E`, `tau_PV`, `tau_SOM` | `4.0 ms`, `6.8 ms`, `15.0 ms` |
| $\theta_E,\; m_E$ | `theta_E`, `m_E` | `-11.0`, `0.25` |
| $\theta_{\text{SOM}},\; m_{\text{SOM}}$ | `theta_SOM`, `m_SOM` | `3.2`, `1.0` |
| $\theta_{\text{PV}},\; m_{\text{PV}}$ | `theta_PV`, `m_PV` | `10.5`, `0.008` |

### 3.4 Numerical Solver & LFP Proxy

* **Integration:** Fixed-step 2nd-order Heun method from $\mathbf{y}(0) = [0.1,\; 0.1,\; 0.1]^\top$ over $0 \le t \le 2000\text{ ms}$ ($N = 40{,}001$, $\Delta t = 0.05\text{ ms}$).
* **Composite LFP Proxy:** Interpolated onto `tMS = 1001:2000` ($F_s = 1000\text{ Hz}$), weighted by excitatory-target couplings, and mean-subtracted:
  $$\text{LFP}_{\text{proxy}}(t) = W_{EE}\,r_E(t) + W_{E,\text{PV}}\,r_{\text{PV}}(t) + W_{E,\text{SOM}}\,r_{\text{SOM}}(t), \qquad x(t) = \text{LFP}_{\text{proxy}}(t) - \langle \text{LFP}_{\text{proxy}}(t) \rangle$$

---

## 4. How to Run

### Prerequisites
* Base **MATLAB** (no external toolboxes required) with all four `.m` files on the MATLAB path.

### Execution Examples
```matlab
% Default runner (alpha = 0.5, iEL4 = 1.2, surroundSize = 2.5)
run_test_WCVeit2017_3pop

% Direct call for any regime:
% alpha = 0 (PV-only), alpha = 1 (SOM-only), alpha in (0, 1) (gated dual-pathway regime)
newWCParams.W_EE_L4  = 1.0;
newWCParams.W_SOM_L4 = 0.0;
newWCParams.W_PV_L4  = 0.0;

[rE, rSOM, rPV, slowPeakF, slowPeakA, fastPeakF, fastPeakA, t, y] = ...
    test_WCVeit2017_3pop(1.2, 2.5, 1, newWCParams, 0.5);
```

---

## 5. Outputs & Figures

### Returned Variables
* `rE`, `rSOM`, `rPV`: Mean firing rates over $t \ge 1000\text{ ms}$.
* `slowPeakF`, `slowPeakA`: Peak frequency ($\text{Hz}$) and unnormalised FFT magnitude in $[20, 45)\text{ Hz}$.
* `fastPeakF`, `fastPeakA`: Peak frequency ($\text{Hz}$) and unnormalised FFT magnitude in $[45, 80)\text{ Hz}$.
* `t`, `y`: `[40001 x 1]` time vector ($\text{ms}$) and `[40001 x 3]` firing-rate array (`[rE, rSOM, rPV]`).

### Generated Figures (when `displayFlag` is truthy)
1. **Figure 1:**
   * **Top Subplot:** $r_E$ (red), $r_{\text{SOM}}$ (amber), and $r_{\text{PV}}$ (green) over $t \in [1500, 2000]\text{ ms}$.
   * **Bottom Subplot:** $\log_{10}(\vert\text{FFT}(x)\vert^2 + \epsilon)$ over $[10, 100]\text{ Hz}$.
2. **Figure 2 ($\alpha_t$ vs. Time):**
   * Computes and plots $\alpha_t(t) = \big(1 + \exp(-\beta_{\text{burst}} \cdot \text{burst\_ou}(t))\big)^{-1}$ over $t \in [1500, 2000]\text{ ms}$ unconditionally whenever `displayFlag` is enabled. Note that this gate trajectory is only applied inside `eqn_WCVeit2017_3pop` when both $W_{E,\text{SOM}} > 0$ and $W_{E,\text{PV}} > 0$ (i.e., $\alpha \in (0, 1)$); for $\alpha = 0$ or $\alpha = 1$, the ODE fixes $g_{\text{SOM}} = g_{\text{PV}} = 1.0$.
   * *(Note: Line color in Figure 1 Subplot 2 and Figure 2 is set to `'w'` in `test_WCVeit2017_3pop_4.m`; change `'w'` to `'k'` or `'b'` if viewing on a white background.)*

---

## 6. References

* Veit, J., Hakim, R., Jadi, M. P., Sejnowski, T. J., & Adesnik, H. (2017). Cortical gamma band synchronization through somatostatin interneurons. *Nature Neuroscience*, 20(7), 951–959.
* Krishnakumaran, R., et al. (2025). Modeling stimulus-induced gamma dynamics with Ornstein–Uhlenbeck stochastic inputs in Wilson–Cowan networks.