# Three-Population Wilson–Cowan Model (`WCVeit2017_3pop`)

A MATLAB implementation of a three-population Wilson–Cowan firing-rate model—comprising Excitatory pyramidal cells (**E**), Somatostatin-expressing interneurons (**SOM**), and Parvalbumin-expressing interneurons (**PV**)—adapted from **Veit et al. (2017)** (*Nature Neuroscience*) with Ornstein–Uhlenbeck (OU) stochastic input fluctuations (adapted from **Krishnakumaran et al., 2025**) and a static $\alpha$-based pathway switch.

---

## 1. Project Overview & Purpose

This codebase simulates cortical microcircuit firing-rate dynamics and composite Local Field Potential (LFP) power spectra under noisy feedforward ($\text{L4}$) and lateral surround ($\text{L2/3}$) inputs. Specifically, it enables testing:
1. **Isolated Sub-Circuit Regimes ($\alpha = 0$ or $\alpha = 1$):** Disabling either the $\text{SOM}$ or $\text{PV}$ interneuron pathway to examine isolated $\text{E–PV}$ or $\text{E–SOM}$ circuit dynamics.
2. **Continuous Collective Regime ($\alpha = 0.5$ or `[]`):** Running all three populations simultaneously with static synaptic coupling throughout the simulation window (without dynamic $\alpha_t$ switching).

---

## 2. Repository Structure & Module Responsibilities

```text
.
├── run_test_WCVeit2017_3pop.m        # Top-level runner script configuring regime (alpha), drives, and overrides
├── test_WCVeit2017_3pop.m            # Main simulation function: OU noise, Heun solver, LFP proxy, spectral peaks, plotting
├── eqn_WCVeit2017_3pop.m             # Coupled 3-population rate ODEs and threshold-linear / threshold-cubic gain functions
└── getGammaAndHarmonicProperties.m   # Spectral peak & harmonic analysis helper (must be on MATLAB path)
```

### File Descriptions
* **`run_test_WCVeit2017_3pop.m`**: Clears the workspace (`clearvars; clc`), sets the regime switch (`alpha = 0.5`), stimulus parameters (`iEL4 = 1.1`, `surroundSize = 2.5`), and feedforward $\text{L4}$ weight overrides (`W_EE_L4 = 0.9`, `W_SOM_L4 = 0.0`, `W_PV_L4 = 0.6`), and invokes `test_WCVeit2017_3pop`.
* **`test_WCVeit2017_3pop.m`**:
  * Loads default parameters via its local subfunction `defaultParams_JS3pop_DualGamma(alpha)` and applies any field overrides from `newWCParams`.
  * Enforces zeroed external inputs for the silenced interneuron population when `alpha == 0` or `alpha == 1`.
  * Generates low-pass filtered OU noise fluctuations (`nL4`, `nL23`) and computes the normalized differential envelope (`burst_ou`).
  * Integrates the 3-ODE system over $t \in [0, 2000]\text{ ms}$ ($\Delta t = 0.05\text{ ms}$) using a fixed-step 2nd-order Heun (predictor–corrector) scheme.
  * Computes steady-state mean rates ($t \ge 1000\text{ ms}$), interpolates trajectories to a $1\text{ ms}$ grid (`1001:2000 ms`), constructs a composite `lfp_proxy`, extracts slow ($[20, 45)\text{ Hz}$) and fast ($[45, 80)\text{ Hz}$) gamma peaks via `getGammaAndHarmonicProperties`, and optionally plots firing rates and the LFP Power Spectral Density (PSD).
* **`eqn_WCVeit2017_3pop.m`**: Evaluates $\frac{d\mathbf{y}}{dt} = [\frac{dr_E}{dt},\; \frac{dr_{\text{SOM}}}{dt},\; \frac{dr_{\text{PV}}}{dt}]^\top$ using half-wave rectified noisy drives and population-specific transfer functions (`threshLinear` for $E$ and $\text{SOM}$; `threshCubic` for $\text{PV}$).
* **`getGammaAndHarmonicProperties.m`**: Computes the unnormalised FFT magnitude (`abs(fft(x))` over `0:1/T:(Fs-1/T)` at $F_s = 1000\text{ Hz}$, $T = 1.0\text{ s}$), searched within the specified half-open frequency bounds `[gammaRangeHz(1), gammaRangeHz(2))` to identify peak gamma frequency, amplitude, second-harmonic amplitude, and phases.

---

## 3. Mathematical Formulation & Numerical Methods

### 3.1 Three-Population Wilson–Cowan Rate Equations (`eqn_WCVeit2017_3pop.m`)
The state vector $\mathbf{y}(t) = [r_E(t),\; r_{\text{SOM}}(t),\; r_{\text{PV}}(t)]^\top$ evolves according to:

$$\tau_E \frac{dr_E}{dt} = -r_E + G_E\big(\text{inp}_E(t)\big)$$

$$\tau_{\text{SOM}} \frac{dr_{\text{SOM}}}{dt} = -r_{\text{SOM}} + G_{\text{SOM}}\big(\text{inp}_{\text{SOM}}(t)\big)$$

$$\tau_{\text{PV}} \frac{dr_{\text{PV}}}{dt} = -r_{\text{PV}} + G_{\text{PV}}\big(\text{inp}_{\text{PV}}(t)\big)$$

where the net synaptic and external inputs to each population are:

$$\text{inp}_E = W_{EE}\,r_E - W_{E,\text{SOM}}\,r_{\text{SOM}} - W_{E,\text{PV}}\,r_{\text{PV}} + W_{EE,\text{L4}}\,i_{E,\text{L4}}(t) + W_{EE,\text{L23}}\,i_{E,\text{L23}}(t)$$

$$\text{inp}_{\text{SOM}} = W_{\text{SOM},E}\,r_E - W_{\text{SOM},\text{SOM}}\,r_{\text{SOM}} - W_{\text{SOM},\text{PV}}\,r_{\text{PV}} + W_{\text{SOM},\text{L4}}\,i_{E,\text{L4}}(t) + W_{\text{SOM},\text{L23}}\,i_{E,\text{L23}}(t)$$

$$\text{inp}_{\text{PV}} = W_{\text{PV},E}\,r_E - W_{\text{PV},\text{SOM}}\,r_{\text{SOM}} - W_{\text{PV},\text{PV}}\,r_{\text{PV}} + W_{\text{PV},\text{L4}}\,i_{E,\text{L4}}(t) + W_{\text{PV},\text{L23}}\,i_{E,\text{L23}}(t)$$

The activation functions are threshold-linear for $E$ and $\text{SOM}$, and threshold-cubic for $\text{PV}$:

$$G_P(x) = \begin{cases} 0, & x < \theta_P \\ m_P(x - \theta_P), & \theta_P \le x < \theta_P + \frac{1}{m_P} \quad (P \in \{E, \text{SOM}\}) \\ 1, & x \ge \theta_P + \frac{1}{m_P} \end{cases}$$

$$G_{\text{PV}}(x) = \begin{cases} 0, & x < \theta_{\text{PV}} \\ \min\big(1,\; m_{\text{PV}}(x - \theta_{\text{PV}})^3\big), & x \ge \theta_{\text{PV}} \end{cases}$$

*(Note: `noise(3)` (`burst_ou`) is passed into `eqn_WCVeit2017_3pop` as part of the input vector for interface compatibility, but is not coupled into the ODE right-hand side in this static-regime version.)*

### 3.2 External Drives & Ornstein–Uhlenbeck (OU) Noise (`test_WCVeit2017_3pop.m`)
* **Mean Drives:** Feedforward drive $e_{\text{L4}} = \text{iEL4}$ (default `1.2` in function signature; `1.1` in `run_test_WCVeit2017_3pop.m`), and horizontal surround drive $e_{\text{L23}}$ scales linearly with `surroundSize` ($S$):
  $$e_{\text{L23}} = \begin{cases} 1.4 + 0.2\,(S - 1), & S \ge 1 \\ 0, & S < 1 \end{cases}$$
* **OU Low-Pass Filter:** Independent Gaussian white noise processes ($\xi_k \sim \mathcal{N}(0, 1)$, seeded via `rng(1)`) are passed through first-order low-pass filters with cutoff frequencies $\theta_{\text{L4}} = 16\text{ Hz}$ ($\tau_{\text{L4}} = \frac{1}{2\pi \cdot 16}\text{ s}$) and $\theta_{\text{L23}} = 1.5\text{ Hz}$ ($\tau_{\text{L23}} = \frac{1}{2\pi \cdot 1.5}\text{ s}$), integrated via forward Euler with $\Delta t_{\text{sec}} = 5 \times 10^{-5}\text{ s}$ ($\Delta t = 0.05\text{ ms}$):
  $$i_P(k+1) = i_P(k) + \frac{-i_P(k) + e_P + \sigma_{\text{mult},P}\,e_P\,\xi_k}{\tau_P}\,\Delta t_{\text{sec}}, \qquad P \in \{\text{L4}, \text{L23}\}$$
  with $\sigma_{\text{mult,L4}} = 3.5$ and $\sigma_{\text{mult,L23}} = 7.0$.
* **Rectified Drive:** Zero-mean fluctuations $n_P(k) = i_P(k) - e_P$ are added to the mean drives and half-wave rectified inside `eqn_WCVeit2017_3pop.m`:
  $$i_{E,\text{L4}}(t) = \max\big(0,\; e_{\text{L4}} + n_{\text{L4}}(t)\big), \qquad i_{E,\text{L23}}(t) = \max\big(0,\; e_{\text{L23}} + n_{\text{L23}}(t)\big)$$

### 3.3 Static $\alpha$ Regime Switch (`defaultParams_JS3pop_DualGamma`)
Pathway scaling factors are computed from $\alpha \in [0, 1]$ (default `0.5` when empty) via $k_{\text{SOM}} = \min(1, 2\alpha)$ and $k_{\text{PV}} = \min(1, 2(1 - \alpha))$:

| Regime | `alpha` | $k_{\text{SOM}}$ | $k_{\text{PV}}$ | Circuit Behavior |
| :--- | :---: | :---: | :---: | :--- |
| **PV-Only** | `0` | `0` | `1` | $\text{SOM}$ weights and $\text{L4/L23}$ drives are zeroed; isolates $\text{E–PV}$ loop. |
| **SOM-Only** | `1` | `1` | `0` | $\text{PV}$ weights and $\text{L4/L23}$ drives are zeroed; isolates $\text{E–SOM}$ loop. |
| **Collective** | `0.5` or `[]` | `1` | `1` | Both $\text{SOM}$ and $\text{PV}$ loops plus cross-inhibition ($W_{\text{PV},\text{SOM}}$) remain continuously active. |

#### Default Model Parameters (`defaultParams_JS3pop_DualGamma`)
| Parameter | Code Field | Default Value | Description |
| :--- | :--- | :--- | :--- |
| $W_{EE}$ | `wcParams.W_EE` | `16.0` | Recurrent $E \to E$ excitation |
| $W_{E,\text{PV}}$ | `wcParams.W_E_PV` | `20.0 * k_PV` | $\text{PV} \to E$ inhibition |
| $W_{\text{PV},E}$ | `wcParams.W_PV_E` | `20.0 * k_PV` | $E \to \text{PV}$ excitation |
| $W_{\text{PV},\text{PV}}$ | `wcParams.W_PV_PV` | `1.0 * k_PV` | Recurrent $\text{PV} \to \text{PV}$ inhibition |
| $W_{E,\text{SOM}}$ | `wcParams.W_E_SOM` | `22.0 * k_SOM` | $\text{SOM} \to E$ inhibition |
| $W_{\text{SOM},E}$ | `wcParams.W_SOM_E` | `1.6 * k_SOM` | $E \to \text{SOM}$ excitation |
| $W_{\text{SOM},\text{SOM}}$ | `wcParams.W_SOM_SOM` | `0.025 * k_SOM` | Recurrent $\text{SOM} \to \text{SOM}$ inhibition |
| $W_{\text{SOM},\text{PV}}$ | `wcParams.W_SOM_PV` | `0.0` | $\text{PV} \to \text{SOM}$ cross-inhibition |
| $W_{\text{PV},\text{SOM}}$ | `wcParams.W_PV_SOM` | `1.0 * (k_SOM * k_PV)` | $\text{SOM} \to \text{PV}$ cross-inhibition |
| $W_{EE,\text{L4}}, W_{\text{SOM},\text{L4}}, W_{\text{PV},\text{L4}}$ | `W_*_L4` | `0.0` (overridden in `run_test`) | Feedforward $\text{L4}$ input weights |
| $W_{EE,\text{L23}}, W_{\text{SOM},\text{L23}}, W_{\text{PV},\text{L23}}$ | `W_*_L23` | `0.0`, `1.0 * k_SOM`, `0.4 * k_PV` | Horizontal $\text{L2/3}$ input weights |
| $\tau_E, \tau_{\text{PV}}, \tau_{\text{SOM}}$ | `tau_E`, `tau_PV`, `tau_SOM` | `4.2 ms`, `3.6 ms`, `22.0 ms` | Population rate time constants |
| $\theta_E, m_E$ | `theta_E`, `m_E` | `-1.8`, `0.25` | Threshold-linear parameters for $E$ |
| $\theta_{\text{SOM}}, m_{\text{SOM}}$ | `theta_SOM`, `m_SOM` | `2.0`, `0.60` | Threshold-linear parameters for $\text{SOM}$ |
| $\theta_{\text{PV}}, m_{\text{PV}}$ | `theta_PV`, `m_PV` | `11.0`, `0.005` | Threshold-cubic parameters for $\text{PV}$ |

### 3.4 Numerical Integration & Composite LFP Proxy
* **Heun Predictor–Corrector Solver:** Integrates $\mathbf{y}$ from $\mathbf{y}(0) = [0.1,\; 0.1,\; 0.1]^\top$ over $0 \le t \le 2000\text{ ms}$ ($N = 40{,}001$ points, $\Delta t = 0.05\text{ ms}$):
  $$\mathbf{f}_1 = \mathbf{F}(\mathbf{y}_k, \mathbf{n}_k), \quad \mathbf{f}_2 = \mathbf{F}(\mathbf{y}_k + \Delta t\,\mathbf{f}_1, \mathbf{n}_{k+1}), \quad \mathbf{y}_{k+1} = \mathbf{y}_k + \frac{\Delta t}{2}(\mathbf{f}_1 + \mathbf{f}_2)$$
* **LFP Proxy:** Steady-state rates over `tMS = 1001:2000` ($1\text{ ms}$ resolution, $F_s = 1000\text{ Hz}$) are combined via:
  $$\text{LFP}_{\text{proxy}}(t) = W_{EE}\,r_E(t) + W_{E,\text{PV}}\,r_{\text{PV}}(t) + W_{E,\text{SOM}}\,r_{\text{SOM}}(t)$$
  and detrended via $x(t) = \text{LFP}_{\text{proxy}}(t) - \langle \text{LFP}_{\text{proxy}}(t) \rangle$ before spectral peak extraction.

---

## 4. Prerequisites & Execution Guide

### Prerequisites
* **MATLAB** (base installation; no specialized toolboxes required).
* Ensure all four `.m` files (`run_test_WCVeit2017_3pop.m`, `test_WCVeit2017_3pop.m`, `eqn_WCVeit2017_3pop.m`, and `getGammaAndHarmonicProperties.m`) are in the current working directory or added to the MATLAB path.
* Random number generation is seeded with `rng(1)` inside `test_WCVeit2017_3pop.m` for deterministic reproducibility across runs.

### Running the Default Script
```matlab
run_test_WCVeit2017_3pop
```

### Calling `test_WCVeit2017_3pop` Directly
```matlab
newWCParams.W_EE_L4  = 0.9;
newWCParams.W_SOM_L4 = 0.0;
newWCParams.W_PV_L4  = 0.6;

% alpha: 0 (PV-only), 1 (SOM-only), 0.5 or [] (Collective)
[rE, rSOM, rPV, slowPeakF, slowPeakA, fastPeakF, fastPeakA, t, y] = ...
    test_WCVeit2017_3pop(1.1, 2.5, 1, newWCParams, 0.5);
```

### Running Batch Parameter Sweeps
Set `displayFlag = 0` to suppress figure creation during loops:
```matlab
alphas = [0.0, 0.5, 1.0];
for idx = 1:numel(alphas)
    [rE, rSOM, rPV, sF, sA, fF, fA] = ...
        test_WCVeit2017_3pop(1.1, 2.5, 0, newWCParams, alphas(idx));
    fprintf('alpha = %.1f | Slow: %.1f Hz (%.2f) | Fast: %.1f Hz (%.2f)\n', ...
        alphas(idx), sF, sA, fF, fA);
end
```

---

## 5. Outputs & Visualization

### Function Return Values
* `rE`, `rSOM`, `rPV`: Scalar steady-state mean firing rates averaged over $t \ge 1000\text{ ms}$.
* `slowPeakF`, `slowPeakA`: Peak frequency ($\text{Hz}$) and unnormalised FFT magnitude in $[20, 45)\text{ Hz}$.
* `fastPeakF`, `fastPeakA`: Peak frequency ($\text{Hz}$) and unnormalised FFT magnitude in $[45, 80)\text{ Hz}$.
* `t`: `[40001 x 1]` time vector in milliseconds (`0:0.05:2000`).
* `y`: `[40001 x 3]` firing-rate trajectory matrix (`[rE, rSOM, rPV]`).

### Generated Figure (`displayFlag = 1`)
1. **Top Panel (Population Firing Rates):** Plots $r_E$ (red), $r_{\text{SOM}}$ (amber), and $r_{\text{PV}}$ (green) over the steady-state window $t \in [1500, 2000]\text{ ms}$.
2. **Bottom Panel (PSD of LFP Proxy):** Plots $\log_{10}(|\text{FFT}(x)|^2 + \epsilon)$ over $[10, 100]\text{ Hz}$ at $1\text{ Hz}$ frequency resolution. *(Note: In `test_WCVeit2017_3pop.m`, the PSD curve call `plot(freqVals, log10(abs(fftE).^2 + eps), 'w', 'LineWidth', 1.2)` uses line color `'w'`; change `'w'` to `'k'` if viewing on a white figure background.)*

---

## 6. Architectural Scope & References

* **Static Collective Regime (`eqn_WCVeit2017_3pop.m`):** Unlike the dynamic-transitions variant, `eqn_WCVeit2017_3pop.m` does not read `noise(3)` (`burst_ou`). When $\alpha \in (0, 1)$, all three populations remain continuously coupled through static synaptic weights across the entire simulation window.
* **References:**
  * Veit, J., Hakim, R., Jadi, M. P., Sejnowski, T. J., & Adesnik, H. (2017). Cortical gamma band synchronization through somatostatin interneurons. *Nature Neuroscience*, 20(7), 951–959.
  * Krishnakumaran, R., et al. (2025). Modeling stimulus-induced gamma dynamics with Ornstein–Uhlenbeck stochastic inputs in Wilson–Cowan networks.