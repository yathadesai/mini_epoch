# Multi-Dimensional (1D / 2D / 3D) Relativistic PIC Algorithm & IC Deck Specification

This document explains the generalized algorithm implemented in [`pic_nd.f90`](pic_nd.f90), [`pic_multi_dim.html`](pic_multi_dim.html), and the Antigravity Studio, including **Initial Condition (IC) Decks with spatially varying math expressions**, **arbitrary grid/particle counts**, **tilted laser propagation angles**, and **Initial ($t=0$) vs. Live ($t$) profile diagnostics**.

---

## 1. Parameterized Initial Condition (IC) Deck

Each enabled particle species $s \in \{1..4\}$ has its own particle count $N_{p,s}$, base density $n_{0,s}$, charge $q_s$, mass $m_s$, and user-defined spatial expressions:

- **Individual Density Across Coordinates:**
  $$N_s(x, y, z) = \max\!\Big(0,\; n_0 \cdot n_{0,s} \cdot n_{x,s}(x) \cdot n_{y,s}(y) \cdot n_{z,s}(z) \cdot n_{xyz,s}(x,y,z)\Big)$$
- **Spatially Varying Velocity & Thermal Spread:**
  $$v_{dx,s}(x,y,z), \quad v_{dy,s}(x,y,z), \quad v_{dz,s}(x,y,z), \quad v_{\text{th},s}(x,y,z)$$
- **Supported Parser Primitives:** `+ - * / ^`, parentheses, variables `x, y, z, Lx, Ly, Lz, pi, e`, and functions `sin, cos, tan, exp, log, sqrt, abs, tanh, cosh, sinh, step(a), gauss(v,c,s), rect(v,a,b), min, max`.

### Rejection Sampling & Local Neutralization ($t = 0$)
1. Evaluate $N_s(\mathbf{x})$ across the $N_x \times N_y \times N_z$ grid to find the peak $N_{s,\max}$ and domain mean $\bar{N}_s$.
2. Draw candidate positions $\mathbf{x} \in [0, L_x)\times[0, L_y)\times[0, L_z)$ and accept when $u \cdot (1.05 N_{s,\max}) \le N_s(\mathbf{x})$ (`u ~ U(0,1)`).
3. Macro-particle charge/mass: $q_p = q_s \bar{N}_s V_{\text{domain}} / N_{p,s}$, $m_p = m_s \bar{N}_s V_{\text{domain}} / N_{p,s}$.
4. **Neutralization Modes:**
   - `local`: $\rho_{\text{bg}}(\mathbf{x}) = -\sum_s q_s N_s(\mathbf{x})$ at every grid cell so spatially shaped targets (slabs, ramps, hollow channels) start quasi-neutral everywhere.
   - `uniform`: $\rho_{\text{bg}} = -\sum_s q_s \bar{N}_s$.
   - `none`: explicit multi-species neutrality (e.g. $e^-$ + mobile ions).

---

## 2. Tilted Laser Propagation Basis ($\theta_L, \phi_L$)

Given incidence polar angle $\theta_L$ and 3D azimuthal angle $\phi_L$, and launch origin $\mathbf{x}_0$:
$$\hat{\mathbf{k}} = (\cos\theta_L \cos\phi_L,\; \sin\theta_L \cos\phi_L,\; \sin\phi_L)$$
$$\hat{\mathbf{e}}_1 = (-\sin\theta_L,\; \cos\theta_L,\; 0), \qquad \hat{\mathbf{e}}_2 = \hat{\mathbf{k}} \times \hat{\mathbf{e}}_1$$
For any particle/grid point $\mathbf{x}$ with $\mathbf{r} = \mathbf{x} - \mathbf{x}_0$:
- Longitudinal coordinate along beam axis: $s_\parallel = \mathbf{r} \cdot \hat{\mathbf{k}}$, shifted phase coordinate $s_{\text{shift}} = s_\parallel - c t$.
- Transverse radial squared distance from beam axis: $r_\perp^2 = |\mathbf{r}|^2 - s_\parallel^2$.
- Electric field $\mathbf{E}_L$ is oriented along $\hat{\mathbf{e}}_1$ (P / in-plane), $\hat{\mathbf{e}}_2$ (S / out-of-plane), or circular $\frac{1}{\sqrt{2}}(E_1 \hat{\mathbf{e}}_1 + E_2 \hat{\mathbf{e}}_2)$, with $\mathbf{B}_L = (\hat{\mathbf{k}} \times \mathbf{E}_L) / c$.

---

## 3. $D$-Dimensional CIC, PSATD Field Solver & Relativistic Boris Loop

1. **Deposit ($2^D$-node CIC):** Accumulate $\rho(\mathbf{x})$, $\mathbf{J}(\mathbf{x})$, $n_e(\mathbf{x})$, $n_i(\mathbf{x})$, and kinetic energy density $\varepsilon_K(\mathbf{x})$.
2. **Spectral Fields (FFT):**
   - Exact Gauss projection $\hat{\mathbf{E}}_\parallel(\mathbf{k}) = -i\mathbf{k}\hat{\rho}(\mathbf{k})/|\mathbf{k}|^2$.
   - Optional PSATD analytical rotation of $(\hat{\mathbf{E}}_\perp, \hat{\mathbf{B}})$ at $\omega = c|\mathbf{k}|$ with $\hat{\mathbf{J}}_\perp$.
3. **Relativistic Boris Push:** Interpolate $(\mathbf{E}, \mathbf{B})$, add $(\mathbf{E}_L, \mathbf{B}_L)$, rotate proper velocity $\mathbf{u} = \gamma\mathbf{v}$, and wrap $\mathbf{x} \bmod \mathbf{L}$.

---

## 4. Initial ($t=0$) vs. Live ($t$) Standalone Diagnostics

At $t = 0$ and every `dump_interval` steps throughout the run:
- **Particle Profile:** Per-species coordinate histograms ($x, y, z$) and velocity/speed distributions ($v_x, |v|$), comparing $t=0$ against live $t$.
- **Color-Coded Density Profile:** $n_e, n_i, \rho, |\mathbf{E}|, |\mathbf{B}|, \varepsilon$ maps at $t=0$ and live $t$.
- **Laser Profile:** $|\mathbf{E}_L(\mathbf{x}, 0)|$ vs. live $|\mathbf{E}_L(\mathbf{x}, t)|$ showing tilted beam trajectory and focus waist.
- **Energy vs. Density Profile:** Correlates local cell kinetic and field energy density against local plasma density $n(\mathbf{x})$.
