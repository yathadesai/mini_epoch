# Multi-Dimensional (1D / 2D / 3D) Relativistic PIC Algorithm

This document describes the generalized algorithm implemented in [`pic_nd.f90`](pic_nd.f90) and [`pic_multi_dim.html`](pic_multi_dim.html), extending the 1D electrostatic model into 1D, 2D, and 3D space with **3V** (three-component) relativistic velocities, electromagnetic waves, multi-species plasmas, laser drivers, and energy-vs-density diagnostics.

---

## 1. Unified 1D / 2D / 3D Grid & Particle Representation

- **Spatial Coordinates ($\mathbf{x} \in \mathbb{R}^D$)**:
  - Periodic box of size $L_x \times L_y \times L_z$ discretized into $N_x \times N_y \times N_z$ cells (inactive axes use $N = 1, L = 1$).
  - Cell volume: $V_{\text{cell}} = \Delta x \Delta y \Delta z$.
- **3V Relativistic Proper Velocity ($\mathbf{u} = \gamma \mathbf{v}$)**:
  - Even in 1D or 2D space, every pseudoparticle tracks all three velocity components $(u_x, u_y, u_z)$ so $\mathbf{v} \times \mathbf{B}$ Lorentz forces and transverse laser polarizations ($E_y, B_z$) behave identically across 1D, 2D, and 3D.
  - Relativistic Lorentz factor: $\gamma = \sqrt{1 + |\mathbf{u}|^2 / c^2}$, velocity $\mathbf{v} = \mathbf{u} / \gamma$.
- **Macro-particle Weighting**:
  - For species $s$ with charge $q_s$, mass $m_s$, density fraction $f_s$, and base plasma density $n_0$:
    $$q_p = q_s f_s n_0 \frac{V_{\text{domain}}}{N_{p,s}}, \qquad m_p = m_s f_s n_0 \frac{V_{\text{domain}}}{N_{p,s}}$$

---

## 2. $D$-Dimensional Cloud-In-Cell (CIC) Weighting

For a particle at $\mathbf{x}_p$, normalized coordinates $g_a = x_{p,a} / \Delta x_a$ give bracketing periodic node indices $(i_{a,0}, i_{a,1})$ and linear weights $(1 - f_a, f_a)$ along each active axis $a \in \{1 \dots D\}$.
A particle deposits charge $q_p$, current $q_p \mathbf{v}_p$, species densities $n_e, n_i$, and local kinetic energy density $\varepsilon_K$ onto its $2^D$ surrounding nodes with weight:
$$W_{abc} = \frac{w_x(a)\,w_y(b)\,w_z(c)}{V_{\text{cell}}}$$

---

## 3. Spectral Field Solvers (Poisson ES & PSATD EM)

Using a separable $D$-dimensional radix-2 FFT, sources $\rho(\mathbf{x})$ and $\mathbf{J}(\mathbf{x})$ are transformed to $\hat{\rho}(\mathbf{k})$ and $\hat{\mathbf{J}}(\mathbf{k})$:

1. **Exact Longitudinal Field (Gauss's Law — Always Enforced)**:
   $$\hat{\mathbf{E}}_\parallel(\mathbf{k}) = -\frac{i \mathbf{k}}{|\mathbf{k}|^2} \hat{\rho}(\mathbf{k}) \quad (\mathbf{k} \neq \mathbf{0})$$
   In **Electrostatic mode**, $\hat{\mathbf{E}} = \hat{\mathbf{E}}_\parallel$ and $\hat{\mathbf{B}} = \mathbf{0}$.

2. **Electromagnetic Mode (PSATD — Pseudo-Spectral Analytical Time-Domain)**:
   Extract the divergence-free transverse current $\hat{\mathbf{J}}_\perp = \hat{\mathbf{J}} - \frac{\mathbf{k}(\mathbf{k}\cdot\hat{\mathbf{J}})}{|\mathbf{k}|^2}$ and advance $(\hat{\mathbf{E}}_\perp, \hat{\mathbf{B}})$ analytically over $\Delta t$ with $\omega = c|\mathbf{k}|$, $C = \cos(\omega\Delta t)$, $S = \sin(\omega\Delta t)$:
   $$\hat{\mathbf{E}}_\perp^{n+1} = C\,\hat{\mathbf{E}}_\perp^n + i c S (\hat{\mathbf{k}} \times \hat{\mathbf{B}}^n) - \frac{S}{\omega} \hat{\mathbf{J}}_\perp$$
   $$\hat{\mathbf{B}}^{n+1} = C\,\hat{\mathbf{B}}^n - \frac{i S}{c} (\hat{\mathbf{k}} \times \hat{\mathbf{E}}_\perp^n) + \frac{1 - C}{\omega^2} (i \mathbf{k} \times \hat{\mathbf{J}}_\perp)$$
   Because the rotation is exact in $\mathbf{k}$-space, PSATD has **no vacuum light-wave Courant limit** and maintains $\nabla\cdot\mathbf{E} = \rho$ and $\nabla\cdot\mathbf{B} = 0$ simultaneously.

3. **Inverse FFT**: Transform $\hat{\mathbf{E}}_\parallel + \hat{\mathbf{E}}_\perp$ and $\hat{\mathbf{B}}$ back to grid space $(\mathbf{E}(\mathbf{x}), \mathbf{B}(\mathbf{x}))$.

---

## 4. Analytic Laser Drive & Relativistic Boris Pusher

At each particle's position $\mathbf{x}_p$, gather grid fields $(\mathbf{E}_{\text{grid}}, \mathbf{B}_{\text{grid}})$ via the same $2^D$-node CIC weights, then superimpose any active laser field $(\mathbf{E}_L, \mathbf{B}_L)$ (Gaussian CW, ultrashort pulse, chirped pulse, standing beat-wave, or focused transverse beam).

Advance proper velocity $\mathbf{u}_p$ using the energy-preserving **Boris rotation**:
1. Half electric impulse: $\mathbf{u}^- = \mathbf{u}^n + \frac{q_p \Delta t}{2 m_p} \mathbf{E}_{\text{tot}}$
2. Magnetic rotation ($\gamma^- = \sqrt{1 + |\mathbf{u}^-|^2 / c^2}$):
   $$\mathbf{t} = \frac{q_p \Delta t}{2 m_p \gamma^-} \mathbf{B}_{\text{tot}}, \qquad \mathbf{s} = \frac{2\mathbf{t}}{1 + |\mathbf{t}|^2}$$
   $$\mathbf{u}' = \mathbf{u}^- + \mathbf{u}^- \times \mathbf{t}, \qquad \mathbf{u}^+ = \mathbf{u}^- + \mathbf{u}' \times \mathbf{s}$$
3. Second half electric impulse: $\mathbf{u}^{n+1} = \mathbf{u}^+ + \frac{q_p \Delta t}{2 m_p} \mathbf{E}_{\text{tot}}$
4. Periodic position advance: $\mathbf{x}_p^{n+1} = (\mathbf{x}_p^n + \Delta t \, \mathbf{u}^{n+1} / \gamma^{n+1}) \bmod \mathbf{L}$.

---

## 5. Output Dumps & Energy vs. Density Diagnostics

Every `dump_interval` timesteps:
- **Global Energy**: Electron KE, Ion KE, Electric Energy $\frac{1}{2}\int |\mathbf{E}|^2\,dV$, and Magnetic Energy $\frac{c^2}{2}\int |\mathbf{B}|^2\,dV$.
- **Color-Coded Spatial Density**: $n_e(\mathbf{x})$, $n_i(\mathbf{x})$, $\rho(\mathbf{x})$, $|\mathbf{E}(\mathbf{x})|$, $|\mathbf{B}(\mathbf{x})|$.
- **Energy vs. Density Profile $\varepsilon(n)$**: Correlates local cell kinetic and field energy density against local total plasma density $n(\mathbf{x}) = n_e(\mathbf{x}) + n_i(\mathbf{x})$ across all mesh cells.
