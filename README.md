1. 1D / 2D / 3D Space & Selectable Phase-Space Projections :
Switch live between 1D, 2D, and 3D spatial grids (Nx, Ny, Nz powers of 2) while keeping full 3V velocities (vx​,vy​,vz​). 
Choose your Phase-Space Projection dynamically: (x, vx), (y, vy), (x, y) real space, (vx, vy) velocity space, or interactive drag-to-orbit 3D projections (x, y, z), (x, y, vx), and (vx, vy, vz)—colored either by species or particle kinetic energy (𝛾−1).

2.Color-Coded Density & Field Profile
Live Viridis, Plasma, Inferno, and Diverging colormaps with a calibrated numerical colorbar.
Inspect Electron Density (𝑛e), Ion Density (𝑛𝑖), Net Charge (𝜌), Electric Field (∣𝐸∣), Magnetic Field (∣𝐵∣), or Total Energy Density (𝜀)—with a Z-slice slider in 3D mode.

3. Phenomena Library
Two-Stream Instability
Bump-on-Tail Instability
Landau Damping
Weibel Filamentation (EM) (self-consistent 𝐵-field current filamentation)
Laser-Plasma Wakefield (ponderomotive + Lorentz wake excitation)
Ion-Acoustic / Buneman Instability (mobile heavy ions + drifting electrons)
Langmuir Standing Wave
Custom Sandbox

4.Particle Types, Velocities, Domain, Density, Laser & Dump Controls
Particles & Velocities: Enable up to 4 independent species (Electrons e-, Positrons e+, Protons H+, Heavy Ions Ar+, Beam Electrons) with editable charge 𝑞, mass 𝑚, density fraction, drift vector (𝑣𝑑𝑥,𝑣𝑑𝑦,𝑣𝑑𝑧), thermal speed 𝑣th, total pseudoparticle count, neutralizing background toggle, and Relativistic Boris vs. classical push.
Domain, Density & Runtime: Editable Lx, Ly, Lz, grid resolution, base plasma density 𝑛0, speed of light 𝑐, timestep dt, total runtime t_end (with optional auto-stop), and Steps / Dump (dump_interval).
Laser Controls: Select None, Gaussian CW, Gaussian Pulse, Chirped Pulse, Standing Beat Wave, or Focused Transverse Spot (2D/3D) with adjustable normalized amplitude/intensity 𝑎0, wavenumber 𝑘L, pulse width 𝜎𝑥, spot waist 𝑤0, and polarization (Linear Y, Linear Z, Circular).
Energy vs. Density Profile & Open-Ended Extensibility: Live Energy History chart sampled at each dump interval alongside an Energy vs. Local Density (𝜀(𝑛)) scatter + binned mean profile, live dump table, one-click Dump CSV download, JSON Config editor, and Fortran Namelist (pic_namelistconfig.nml) generator so any UI setup can be run directly in pic_fortran.f90.
