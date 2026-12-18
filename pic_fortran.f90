!=============================================================================
! Multi-Dimensional (1D / 2D / 3D) Relativistic Particle-in-Cell (PIC) Solver
!
! Features:
!   - Selectable spatial dimensions: ndim = 1, 2, or 3
!   - Electrostatic (Spectral Poisson) OR Electromagnetic (PSATD Maxwell + B)
!   - Relativistic Boris particle pusher (with 3V velocity in all dimensions)
!   - Up to 4 customizable species (e-, e+, H+, heavy ions, beam electrons)
!   - Configurable phenomena presets + open namelist input (pic_config.nml)
!   - Analytic laser driver (CW, Gaussian pulse, chirped, beat-wave, focused)
!   - Color-ready CSV dumps every `dump_interval` steps:
!       * pic_energy_dumps.csv     (time series of species KE, field E+B, total)
!       * pic_density_profile.csv  (spatial n_e, n_i, rho, |E|, |B| per cell)
!       * pic_energy_vs_density.csv (cell-by-cell density vs energy density)
!       * pic_phase_space.csv      (species, x, y, z, vx, vy, vz, gamma)
!
! Compile: gfortran -O3 pic_nd.f90 -o pic_nd
!=============================================================================

module pic_fft_mod
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: pi = 3.14159265358979323846_dp

contains

   pure logical function is_power_of_two(n)
      integer, intent(in) :: n
      is_power_of_two = (n >= 1) .and. (iand(n, n - 1) == 0)
   end function is_power_of_two

   subroutine fft_1d(buf, n, direction)
      ! In-place radix-2 Cooley-Tukey FFT. direction = +1 (forward), -1 (inverse).
      integer, intent(in) :: n, direction
      complex(dp), intent(inout) :: buf(n)
      integer :: i, j, m, half_step, step, k
      real(dp) :: angle, inv_n
      complex(dp) :: w, wp, temp

      if (n <= 1) return

      ! Bit-reversal permutation
      j = 1
      do i = 1, n
         if (i < j) then
            temp = buf(i)
            buf(i) = buf(j)
            buf(j) = temp
         end if
         m = n / 2
         do while (m >= 1 .and. j > m)
            j = j - m
            m = m / 2
         end do
         j = j + m
      end do

      ! Danielson-Lanczos butterfly stages
      half_step = 1
      do while (half_step < n)
         step = 2 * half_step
         angle = -real(direction, dp) * pi / real(half_step, dp)
         wp = cmplx(cos(angle), sin(angle), kind=dp)
         w = (1.0_dp, 0.0_dp)
         do m = 1, half_step
            do k = m, n, step
               temp = w * buf(k + half_step)
               buf(k + half_step) = buf(k) - temp
               buf(k) = buf(k) + temp
            end do
            w = w * wp
         end do
         half_step = step
      end do

      if (direction == -1) then
         inv_n = 1.0_dp / real(n, dp)
         buf = buf * inv_n
      end if
   end subroutine fft_1d

   subroutine fft_3d(arr, nx, ny, nz, direction)
      ! 3D separable FFT over active axes (axes with length 1 are skipped).
      integer, intent(in) :: nx, ny, nz, direction
      complex(dp), intent(inout) :: arr(nx, ny, nz)
      integer :: ix, iy, iz
      complex(dp), allocatable :: line(:)

      if (nx > 1) then
         allocate(line(nx))
         do iz = 1, nz
            do iy = 1, ny
               line = arr(:, iy, iz)
               call fft_1d(line, nx, direction)
               arr(:, iy, iz) = line
            end do
         end do
         deallocate(line)
      end if

      if (ny > 1) then
         allocate(line(ny))
         do iz = 1, nz
            do ix = 1, nx
               line = arr(ix, :, iz)
               call fft_1d(line, ny, direction)
               arr(ix, :, iz) = line
            end do
         end do
         deallocate(line)
      end if

      if (nz > 1) then
         allocate(line(nz))
         do iy = 1, ny
            do ix = 1, nx
               line = arr(ix, iy, :)
               call fft_1d(line, nz, direction)
               arr(ix, iy, :) = line
            end do
         end do
         deallocate(line)
      end if
   end subroutine fft_3d

end module pic_fft_mod

program pic_nd
   use iso_fortran_env, only: real64
   use pic_fft_mod
   implicit none

   integer, parameter :: MAX_SPECIES = 4

   !--------------------------------------------------------------------------
   ! Configurable Simulation Parameters (overridable via pic_config.nml)
   !--------------------------------------------------------------------------
   integer  :: ndim = 2                     ! 1, 2, or 3
   integer  :: nx = 64, ny = 64, nz = 1     ! Must be powers of 2
   real(dp) :: lx = 2.0_dp, ly = 2.0_dp, lz = 1.0_dp
   real(dp) :: plasma_density = 1.0_dp      ! Base normalized n0
   real(dp) :: c_light = 2.0_dp             ! Speed of light in norm units
   real(dp) :: dt = 0.01_dp
   real(dp) :: t_end = 15.0_dp
   integer  :: dump_interval = 25           ! Timesteps between output dumps
   logical  :: electromagnetic = .false.    ! .true. = PSATD EM, .false. = Poisson ES
   logical  :: relativistic = .true.
   logical  :: auto_neutralize = .true.
   logical  :: write_csv = .true.
   character(len=32) :: phenomenon = 'two_stream'
   ! Options: 'two_stream', 'bump_on_tail', 'landau', 'weibel',
   !          'laser_wakefield', 'ion_acoustic', 'langmuir', 'custom'

   ! Laser parameters
   character(len=32) :: laser_type = 'none'
   ! Options: 'none', 'gaussian_cw', 'gaussian_pulse', 'chirped_pulse',
   !          'standing_beat', 'focused_beam'
   real(dp) :: laser_a0 = 0.0_dp            ! Normalized amplitude a0
   real(dp) :: laser_k = 12.0_dp            ! Carrier wavenumber
   real(dp) :: laser_sigma = 0.25_dp        ! Longitudinal pulse width
   real(dp) :: laser_w0 = 0.40_dp           ! Transverse waist (2D/3D)
   real(dp) :: laser_chirp = 1.5_dp         ! Chirp coefficient

   ! Species configuration (up to 4 species)
   integer  :: n_species = 2
   integer  :: sp_npart(MAX_SPECIES) = [2048, 2048, 0, 0]
   real(dp) :: sp_charge(MAX_SPECIES) = [-1.0_dp, -1.0_dp, 1.0_dp, 1.0_dp]
   real(dp) :: sp_mass(MAX_SPECIES)   = [ 1.0_dp,  1.0_dp, 1836.0_dp, 1.0_dp]
   real(dp) :: sp_dens_frac(MAX_SPECIES) = [0.5_dp, 0.5_dp, 0.0_dp, 0.0_dp]
   real(dp) :: sp_vdrift(3, MAX_SPECIES) = reshape( &
               [0.25_dp, 0.0_dp, 0.0_dp, &
               -0.25_dp, 0.0_dp, 0.0_dp, &
                0.0_dp,  0.0_dp, 0.0_dp, &
                0.0_dp,  0.0_dp, 0.0_dp], [3, MAX_SPECIES])
   real(dp) :: sp_vth(MAX_SPECIES) = [0.025_dp, 0.025_dp, 0.005_dp, 0.02_dp]
   real(dp) :: perturb_amp = 5.0e-3_dp
   integer  :: perturb_mode(3) = [1, 1, 0]

   namelist /pic_params/ ndim, nx, ny, nz, lx, ly, lz, plasma_density, c_light, &
      dt, t_end, dump_interval, electromagnetic, relativistic, auto_neutralize, &
      write_csv, phenomenon, laser_type, laser_a0, laser_k, laser_sigma, &
      laser_w0, laser_chirp, n_species, sp_npart, sp_charge, sp_mass, &
      sp_dens_frac, sp_vdrift, sp_vth, perturb_amp, perturb_mode

   !--------------------------------------------------------------------------
   ! Runtime Arrays
   !--------------------------------------------------------------------------
   logical :: has_nml
   integer :: npart_total, nsteps, step, u_energy
   real(dp) :: dx, dy, dz, cell_vol, domain_vol, bg_rho, sim_time, e0_total

   integer,  allocatable :: p_species(:)
   real(dp), allocatable :: p_pos(:,:), p_u(:,:), p_q(:), p_m(:)
   real(dp), allocatable :: rho(:,:,:), ne_grid(:,:,:), ni_grid(:,:,:), ke_grid(:,:,:)
   real(dp), allocatable :: j_curr(:,:,:,:), e_field(:,:,:,:), b_field(:,:,:,:)
   complex(dp), allocatable :: ek_hat(:,:,:,:), bk_hat(:,:,:,:)

   inquire(file='pic_config.nml', exist=has_nml)
   if (has_nml) then
      open(newunit=u_energy, file='pic_config.nml', status='old', action='read')
      read(u_energy, nml=pic_params)
      close(u_energy)
   else
      call apply_phenomenon_preset(phenomenon)
   end if

   ! Enforce active dimensions
   if (ndim == 1) then
      ny = 1; nz = 1; ly = 1.0_dp; lz = 1.0_dp
   else if (ndim == 2) then
      nz = 1; lz = 1.0_dp
   end if

   if (.not. (is_power_of_two(nx) .and. is_power_of_two(ny) .and. is_power_of_two(nz))) then
      stop 'Error: nx, ny, nz must be powers of two for the spectral FFT solver.'
   end if

   dx = lx / real(nx, dp)
   dy = ly / real(ny, dp)
   dz = lz / real(nz, dp)
   cell_vol = dx * dy * dz
   domain_vol = lx * ly * lz

   call allocate_fields_and_particles()
   call seed_rng(1729)
   call initialize_particles()

   ek_hat = (0.0_dp, 0.0_dp)
   bk_hat = (0.0_dp, 0.0_dp)
   call deposit_sources()
   call solve_fields(step_em=.false.)

   nsteps = ceiling(t_end / dt)
   if (write_csv) then
      open(newunit=u_energy, file='pic_energy_dumps.csv', status='replace', action='write')
      write(u_energy, '(a)') 'step,time,ke_electrons,ke_ions,field_e_energy,field_b_energy,total_energy'
   end if

   print '(a,i0,a,i0,a,i0,a,i0,a,a)', 'Multi-D PIC | dim=', ndim, 'D | grid=', nx, 'x', ny, 'x', nz, &
         ' | phenomenon=', trim(phenomenon)
   call dump_diagnostics(0, 0.0_dp, record_e0=.true.)

   do step = 1, nsteps
      sim_time = min(real(step, dp) * dt, t_end)
      call push_particles(sim_time - dt)
      call deposit_sources()
      call solve_fields(step_em=electromagnetic)

      if (mod(step, dump_interval) == 0 .or. step == nsteps) then
         call dump_diagnostics(step, sim_time, record_e0=.false.)
      end if
   end do

   if (write_csv) then
      close(u_energy)
      call write_grid_and_phase_dumps()
   end if

contains

   subroutine apply_phenomenon_preset(name)
      character(len=*), intent(in) :: name
      select case (trim(name))
      case ('weibel')
         electromagnetic = .true.
         n_species = 2
         sp_npart(1:2) = [3072, 3072]
         sp_charge(1:2) = [-1.0_dp, -1.0_dp]
         sp_mass(1:2) = [1.0_dp, 1.0_dp]
         sp_dens_frac(1:2) = [0.5_dp, 0.5_dp]
         sp_vdrift(:, 1) = [0.45_dp, 0.0_dp, 0.0_dp]
         sp_vdrift(:, 2) = [-0.45_dp, 0.0_dp, 0.0_dp]
         sp_vth(1:2) = [0.03_dp, 0.03_dp]
         perturb_mode = [0, 1, 0]
      case ('laser_wakefield')
         electromagnetic = .true.
         laser_type = 'gaussian_pulse'
         laser_a0 = 1.2_dp
         laser_k = 18.0_dp
         laser_sigma = 0.20_dp
         n_species = 2
         sp_npart(1:2) = [4096, 1024]
         sp_charge(1:2) = [-1.0_dp, 1.0_dp]
         sp_mass(1:2) = [1.0_dp, 1836.0_dp]
         sp_dens_frac(1:2) = [1.0_dp, 1.0_dp]
         sp_vdrift(:, 1:2) = 0.0_dp
         sp_vth(1:2) = [0.02_dp, 0.002_dp]
         auto_neutralize = .false.
      case ('ion_acoustic')
         electromagnetic = .false.
         n_species = 2
         sp_npart(1:2) = [3072, 3072]
         sp_charge(1:2) = [-1.0_dp, 1.0_dp]
         sp_mass(1:2) = [1.0_dp, 100.0_dp]
         sp_dens_frac(1:2) = [1.0_dp, 1.0_dp]
         sp_vdrift(:, 1) = [0.22_dp, 0.0_dp, 0.0_dp]
         sp_vdrift(:, 2) = [0.0_dp, 0.0_dp, 0.0_dp]
         sp_vth(1:2) = [0.08_dp, 0.004_dp]
         auto_neutralize = .false.
      case default
         ! Two-stream instability default
         electromagnetic = .false.
         n_species = 2
      end select
   end subroutine apply_phenomenon_preset

   subroutine allocate_fields_and_particles()
      integer :: s
      npart_total = sum(sp_npart(1:n_species))
      allocate(p_species(npart_total), p_pos(3, npart_total), p_u(3, npart_total), &
               p_q(npart_total), p_m(npart_total))
      allocate(rho(nx, ny, nz), ne_grid(nx, ny, nz), ni_grid(nx, ny, nz), ke_grid(nx, ny, nz))
      allocate(j_curr(3, nx, ny, nz), e_field(3, nx, ny, nz), b_field(3, nx, ny, nz))
      allocate(ek_hat(3, nx, ny, nz), bk_hat(3, nx, ny, nz))

      bg_rho = 0.0_dp
      if (auto_neutralize) then
         do s = 1, n_species
            bg_rho = bg_rho - sp_charge(s) * sp_dens_frac(s) * plasma_density
         end do
      end if
   end subroutine allocate_fields_and_particles

   subroutine seed_rng(base_seed)
      integer, intent(in) :: base_seed
      integer :: i, sz
      integer, allocatable :: seed(:)
      call random_seed(size=sz)
      allocate(seed(sz))
      do i = 1, sz
         seed(i) = base_seed + 41 * i
      end do
      call random_seed(put=seed)
      deallocate(seed)
   end subroutine seed_rng

   real(dp) function rand_normal()
      real(dp) :: u1, u2
      call random_number(u1)
      call random_number(u2)
      u1 = max(u1, tiny(1.0_dp))
      rand_normal = sqrt(-2.0_dp * log(u1)) * cos(2.0_dp * pi * u2)
   end function rand_normal

   subroutine initialize_particles()
      integer :: s, k, idx
      real(dp) :: q_macro, m_macro, u_vec(3), phase, g_fac, v2

      idx = 0
      do s = 1, n_species
         if (sp_npart(s) <= 0) cycle
         q_macro = sp_charge(s) * sp_dens_frac(s) * plasma_density * domain_vol / real(sp_npart(s), dp)
         m_macro = sp_mass(s)   * sp_dens_frac(s) * plasma_density * domain_vol / real(sp_npart(s), dp)

         do k = 1, sp_npart(s)
            idx = idx + 1
            p_species(idx) = s
            p_q(idx) = q_macro
            p_m(idx) = m_macro

            call random_number(p_pos(1, idx))
            call random_number(p_pos(2, idx))
            call random_number(p_pos(3, idx))
            p_pos(1, idx) = p_pos(1, idx) * lx
            p_pos(2, idx) = merge(p_pos(2, idx) * ly, 0.5_dp, ndim >= 2)
            p_pos(3, idx) = merge(p_pos(3, idx) * lz, 0.5_dp, ndim == 3)

            phase = 2.0_dp * pi * ( &
                    real(perturb_mode(1), dp) * p_pos(1, idx) / lx + &
                    merge(real(perturb_mode(2), dp) * p_pos(2, idx) / ly, 0.0_dp, ndim >= 2) + &
                    merge(real(perturb_mode(3), dp) * p_pos(3, idx) / lz, 0.0_dp, ndim == 3))
            p_pos(1, idx) = modulo(p_pos(1, idx) + perturb_amp * lx * sin(phase), lx)

            u_vec(1) = sp_vdrift(1, s) + sp_vth(s) * rand_normal()
            u_vec(2) = sp_vdrift(2, s) + sp_vth(s) * rand_normal()
            u_vec(3) = sp_vdrift(3, s) + sp_vth(s) * rand_normal()

            if (relativistic) then
               v2 = min(sum(u_vec * u_vec), 0.99_dp * c_light * c_light)
               g_fac = 1.0_dp / sqrt(1.0_dp - v2 / (c_light * c_light))
               p_u(:, idx) = g_fac * u_vec
            else
               p_u(:, idx) = u_vec
            end if
         end do
      end do
   end subroutine initialize_particles

   subroutine cic_cell_weights(pos, ix0, ix1, iy0, iy1, iz0, iz1, wx, wy, wz)
      real(dp), intent(in)  :: pos(3)
      integer,  intent(out) :: ix0, ix1, iy0, iy1, iz0, iz1
      real(dp), intent(out) :: wx(2), wy(2), wz(2)
      real(dp) :: g, f
      integer  :: b

      g = pos(1) / dx; b = floor(g); f = g - real(b, dp)
      ix0 = modulo(b, nx) + 1; ix1 = modulo(b + 1, nx) + 1
      wx = [1.0_dp - f, f]

      if (ndim >= 2) then
         g = pos(2) / dy; b = floor(g); f = g - real(b, dp)
         iy0 = modulo(b, ny) + 1; iy1 = modulo(b + 1, ny) + 1
         wy = [1.0_dp - f, f]
      else
         iy0 = 1; iy1 = 1; wy = [1.0_dp, 0.0_dp]
      end if

      if (ndim == 3) then
         g = pos(3) / dz; b = floor(g); f = g - real(b, dp)
         iz0 = modulo(b, nz) + 1; iz1 = modulo(b + 1, nz) + 1
         wz = [1.0_dp - f, f]
      else
         iz0 = 1; iz1 = 1; wz = [1.0_dp, 0.0_dp]
      end if
   end subroutine cic_cell_weights

   subroutine deposit_sources()
      integer :: p, a, b, c, ix(2), iy(2), iz(2)
      real(dp) :: wx(2), wy(2), wz(2), w, inv_v, u2, g_fac, v_vec(3), ke_p

      rho = bg_rho
      ne_grid = 0.0_dp
      ni_grid = 0.0_dp
      ke_grid = 0.0_dp
      j_curr = 0.0_dp
      inv_v = 1.0_dp / cell_vol

      do p = 1, npart_total
         call cic_cell_weights(p_pos(:, p), ix(1), ix(2), iy(1), iy(2), iz(1), iz(2), wx, wy, wz)
         u2 = sum(p_u(:, p)**2)
         if (relativistic) then
            g_fac = sqrt(1.0_dp + u2 / (c_light * c_light))
            v_vec = p_u(:, p) / g_fac
            ke_p = p_m(p) * u2 / (g_fac + 1.0_dp)
         else
            v_vec = p_u(:, p)
            ke_p = 0.5_dp * p_m(p) * u2
         end if

         do c = 1, merge(2, 1, ndim == 3)
            do b = 1, merge(2, 1, ndim >= 2)
               do a = 1, 2
                  w = wx(a) * wy(b) * wz(c) * inv_v
                  rho(ix(a), iy(b), iz(c)) = rho(ix(a), iy(b), iz(c)) + p_q(p) * w
                  j_curr(:, ix(a), iy(b), iz(c)) = j_curr(:, ix(a), iy(b), iz(c)) + p_q(p) * v_vec * w
                  ke_grid(ix(a), iy(b), iz(c)) = ke_grid(ix(a), iy(b), iz(c)) + ke_p * w
                  if (p_q(p) < 0.0_dp) then
                     ne_grid(ix(a), iy(b), iz(c)) = ne_grid(ix(a), iy(b), iz(c)) + abs(p_q(p)) * w
                  else
                     ni_grid(ix(a), iy(b), iz(c)) = ni_grid(ix(a), iy(b), iz(c)) + p_q(p) * w
                  end if
               end do
            end do
         end do
      end do
   end subroutine deposit_sources

   subroutine solve_fields(step_em)
      logical, intent(in) :: step_em
      complex(dp), allocatable :: rho_k(:,:,:), j_k(:,:,:,:), work(:,:,:)
      integer :: ix, iy, iz, comp
      real(dp) :: kx, ky, kz, kxd, kyd, kzd, k2, kmag, om, cos_o, sin_o
      complex(dp) :: kdotj, e_par(3), j_perp(3), k_vec(3), kd_vec(3), kxb(3), kxe(3), kxj(3), e_old(3)
      complex(dp), parameter :: iu = (0.0_dp, 1.0_dp)

      allocate(rho_k(nx, ny, nz), j_k(3, nx, ny, nz), work(nx, ny, nz))
      rho_k = cmplx(rho, 0.0_dp, kind=dp)
      call fft_3d(rho_k, nx, ny, nz, 1)

      if (step_em) then
         do comp = 1, 3
            work = cmplx(j_curr(comp, :, :, :), 0.0_dp, kind=dp)
            call fft_3d(work, nx, ny, nz, 1)
            j_k(comp, :, :, :) = work
         end do
      end if

      do iz = 1, nz
         call k_axis(iz, nz, lz, kz, kzd)
         do iy = 1, ny
            call k_axis(iy, ny, ly, ky, kyd)
            do ix = 1, nx
               call k_axis(ix, nx, lx, kx, kxd)
               k_vec  = cmplx([kx, ky, kz], 0.0_dp, kind=dp)
               kd_vec = cmplx([kxd, kyd, kzd], 0.0_dp, kind=dp)
               k2 = kx*kx + ky*ky + kz*kz

               if (k2 <= 0.0_dp) then
                  ek_hat(:, ix, iy, iz) = (0.0_dp, 0.0_dp)
                  bk_hat(:, ix, iy, iz) = (0.0_dp, 0.0_dp)
                  cycle
               end if

               ! Exact Helmholtz longitudinal E from Gauss's Law: E_par = -i k rho / k^2
               e_par = -iu * kd_vec * (rho_k(ix, iy, iz) / k2)

               if (.not. step_em) then
                  ek_hat(:, ix, iy, iz) = e_par
                  bk_hat(:, ix, iy, iz) = (0.0_dp, 0.0_dp)
               else
                  ! PSATD analytical transverse advance
                  kdotj = (k_vec(1)*j_k(1, ix, iy, iz) + k_vec(2)*j_k(2, ix, iy, iz) + &
                           k_vec(3)*j_k(3, ix, iy, iz)) / k2
                  j_perp = j_k(:, ix, iy, iz) - k_vec * kdotj

                  kmag = sqrt(k2)
                  om = c_light * kmag
                  cos_o = cos(om * dt)
                  sin_o = sin(om * dt)

                  e_old = ek_hat(:, ix, iy, iz) - e_par
                  ! Remove any longitudinal residual before rotation
                  e_old = e_old - k_vec * ((k_vec(1)*e_old(1) + k_vec(2)*e_old(2) + k_vec(3)*e_old(3)) / k2)

                  kxb = cross_c(kd_vec / kmag, bk_hat(:, ix, iy, iz))
                  kxe = cross_c(kd_vec / kmag, e_old)
                  kxj = cross_c(kd_vec, j_perp)

                  ek_hat(:, ix, iy, iz) = e_par + cos_o * e_old + iu * c_light * sin_o * kxb - (sin_o / om) * j_perp
                  bk_hat(:, ix, iy, iz) = cos_o * bk_hat(:, ix, iy, iz) - (iu * sin_o / c_light) * kxe + &
                                          ((1.0_dp - cos_o) / (om * om)) * (iu * kxj)
               end if
            end do
         end do
      end do

      do comp = 1, 3
         work = ek_hat(comp, :, :, :)
         call fft_3d(work, nx, ny, nz, -1)
         e_field(comp, :, :, :) = real(work, dp)

         work = bk_hat(comp, :, :, :)
         call fft_3d(work, nx, ny, nz, -1)
         b_field(comp, :, :, :) = real(work, dp)
      end do

      deallocate(rho_k, j_k, work)
   end subroutine solve_fields

   subroutine k_axis(idx, n, length, k_val, k_deriv)
      integer,  intent(in)  :: idx, n
      real(dp), intent(in)  :: length
      real(dp), intent(out) :: k_val, k_deriv
      integer :: m
      if (n <= 1) then
         k_val = 0.0_dp; k_deriv = 0.0_dp
         return
      end if
      m = idx - 1
      if (m > n / 2) m = m - n
      k_val = 2.0_dp * pi * real(m, dp) / length
      k_deriv = merge(0.0_dp, k_val, idx - 1 == n / 2)
   end subroutine k_axis

   pure function cross_c(a, b) result(res)
      complex(dp), intent(in) :: a(3), b(3)
      complex(dp) :: res(3)
      res(1) = a(2)*b(3) - a(3)*b(2)
      res(2) = a(3)*b(1) - a(1)*b(3)
      res(3) = a(1)*b(2) - a(2)*b(1)
   end function cross_c

   subroutine eval_laser_field(pos, t_now, el, bl)
      real(dp), intent(in)  :: pos(3), t_now
      real(dp), intent(out) :: el(3), bl(3)
      real(dp) :: xc, dx_c, r2, env_x, env_t, phase, amp, omega_l

      el = 0.0_dp; bl = 0.0_dp
      if (trim(laser_type) == 'none' .or. laser_a0 <= 0.0_dp) return

      omega_l = c_light * laser_k
      amp = laser_a0 * c_light * omega_l
      xc = modulo(0.25_dp * lx + c_light * t_now, lx)
      dx_c = pos(1) - xc
      if (dx_c >  0.5_dp * lx) dx_c = dx_c - lx
      if (dx_c < -0.5_dp * lx) dx_c = dx_c + lx

      r2 = 0.0_dp
      if (ndim >= 2) r2 = r2 + (pos(2) - 0.5_dp * ly)**2
      if (ndim == 3) r2 = r2 + (pos(3) - 0.5_dp * lz)**2

      select case (trim(laser_type))
      case ('gaussian_cw')
         env_x = 1.0_dp
         phase = laser_k * pos(1) - omega_l * t_now
      case ('gaussian_pulse')
         env_x = exp(-0.5_dp * (dx_c / max(laser_sigma, 1.0e-3_dp))**2)
         phase = laser_k * dx_c
      case ('chirped_pulse')
         env_x = exp(-0.5_dp * (dx_c / max(laser_sigma, 1.0e-3_dp))**2)
         phase = laser_k * dx_c + laser_chirp * dx_c * dx_c
      case ('standing_beat')
         env_x = cos(laser_k * pos(1))
         phase = -omega_l * t_now
         el(2) = amp * env_x * sin(phase)
         bl(3) = (amp / c_light) * sin(laser_k * pos(1)) * cos(phase)
         return
      case ('focused_beam')
         env_x = exp(-0.5_dp * (dx_c / max(laser_sigma, 1.0e-3_dp))**2)
         env_t = exp(-r2 / max(laser_w0 * laser_w0, 1.0e-4_dp))
         env_x = env_x * env_t
         phase = laser_k * dx_c
      case default
         return
      end select

      el(2) = amp * env_x * sin(phase)
      bl(3) = el(2) / c_light
   end subroutine eval_laser_field

   subroutine push_particles(t_mid)
      real(dp), intent(in) :: t_mid
      integer :: p, a, b, c, ix(2), iy(2), iz(2)
      real(dp) :: wx(2), wy(2), wz(2), w, e_loc(3), b_loc(3), el(3), bl(3)
      real(dp) :: qm, u_minus(3), u_prime(3), u_plus(3), t_vec(3), s_vec(3), g_fac, v_vec(3)

      do p = 1, npart_total
         call cic_cell_weights(p_pos(:, p), ix(1), ix(2), iy(1), iy(2), iz(1), iz(2), wx, wy, wz)
         e_loc = 0.0_dp; b_loc = 0.0_dp
         do c = 1, merge(2, 1, ndim == 3)
            do b = 1, merge(2, 1, ndim >= 2)
               do a = 1, 2
                  w = wx(a) * wy(b) * wz(c)
                  e_loc = e_loc + w * e_field(:, ix(a), iy(b), iz(c))
                  b_loc = b_loc + w * b_field(:, ix(a), iy(b), iz(c))
               end do
            end do
         end do

         call eval_laser_field(p_pos(:, p), t_mid + 0.5_dp * dt, el, bl)
         e_loc = e_loc + el
         b_loc = b_loc + bl

         qm = p_q(p) / p_m(p)
         u_minus = p_u(:, p) + 0.5_dp * qm * dt * e_loc

         if (relativistic) then
            g_fac = sqrt(1.0_dp + sum(u_minus**2) / (c_light * c_light))
         else
            g_fac = 1.0_dp
         end if

         t_vec = (0.5_dp * qm * dt / g_fac) * b_loc
         s_vec = 2.0_dp * t_vec / (1.0_dp + sum(t_vec**2))
         u_prime = u_minus + cross_r(u_minus, t_vec)
         u_plus  = u_minus + cross_r(u_prime, s_vec)
         p_u(:, p) = u_plus + 0.5_dp * qm * dt * e_loc

         if (relativistic) then
            g_fac = sqrt(1.0_dp + sum(p_u(:, p)**2) / (c_light * c_light))
            v_vec = p_u(:, p) / g_fac
         else
            v_vec = p_u(:, p)
         end if

         p_pos(1, p) = modulo(p_pos(1, p) + dt * v_vec(1), lx)
         if (ndim >= 2) p_pos(2, p) = modulo(p_pos(2, p) + dt * v_vec(2), ly)
         if (ndim == 3) p_pos(3, p) = modulo(p_pos(3, p) + dt * v_vec(3), lz)
      end do
   end subroutine push_particles

   pure function cross_r(a, b) result(res)
      real(dp), intent(in) :: a(3), b(3)
      real(dp) :: res(3)
      res(1) = a(2)*b(3) - a(3)*b(2)
      res(2) = a(3)*b(1) - a(1)*b(3)
      res(3) = a(1)*b(2) - a(2)*b(1)
   end function cross_r

   subroutine dump_diagnostics(curr_step, curr_t, record_e0)
      integer,  intent(in) :: curr_step
      real(dp), intent(in) :: curr_t
      logical,  intent(in) :: record_e0
      integer :: p
      real(dp) :: ke_e, ke_i, fe_e, fe_b, tot, u2, g_fac, ke_p

      ke_e = 0.0_dp; ke_i = 0.0_dp
      do p = 1, npart_total
         u2 = sum(p_u(:, p)**2)
         if (relativistic) then
            g_fac = sqrt(1.0_dp + u2 / (c_light * c_light))
            ke_p = p_m(p) * u2 / (g_fac + 1.0_dp)
         else
            ke_p = 0.5_dp * p_m(p) * u2
         end if
         if (p_q(p) < 0.0_dp) then
            ke_e = ke_e + ke_p
         else
            ke_i = ke_i + ke_p
         end if
      end do

      fe_e = 0.5_dp * sum(e_field**2) * cell_vol
      fe_b = 0.5_dp * (c_light * c_light) * sum(b_field**2) * cell_vol
      tot  = ke_e + ke_i + fe_e + fe_b
      if (record_e0) e0_total = tot

      print '(a,i5,a,f6.2,a,es10.3,a,es10.3,a,es10.3,a,es10.3)', &
            'step=', curr_step, ' t=', curr_t, ' KE_e=', ke_e, &
            ' FE_E=', fe_e, ' FE_B=', fe_b, ' Etot=', tot

      if (write_csv) then
         write(u_energy, '(i0,",",es15.8,",",es15.8,",",es15.8,",",es15.8,",",es15.8,",",es15.8)') &
               curr_step, curr_t, ke_e, ke_i, fe_e, fe_b, tot
      end if
   end subroutine dump_diagnostics

   subroutine write_grid_and_phase_dumps()
      integer :: u, ix, iy, iz, p
      real(dp) :: x_c, y_c, z_c, emag, bmag, e_dens, u2, g_fac, v_vec(3)

      open(newunit=u, file='pic_density_profile.csv', status='replace', action='write')
      write(u, '(a)') 'ix,iy,iz,x,y,z,ne,ni,rho,E_mag,B_mag,energy_density'
      do iz = 1, nz
         z_c = (real(iz, dp) - 0.5_dp) * dz
         do iy = 1, ny
            y_c = (real(iy, dp) - 0.5_dp) * dy
            do ix = 1, nx
               x_c = (real(ix, dp) - 0.5_dp) * dx
               emag = sqrt(sum(e_field(:, ix, iy, iz)**2))
               bmag = sqrt(sum(b_field(:, ix, iy, iz)**2))
               e_dens = ke_grid(ix, iy, iz) + 0.5_dp * (emag**2 + (c_light * bmag)**2)
               write(u, '(i0,",",i0,",",i0,9(",",es14.6))') ix, iy, iz, x_c, y_c, z_c, &
                     ne_grid(ix, iy, iz), ni_grid(ix, iy, iz), rho(ix, iy, iz), emag, bmag, e_dens
            end do
         end do
      end do
      close(u)

      open(newunit=u, file='pic_energy_vs_density.csv', status='replace', action='write')
      write(u, '(a)') 'density_total,ke_density,field_energy_density,total_energy_density'
      do iz = 1, nz
         do iy = 1, ny
            do ix = 1, nx
               emag = sum(e_field(:, ix, iy, iz)**2) + (c_light**2) * sum(b_field(:, ix, iy, iz)**2)
               write(u, '(es14.6,3(",",es14.6))') ne_grid(ix, iy, iz) + ni_grid(ix, iy, iz), &
                     ke_grid(ix, iy, iz), 0.5_dp * emag, ke_grid(ix, iy, iz) + 0.5_dp * emag
            end do
         end do
      end do
      close(u)

      open(newunit=u, file='pic_phase_space.csv', status='replace', action='write')
      write(u, '(a)') 'species,x,y,z,vx,vy,vz,gamma'
      do p = 1, npart_total
         u2 = sum(p_u(:, p)**2)
         g_fac = merge(sqrt(1.0_dp + u2 / (c_light * c_light)), 1.0_dp, relativistic)
         v_vec = p_u(:, p) / g_fac
         write(u, '(i0,7(",",es14.6))') p_species(p), p_pos(:, p), v_vec, g_fac
      end do
      close(u)
   end subroutine write_grid_and_phase_dumps

end program pic_nd
