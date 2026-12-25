!=============================================================================
! Multi-Dimensional (1D / 2D / 3D) Relativistic Particle-in-Cell (PIC) Solver
! Customizable IC Deck + Spatial Function Parser + Laser Angle Support
!
! Features:
!   - Selectable dimensions: ndim = 1, 2, or 3; arbitrary power-of-2 gridpoints
!   - Customizable number of particles per species & individual densities
!   - IC Deck via pic_config.nml with spatially varying math expressions:
!       n_s(x,y,z) = n0_s * nx(x) * ny(y) * nz(z) * nxyz(x,y,z)
!       v_dx(x,y,z), v_dy(x,y,z), v_dz(x,y,z), v_th(x,y,z)
!   - Neutralization modes: 'local' (matches spatial IC), 'uniform', 'none'
!   - Electrostatic (Spectral Poisson) OR Electromagnetic (PSATD Maxwell + B)
!   - Relativistic Boris pusher (3V velocity in all dimensions)
!   - Tilted laser driver with adjustable angles (laser_theta_deg, laser_phi_deg)
!   - Initial (t=0) + Final/Dump CSV outputs for particle, density, laser, and
!     energy-vs-density profiles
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
      integer, intent(in) :: n, direction
      complex(dp), intent(inout) :: buf(n)
      integer :: i, j, m, half_step, step, k
      real(dp) :: angle, inv_n
      complex(dp) :: w, wp, temp

      if (n <= 1) return
      j = 1
      do i = 1, n
         if (i < j) then
            temp = buf(i); buf(i) = buf(j); buf(j) = temp
         end if
         m = n / 2
         do while (m >= 1 .and. j > m)
            j = j - m; m = m / 2
         end do
         j = j + m
      end do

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
      integer, intent(in) :: nx, ny, nz, direction
      complex(dp), intent(inout) :: arr(nx, ny, nz)
      integer :: ix, iy, iz
      complex(dp), allocatable :: line(:)

      if (nx > 1) then
         allocate(line(nx))
         do iz = 1, nz
            do iy = 1, ny
               line = arr(:, iy, iz); call fft_1d(line, nx, direction); arr(:, iy, iz) = line
            end do
         end do
         deallocate(line)
      end if
      if (ny > 1) then
         allocate(line(ny))
         do iz = 1, nz
            do ix = 1, nx
               line = arr(ix, :, iz); call fft_1d(line, ny, direction); arr(ix, :, iz) = line
            end do
         end do
         deallocate(line)
      end if
      if (nz > 1) then
         allocate(line(nz))
         do iy = 1, ny
            do ix = 1, nx
               line = arr(ix, iy, :); call fft_1d(line, nz, direction); arr(ix, iy, :) = line
            end do
         end do
         deallocate(line)
      end if
   end subroutine fft_3d

end module pic_fft_mod

!-----------------------------------------------------------------------------
! Recursive-Descent Spatial Math Expression Evaluator
! Supports: + - * / ^, (), x, y, z, lx, ly, lz, pi, e,
!           sin, cos, tan, exp, log, sqrt, abs, tanh, cosh, sinh,
!           step(a), gauss(v,c,s), rect(v,a,b), min(a,b), max(a,b)
!-----------------------------------------------------------------------------
module pic_expr_mod
   use iso_fortran_env, only: real64
   implicit none
   integer, parameter :: dp = real64
   real(dp), parameter :: pi_c = 3.14159265358979323846_dp
   real(dp), parameter :: e_c  = 2.71828182845904523536_dp

contains

   function eval_expr(expr_str, xv, yv, zv, lx, ly, lz) result(val)
      character(len=*), intent(in) :: expr_str
      real(dp), intent(in) :: xv, yv, zv, lx, ly, lz
      real(dp) :: val
      character(len=256) :: s
      integer :: pos, slen

      s = adjustl(expr_str)
      slen = len_trim(s)
      if (slen == 0) then
         val = 0.0_dp
         return
      end if
      pos = 1
      val = parse_add(s, slen, pos, xv, yv, zv, lx, ly, lz)
   end function eval_expr

   subroutine skip_ws(s, slen, pos)
      character(len=*), intent(in) :: s
      integer, intent(in) :: slen
      integer, intent(inout) :: pos
      do while (pos <= slen)
         if (s(pos:pos) /= ' ' .and. s(pos:pos) /= achar(9)) exit
         pos = pos + 1
      end do
   end subroutine skip_ws

   recursive function parse_add(s, slen, pos, xv, yv, zv, lx, ly, lz) result(res)
      character(len=*), intent(in) :: s
      integer, intent(in) :: slen
      integer, intent(inout) :: pos
      real(dp), intent(in) :: xv, yv, zv, lx, ly, lz
      real(dp) :: res, rhs
      character(len=1) :: op

      res = parse_mul(s, slen, pos, xv, yv, zv, lx, ly, lz)
      do
         call skip_ws(s, slen, pos)
         if (pos > slen) exit
         op = s(pos:pos)
         if (op /= '+' .and. op /= '-') exit
         pos = pos + 1
         rhs = parse_mul(s, slen, pos, xv, yv, zv, lx, ly, lz)
         if (op == '+') then
            res = res + rhs
         else
            res = res - rhs
         end if
      end do
   end function parse_add

   recursive function parse_mul(s, slen, pos, xv, yv, zv, lx, ly, lz) result(res)
      character(len=*), intent(in) :: s
      integer, intent(in) :: slen
      integer, intent(inout) :: pos
      real(dp), intent(in) :: xv, yv, zv, lx, ly, lz
      real(dp) :: res, rhs
      character(len=1) :: op

      res = parse_pow(s, slen, pos, xv, yv, zv, lx, ly, lz)
      do
         call skip_ws(s, slen, pos)
         if (pos > slen) exit
         op = s(pos:pos)
         if (op /= '*' .and. op /= '/') exit
         pos = pos + 1
         rhs = parse_pow(s, slen, pos, xv, yv, zv, lx, ly, lz)
         if (op == '*') then
            res = res * rhs
         else
            res = res / merge(rhs, 1.0e-30_dp, abs(rhs) > 1.0e-30_dp)
         end if
      end do
   end function parse_mul

   recursive function parse_pow(s, slen, pos, xv, yv, zv, lx, ly, lz) result(res)
      character(len=*), intent(in) :: s
      integer, intent(in) :: slen
      integer, intent(inout) :: pos
      real(dp), intent(in) :: xv, yv, zv, lx, ly, lz
      real(dp) :: res, rhs

      res = parse_unary(s, slen, pos, xv, yv, zv, lx, ly, lz)
      call skip_ws(s, slen, pos)
      if (pos <= slen) then
         if (s(pos:pos) == '^') then
            pos = pos + 1
            rhs = parse_pow(s, slen, pos, xv, yv, zv, lx, ly, lz)
            res = res ** rhs
         end if
      end if
   end function parse_pow

   recursive function parse_unary(s, slen, pos, xv, yv, zv, lx, ly, lz) result(res)
      character(len=*), intent(in) :: s
      integer, intent(in) :: slen
      integer, intent(inout) :: pos
      real(dp), intent(in) :: xv, yv, zv, lx, ly, lz
      real(dp) :: res

      call skip_ws(s, slen, pos)
      if (pos <= slen .and. s(pos:pos) == '-') then
         pos = pos + 1
         res = -parse_unary(s, slen, pos, xv, yv, zv, lx, ly, lz)
      else if (pos <= slen .and. s(pos:pos) == '+') then
         pos = pos + 1
         res = parse_unary(s, slen, pos, xv, yv, zv, lx, ly, lz)
      else
         res = parse_primary(s, slen, pos, xv, yv, zv, lx, ly, lz)
      end if
   end function parse_unary

   pure function to_lower(str) result(out)
      character(len=*), intent(in) :: str
      character(len=len(str)) :: out
      integer :: i, ic
      out = str
      do i = 1, len(str)
         ic = iachar(str(i:i))
         if (ic >= iachar('A') .and. ic <= iachar('Z')) out(i:i) = achar(ic + 32)
      end do
   end function to_lower

   recursive function parse_primary(s, slen, pos, xv, yv, zv, lx, ly, lz) result(res)
      character(len=*), intent(in) :: s
      integer, intent(in) :: slen
      integer, intent(inout) :: pos
      real(dp), intent(in) :: xv, yv, zv, lx, ly, lz
      real(dp) :: res, args(4)
      integer :: start_p, nargs, ierr
      character(len=32) :: ident
      character(len=1) :: ch

      res = 0.0_dp
      call skip_ws(s, slen, pos)
      if (pos > slen) return

      ch = s(pos:pos)
      if (ch == '(') then
         pos = pos + 1
         res = parse_add(s, slen, pos, xv, yv, zv, lx, ly, lz)
         call skip_ws(s, slen, pos)
         if (pos <= slen .and. s(pos:pos) == ')') pos = pos + 1
         return
      end if

      ! Number literal
      if ((ch >= '0' .and. ch <= '9') .or. ch == '.') then
         start_p = pos
         do while (pos <= slen)
            ch = s(pos:pos)
            if ((ch >= '0' .and. ch <= '9') .or. ch == '.') then
               pos = pos + 1
            else if ((ch == 'e' .or. ch == 'E' .or. ch == 'd' .or. ch == 'D') .and. pos > start_p) then
               pos = pos + 1
               if (pos <= slen .and. (s(pos:pos) == '+' .or. s(pos:pos) == '-')) pos = pos + 1
            else
               exit
            end if
         end do
         read(s(start_p:pos-1), *, iostat=ierr) res
         if (ierr /= 0) res = 0.0_dp
         return
      end if

      ! Identifier or function call
      if ((ch >= 'a' .and. ch <= 'z') .or. (ch >= 'A' .and. ch <= 'Z') .or. ch == '_') then
         start_p = pos
         do while (pos <= slen)
            ch = s(pos:pos)
            if ((ch >= 'a' .and. ch <= 'z') .or. (ch >= 'A' .and. ch <= 'Z') .or. &
                (ch >= '0' .and. ch <= '9') .or. ch == '_') then
               pos = pos + 1
            else
               exit
            end if
         end do
         ident = to_lower(s(start_p:pos-1))
         call skip_ws(s, slen, pos)

         if (pos <= slen .and. s(pos:pos) == '(') then
            pos = pos + 1
            nargs = 0
            args = 0.0_dp
            call skip_ws(s, slen, pos)
            if (pos <= slen .and. s(pos:pos) /= ')') then
               do
                  nargs = nargs + 1
                  if (nargs <= 4) args(nargs) = parse_add(s, slen, pos, xv, yv, zv, lx, ly, lz)
                  call skip_ws(s, slen, pos)
                  if (pos <= slen .and. s(pos:pos) == ',') then
                     pos = pos + 1
                  else
                     exit
                  end if
               end do
            end if
            if (pos <= slen .and. s(pos:pos) == ')') pos = pos + 1

            select case (trim(ident))
            case ('sin');  res = sin(args(1))
            case ('cos');  res = cos(args(1))
            case ('tan');  res = tan(args(1))
            case ('exp');  res = exp(max(-60.0_dp, min(60.0_dp, args(1))))
            case ('log');  res = log(max(1.0e-30_dp, args(1)))
            case ('sqrt'); res = sqrt(max(0.0_dp, args(1)))
            case ('abs');  res = abs(args(1))
            case ('tanh'); res = tanh(args(1))
            case ('cosh'); res = cosh(max(-30.0_dp, min(30.0_dp, args(1))))
            case ('sinh'); res = sinh(max(-30.0_dp, min(30.0_dp, args(1))))
            case ('step'); res = merge(1.0_dp, 0.0_dp, args(1) >= 0.0_dp)
            case ('gauss')
               res = exp(-0.5_dp * ((args(1) - args(2)) / max(1.0e-12_dp, args(3)))**2)
            case ('rect')
               res = merge(1.0_dp, 0.0_dp, args(1) >= args(2) .and. args(1) <= args(3))
            case ('min');  res = min(args(1), args(2))
            case ('max');  res = max(args(1), args(2))
            case default;  res = 0.0_dp
            end select
         else
            select case (trim(ident))
            case ('x');  res = xv
            case ('y');  res = yv
            case ('z');  res = zv
            case ('lx'); res = lx
            case ('ly'); res = ly
            case ('lz'); res = lz
            case ('pi'); res = pi_c
            case ('e');  res = e_c
            case default; res = 0.0_dp
            end select
         end if
      end if
   end function parse_primary

end module pic_expr_mod

program pic_nd
   use iso_fortran_env, only: real64
   use pic_fft_mod
   use pic_expr_mod
   implicit none

   integer, parameter :: MAX_SPECIES = 4
   integer, parameter :: PROF_BINS = 64

   !--------------------------------------------------------------------------
   ! Configurable Simulation Parameters (overridable via pic_config.nml)
   !--------------------------------------------------------------------------
   integer  :: ndim = 2
   integer  :: nx = 128, ny = 128, nz = 1
   real(dp) :: lx = 2.0_dp, ly = 2.0_dp, lz = 2.0_dp
   real(dp) :: plasma_density = 1.0_dp
   real(dp) :: c_light = 2.0_dp
   real(dp) :: dt = 0.01_dp
   real(dp) :: t_end = 15.0_dp
   integer  :: dump_interval = 25
   logical  :: electromagnetic = .false.
   logical  :: relativistic = .true.
   character(len=16) :: neutralize_mode = 'local'  ! 'local', 'uniform', 'none'
   logical  :: write_csv = .true.
   character(len=32) :: phenomenon = 'two_stream'

   ! Laser parameters (including propagation angle & launch point)
   character(len=32) :: laser_type = 'none'
   real(dp) :: laser_a0 = 0.0_dp
   real(dp) :: laser_k = 16.0_dp
   real(dp) :: laser_sigma = 0.22_dp
   real(dp) :: laser_w0 = 0.45_dp
   real(dp) :: laser_chirp = 1.5_dp
   real(dp) :: laser_theta_deg = 0.0_dp
   real(dp) :: laser_phi_deg = 0.0_dp
   real(dp) :: laser_origin(3) = [0.25_dp, 0.5_dp, 0.5_dp] ! normalized [0..1] fraction of L
   character(len=8) :: laser_pol = 'y'                     ! 'y', 'z', 'circ'

   ! Species configuration (customizable count, density, coordinate functions)
   integer  :: n_species = 2
   integer  :: sp_npart(MAX_SPECIES) = [4096, 4096, 0, 0]
   real(dp) :: sp_charge(MAX_SPECIES) = [-1.0_dp, -1.0_dp, 1.0_dp, 1.0_dp]
   real(dp) :: sp_mass(MAX_SPECIES)   = [ 1.0_dp,  1.0_dp, 1836.0_dp, 1.0_dp]
   real(dp) :: sp_n0(MAX_SPECIES)     = [ 0.5_dp,  0.5_dp, 1.0_dp, 0.5_dp]
   character(len=128) :: sp_nx_expr(MAX_SPECIES)   = ['1', '1', '1', '1']
   character(len=128) :: sp_ny_expr(MAX_SPECIES)   = ['1', '1', '1', '1']
   character(len=128) :: sp_nz_expr(MAX_SPECIES)   = ['1', '1', '1', '1']
   character(len=128) :: sp_nxyz_expr(MAX_SPECIES) = ['1', '1', '1', '1']
   character(len=128) :: sp_vdx_expr(MAX_SPECIES)  = ['0.22', '-0.22', '0', '0']
   character(len=128) :: sp_vdy_expr(MAX_SPECIES)  = ['0', '0', '0', '0']
   character(len=128) :: sp_vdz_expr(MAX_SPECIES)  = ['0', '0', '0', '0']
   character(len=128) :: sp_vth_expr(MAX_SPECIES)  = ['0.025', '0.025', '0.005', '0.02']
   real(dp) :: perturb_amp = 5.0e-3_dp
   integer  :: perturb_mode(3) = [1, 1, 0]

   namelist /pic_params/ ndim, nx, ny, nz, lx, ly, lz, plasma_density, c_light, &
      dt, t_end, dump_interval, electromagnetic, relativistic, neutralize_mode, &
      write_csv, phenomenon, laser_type, laser_a0, laser_k, laser_sigma, &
      laser_w0, laser_chirp, laser_theta_deg, laser_phi_deg, laser_origin, &
      laser_pol, n_species, sp_npart, sp_charge, sp_mass, sp_n0, &
      sp_nx_expr, sp_ny_expr, sp_nz_expr, sp_nxyz_expr, &
      sp_vdx_expr, sp_vdy_expr, sp_vdz_expr, sp_vth_expr, perturb_amp, perturb_mode

   !--------------------------------------------------------------------------
   ! Runtime Arrays
   !--------------------------------------------------------------------------
   logical :: has_nml
   integer :: npart_total, nsteps, step, u_energy
   real(dp) :: dx, dy, dz, cell_vol, domain_vol, sim_time, e0_total

   integer,  allocatable :: p_species(:)
   real(dp), allocatable :: p_pos(:,:), p_u(:,:), p_q(:), p_m(:)
   real(dp), allocatable :: rho(:,:,:), bg_rho_grid(:,:,:), ne_grid(:,:,:), ni_grid(:,:,:), ke_grid(:,:,:)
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

   if (write_csv) then
      call write_profile_snapshot('pic_density_init.csv', 'pic_laser_init.csv', &
                                  'pic_particle_profile_init.csv', 0.0_dp)
   end if

   nsteps = ceiling(t_end / dt)
   if (write_csv) then
      open(newunit=u_energy, file='pic_energy_dumps.csv', status='replace', action='write')
      write(u_energy, '(a)') 'step,time,ke_electrons,ke_ions,field_e_energy,field_b_energy,total_energy'
   end if

   print '(a,i0,a,i0,a,i0,a,i0,a,i0,a,a)', 'Multi-D PIC | dim=', ndim, 'D | grid=', &
         nx, 'x', ny, 'x', nz, ' | Np=', npart_total, ' | phenomenon=', trim(phenomenon)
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
      call write_profile_snapshot('pic_density_profile.csv', 'pic_laser_profile.csv', &
                                  'pic_particle_profile.csv', sim_time)
      call write_final_phase_and_evd()
   end if

contains

   subroutine apply_phenomenon_preset(name)
      character(len=*), intent(in) :: name
      select case (trim(name))
      case ('weibel')
         electromagnetic = .true.
         n_species = 2
         sp_npart(1:2) = [4096, 4096]
         sp_charge(1:2) = [-1.0_dp, -1.0_dp]
         sp_mass(1:2) = [1.0_dp, 1.0_dp]
         sp_n0(1:2) = [0.5_dp, 0.5_dp]
         sp_vdx_expr(1:2) = ['0.55', '-0.55']
         sp_vth_expr(1:2) = ['0.03', '0.03']
         perturb_mode = [0, 1, 0]
      case ('laser_wakefield')
         electromagnetic = .true.
         laser_type = 'focused_beam'
         laser_a0 = 1.25_dp
         laser_k = 16.0_dp
         laser_sigma = 0.22_dp
         n_species = 2
         sp_npart(1:2) = [8192, 2048]
         sp_charge(1:2) = [-1.0_dp, 1.0_dp]
         sp_mass(1:2) = [1.0_dp, 400.0_dp]
         sp_n0(1:2) = [1.0_dp, 1.0_dp]
         sp_nx_expr(1:2) = ['0.5*(1+tanh((x-0.2*lx)/0.08))', '0.5*(1+tanh((x-0.2*lx)/0.08))']
         sp_vdx_expr(1:2) = ['0', '0']
         sp_vth_expr(1:2) = ['0.02', '0.002']
         neutralize_mode = 'none'
      case default
         electromagnetic = .false.
         n_species = 2
      end select
   end subroutine apply_phenomenon_preset

   subroutine allocate_fields_and_particles()
      npart_total = sum(sp_npart(1:n_species))
      allocate(p_species(npart_total), p_pos(3, npart_total), p_u(3, npart_total), &
               p_q(npart_total), p_m(npart_total))
      allocate(rho(nx, ny, nz), bg_rho_grid(nx, ny, nz), ne_grid(nx, ny, nz), &
               ni_grid(nx, ny, nz), ke_grid(nx, ny, nz))
      allocate(j_curr(3, nx, ny, nz), e_field(3, nx, ny, nz), b_field(3, nx, ny, nz))
      allocate(ek_hat(3, nx, ny, nz), bk_hat(3, nx, ny, nz))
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

   real(dp) function eval_species_density(s, xv, yv, zv)
      integer,  intent(in) :: s
      real(dp), intent(in) :: xv, yv, zv
      real(dp) :: fx, fy, fz, fxyz
      fx   = eval_expr(sp_nx_expr(s),   xv, yv, zv, lx, ly, lz)
      fy   = merge(eval_expr(sp_ny_expr(s), xv, yv, zv, lx, ly, lz), 1.0_dp, ndim >= 2)
      fz   = merge(eval_expr(sp_nz_expr(s), xv, yv, zv, lx, ly, lz), 1.0_dp, ndim == 3)
      fxyz = eval_expr(sp_nxyz_expr(s), xv, yv, zv, lx, ly, lz)
      eval_species_density = max(0.0_dp, sp_n0(s) * plasma_density * fx * fy * fz * fxyz)
   end function eval_species_density

   subroutine initialize_particles()
      integer  :: s, k, idx, ix, iy, iz, tries
      real(dp) :: xc, yc, zc, n_val, n_max, n_mean, u_accept
      real(dp) :: q_macro, m_macro, u_vec(3), vth_loc, phase, g_fac, v2, total_bg_q
      real(dp), allocatable :: sp_grid(:,:,:)

      allocate(sp_grid(nx, ny, nz))
      bg_rho_grid = 0.0_dp
      idx = 0

      do s = 1, n_species
         if (sp_npart(s) <= 0) cycle

         ! Evaluate spatial IC density on grid to find max & integral
         n_max = 0.0_dp
         n_mean = 0.0_dp
         do iz = 1, nz
            zc = (real(iz, dp) - 0.5_dp) * dz
            do iy = 1, ny
               yc = (real(iy, dp) - 0.5_dp) * dy
               do ix = 1, nx
                  xc = (real(ix, dp) - 0.5_dp) * dx
                  n_val = eval_species_density(s, xc, yc, zc)
                  sp_grid(ix, iy, iz) = n_val
                  n_mean = n_mean + n_val
                  if (n_val > n_max) n_max = n_val
               end do
            end do
         end do
         n_mean = n_mean / real(nx * ny * nz, dp)
         if (n_max <= 1.0e-12_dp) then
            sp_grid = sp_n0(s) * plasma_density
            n_mean = sp_n0(s) * plasma_density
            n_max = n_mean
         end if

         if (trim(neutralize_mode) == 'local') then
            bg_rho_grid = bg_rho_grid - sp_charge(s) * sp_grid
         else if (trim(neutralize_mode) == 'uniform') then
            bg_rho_grid = bg_rho_grid - sp_charge(s) * n_mean
         end if

         q_macro = sp_charge(s) * n_mean * domain_vol / real(sp_npart(s), dp)
         m_macro = sp_mass(s)   * n_mean * domain_vol / real(sp_npart(s), dp)

         do k = 1, sp_npart(s)
            idx = idx + 1
            p_species(idx) = s
            p_q(idx) = q_macro
            p_m(idx) = m_macro

            ! Rejection sampling from user spatial density profile
            do tries = 1, 200
               call random_number(xc); xc = xc * lx
               call random_number(yc); yc = merge(yc * ly, 0.5_dp, ndim >= 2)
               call random_number(zc); zc = merge(zc * lz, 0.5_dp, ndim == 3)
               n_val = eval_species_density(s, xc, yc, zc)
               call random_number(u_accept)
               if (u_accept * (n_max * 1.05_dp) <= n_val) exit
            end do

            phase = 2.0_dp * pi * ( &
                    real(perturb_mode(1), dp) * xc / lx + &
                    merge(real(perturb_mode(2), dp) * yc / ly, 0.0_dp, ndim >= 2) + &
                    merge(real(perturb_mode(3), dp) * zc / lz, 0.0_dp, ndim == 3))
            p_pos(1, idx) = modulo(xc + perturb_amp * lx * sin(phase), lx)
            p_pos(2, idx) = yc
            p_pos(3, idx) = zc

            u_vec(1) = eval_expr(sp_vdx_expr(s), p_pos(1, idx), yc, zc, lx, ly, lz)
            u_vec(2) = eval_expr(sp_vdy_expr(s), p_pos(1, idx), yc, zc, lx, ly, lz)
            u_vec(3) = eval_expr(sp_vdz_expr(s), p_pos(1, idx), yc, zc, lx, ly, lz)
            vth_loc  = max(0.0_dp, eval_expr(sp_vth_expr(s), p_pos(1, idx), yc, zc, lx, ly, lz))

            u_vec(1) = u_vec(1) + vth_loc * rand_normal()
            u_vec(2) = u_vec(2) + vth_loc * rand_normal()
            u_vec(3) = u_vec(3) + vth_loc * rand_normal()

            if (relativistic) then
               v2 = min(sum(u_vec * u_vec), 0.99_dp * c_light * c_light)
               g_fac = 1.0_dp / sqrt(1.0_dp - v2 / (c_light * c_light))
               p_u(:, idx) = g_fac * u_vec
            else
               p_u(:, idx) = u_vec
            end if
         end do
      end do

      total_bg_q = sum(bg_rho_grid)
      deallocate(sp_grid)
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

      rho = bg_rho_grid
      ne_grid = 0.0_dp; ni_grid = 0.0_dp; ke_grid = 0.0_dp; j_curr = 0.0_dp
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

               e_par = -iu * kd_vec * (rho_k(ix, iy, iz) / k2)
               if (.not. step_em) then
                  ek_hat(:, ix, iy, iz) = e_par
                  bk_hat(:, ix, iy, iz) = (0.0_dp, 0.0_dp)
               else
                  kdotj = (k_vec(1)*j_k(1, ix, iy, iz) + k_vec(2)*j_k(2, ix, iy, iz) + &
                           k_vec(3)*j_k(3, ix, iy, iz)) / k2
                  j_perp = j_k(:, ix, iy, iz) - k_vec * kdotj
                  kmag = sqrt(k2); om = c_light * kmag
                  cos_o = cos(om * dt); sin_o = sin(om * dt)

                  e_old = ek_hat(:, ix, iy, iz) - e_par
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
         work = ek_hat(comp, :, :, :); call fft_3d(work, nx, ny, nz, -1); e_field(comp, :, :, :) = real(work, dp)
         work = bk_hat(comp, :, :, :); call fft_3d(work, nx, ny, nz, -1); b_field(comp, :, :, :) = real(work, dp)
      end do
      deallocate(rho_k, j_k, work)
   end subroutine solve_fields

   subroutine k_axis(idx, n, length, k_val, k_deriv)
      integer,  intent(in)  :: idx, n
      real(dp), intent(in)  :: length
      real(dp), intent(out) :: k_val, k_deriv
      integer :: m
      if (n <= 1) then
         k_val = 0.0_dp; k_deriv = 0.0_dp; return
      end if
      m = idx - 1
      if (m > n / 2) m = m - n
      k_val = 2.0_dp * pi * real(m, dp) / length
      k_deriv = merge(0.0_dp, k_val, idx - 1 == n / 2)
   end subroutine k_axis

   pure function cross_c(a, b) result(res)
      complex(dp), intent(in) :: a(3), b(3)
      complex(dp) :: res(3)
      res = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
   end function cross_c

   subroutine eval_laser_field(pos, t_now, el, bl)
      real(dp), intent(in)  :: pos(3), t_now
      real(dp), intent(out) :: el(3), bl(3)
      real(dp) :: th, ph, k_dir(3), e1(3), e2(3), x0(3), rel(3)
      real(dp) :: s_long, r_perp2, s_shift, omega_l, amp, env, phase, e_t1, e_t2

      el = 0.0_dp; bl = 0.0_dp
      if (trim(laser_type) == 'none' .or. laser_a0 <= 0.0_dp) return

      th = laser_theta_deg * pi / 180.0_dp
      ph = merge(laser_phi_deg * pi / 180.0_dp, 0.0_dp, ndim == 3)
      if (ndim == 1) then
         k_dir = [sign(1.0_dp, cos(th)), 0.0_dp, 0.0_dp]
         e1 = [0.0_dp, 1.0_dp, 0.0_dp]
         e2 = [0.0_dp, 0.0_dp, 1.0_dp]
      else
         k_dir = [cos(th)*cos(ph), sin(th)*cos(ph), sin(ph)]
         e1 = [-sin(th), cos(th), 0.0_dp]
         e2 = cross_r(k_dir, e1)
      end if

      x0 = [laser_origin(1) * lx, merge(laser_origin(2) * ly, 0.5_dp, ndim >= 2), &
            merge(laser_origin(3) * lz, 0.5_dp, ndim == 3)]
      rel = [pos(1) - x0(1), merge(pos(2) - x0(2), 0.0_dp, ndim >= 2), &
             merge(pos(3) - x0(3), 0.0_dp, ndim == 3)]

      s_long  = sum(rel * k_dir)
      r_perp2 = max(0.0_dp, sum(rel * rel) - s_long * s_long)
      s_shift = s_long - c_light * t_now
      omega_l = c_light * laser_k
      amp = laser_a0 * c_light * omega_l

      e_t1 = 0.0_dp; e_t2 = 0.0_dp
      select case (trim(laser_type))
      case ('gaussian_cw')
         env = 1.0_dp; phase = laser_k * s_shift
         e_t1 = amp * sin(phase); e_t2 = amp * cos(phase)
      case ('gaussian_pulse')
         env = exp(-0.5_dp * (s_shift / max(laser_sigma, 1.0e-3_dp))**2)
         phase = laser_k * s_shift
         e_t1 = amp * env * sin(phase); e_t2 = amp * env * cos(phase)
      case ('chirped_pulse')
         env = exp(-0.5_dp * (s_shift / max(laser_sigma, 1.0e-3_dp))**2)
         phase = laser_k * s_shift + laser_chirp * s_shift * s_shift
         e_t1 = amp * env * sin(phase); e_t2 = amp * env * cos(phase)
      case ('standing_beat')
         e_t1 = amp * cos(laser_k * s_long) * sin(-omega_l * t_now)
         e_t2 = amp * sin(laser_k * s_long) * cos(-omega_l * t_now)
         el = e_t1 * e1
         bl = (e_t2 / c_light) * cross_r(k_dir, e1)
         return
      case ('focused_beam')
         env = exp(-0.5_dp * (s_shift / max(laser_sigma, 1.0e-3_dp))**2) * &
               exp(-r_perp2 / max(laser_w0 * laser_w0, 1.0e-4_dp))
         phase = laser_k * s_shift
         e_t1 = amp * env * sin(phase); e_t2 = amp * env * cos(phase)
      case default
         return
      end select

      select case (trim(laser_pol))
      case ('z')
         el = e_t1 * e2
      case ('circ')
         el = 0.70710678_dp * (e_t1 * e1 + e_t2 * e2)
      case default
         el = e_t1 * e1
      end select
      bl = cross_r(k_dir, el) / c_light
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
         e_loc = e_loc + el; b_loc = b_loc + bl

         qm = p_q(p) / p_m(p)
         u_minus = p_u(:, p) + 0.5_dp * qm * dt * e_loc
         g_fac = merge(sqrt(1.0_dp + sum(u_minus**2) / (c_light * c_light)), 1.0_dp, relativistic)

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
      res = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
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
         if (p_q(p) < 0.0_dp) then; ke_e = ke_e + ke_p; else; ke_i = ke_i + ke_p; end if
      end do

      fe_e = 0.5_dp * sum(e_field**2) * cell_vol
      fe_b = 0.5_dp * (c_light * c_light) * sum(b_field**2) * cell_vol
      tot  = ke_e + ke_i + fe_e + fe_b
      if (record_e0) e0_total = tot

      print '(a,i5,a,f6.2,a,es10.3,a,es10.3,a,es10.3,a,es10.3)', &
            'step=', curr_step, ' t=', curr_t, ' KE_e=', ke_e, ' FE_E=', fe_e, ' FE_B=', fe_b, ' Etot=', tot

      if (write_csv) then
         write(u_energy, '(i0,",",es15.8,",",es15.8,",",es15.8,",",es15.8,",",es15.8,",",es15.8)') &
               curr_step, curr_t, ke_e, ke_i, fe_e, fe_b, tot
      end if
   end subroutine dump_diagnostics

   subroutine write_profile_snapshot(dens_file, laser_file, part_file, t_snap)
      character(len=*), intent(in) :: dens_file, laser_file, part_file
      real(dp), intent(in) :: t_snap
      integer :: u, ix, iy, iz, p, b, s
      real(dp) :: x_c, y_c, z_c, emag, bmag, e_dens, el(3), bl(3)
      real(dp) :: hist_x(PROF_BINS, MAX_SPECIES)

      open(newunit=u, file=dens_file, status='replace', action='write')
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

      open(newunit=u, file=laser_file, status='replace', action='write')
      write(u, '(a)') 'ix,iy,iz,x,y,z,EL_x,EL_y,EL_z,EL_mag'
      do iz = 1, nz
         z_c = (real(iz, dp) - 0.5_dp) * dz
         do iy = 1, ny
            y_c = (real(iy, dp) - 0.5_dp) * dy
            do ix = 1, nx
               x_c = (real(ix, dp) - 0.5_dp) * dx
               call eval_laser_field([x_c, y_c, z_c], t_snap, el, bl)
               write(u, '(i0,",",i0,",",i0,7(",",es14.6))') ix, iy, iz, x_c, y_c, z_c, &
                     el(1), el(2), el(3), sqrt(sum(el**2))
            end do
         end do
      end do
      close(u)

      hist_x = 0.0_dp
      do p = 1, npart_total
         b = min(PROF_BINS, max(1, int(p_pos(1, p) / lx * PROF_BINS) + 1))
         s = p_species(p)
         hist_x(b, s) = hist_x(b, s) + 1.0_dp
      end do
      open(newunit=u, file=part_file, status='replace', action='write')
      write(u, '(a)') 'bin,x,sp1_count,sp2_count,sp3_count,sp4_count'
      do b = 1, PROF_BINS
         x_c = (real(b, dp) - 0.5_dp) / real(PROF_BINS, dp) * lx
         write(u, '(i0,5(",",es14.6))') b, x_c, hist_x(b, 1), hist_x(b, 2), hist_x(b, 3), hist_x(b, 4)
      end do
      close(u)
   end subroutine write_profile_snapshot

   subroutine write_final_phase_and_evd()
      integer :: u, ix, iy, iz, p
      real(dp) :: emag, u2, g_fac, v_vec(3)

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
   end subroutine write_final_phase_and_evd

end program pic_nd
