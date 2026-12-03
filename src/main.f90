program siren
use kind, only : rk, ik
use xs, only : XSLibrary, XSMaterial, xs_read_library, xs_cleanup
use input, only : input_read, input_cleanup, &
  xslib_fname, transient_fname, &
  refine, nx, dx, mat_map, mat_map_name, pnorder, &
  boundary_left, boundary_right, &
  k_tol, phi_tol, max_iter, analytic_reference, energy_solver_opt, &
  high_low, force_consistent_diffusion, calc_type, albedo_coeff
use geometry, only : geometry_uniform_refinement, geometry_summary
use diffusion, only : diffusion_power_iteration
use diffusion_block, only : diffusion_block_power_iteration
use transport, only : transport_power_iteration
use transport_block, only : transport_block_power_iteration
use transport_bigblock, only : transport_bigblock_power_iteration
use output, only : output_open_file, output_close_file, output_write, &
  output_flux_csv, output_power_csv, output_phi_csv, output_transportxs_csv, &
  output_matmap_csv, output_file_unit, &
  output_angular_left_csv, output_angular_right_csv
use power, only : power_calculate
use analytic, only : analytic_error
use exception_handler, only : exception_fatal, exception_summary
use timer, only : timer_init, timer_start, timer_stop, timer_summary
use fileio, only : fileio_open_read
use material, only : material_idx_from_name
use transient, only : transient_read, transient_summary, transient_solve, transient_cleanup
use delayed_neutron_data, only : DelayedNeutronData
use transient_mms, only : transient_mms_init, transient_mms_cleanup
use omp_lib, only : omp_get_num_threads
implicit none

integer, parameter :: input_file_unit = 15
integer :: ios
integer :: nthread

integer(ik) :: i
character(1024) :: input_fname
character(1024) :: fname_stub, &
  fname_flux, fname_phi, fname_power, fname_transportxs, fname_out, &
  fname_analytic, fname_matmap, fname_angular_left, fname_angular_right
character(10240) :: line
type(XSLibrary) :: xs

real(rk) :: keff
real(rk), allocatable :: sigma_tr(:,:,:) ! (nx, ngroup, pnorder+1)
real(rk), allocatable :: phi(:,:,:) ! (nx, ngroup, pnorder+1)
real(rk), allocatable :: power(:)

logical :: is_transient
type(DelayedNeutronData) :: kindat

character(len=:), allocatable :: mat_name_list(:)

if (command_argument_count() == 0) then
  stop 'missing input filename'
endif

call timer_init()

input_fname = ''
call get_command_argument(1, input_fname)

i = index(trim(adjustl(input_fname)), '.', back=.true.)
i = i - 1
fname_stub = input_fname(:i)
fname_out = trim(adjustl(fname_stub)) // '.out'
fname_flux = trim(adjustl(fname_stub)) // '_flux.csv'
fname_phi = trim(adjustl(fname_stub)) // '_phi.csv'
fname_power = trim(adjustl(fname_stub)) // '_power.csv'
fname_transportxs = trim(adjustl(fname_stub)) // '_transportxs.csv'
fname_analytic = trim(adjustl(fname_stub)) // '_analytic.csv'
fname_matmap = trim(adjustl(fname_stub)) // '_matmap.csv'
fname_angular_left = trim(adjustl(fname_stub)) // '_angular_left.csv'
fname_angular_right = trim(adjustl(fname_stub)) // '_angular_right.csv'

call output_open_file(trim(adjustl(fname_out)))

!$omp parallel
nthread = omp_get_num_threads()
!$omp end parallel

call output_write('begin SIREN')
call output_write('input file: ' // trim(adjustl(input_fname)))
write(line, '(a,i0,a)') 'Using ', nthread, ' thread(s).'
call output_write(line)
call output_write('')

write(output_file_unit, '(a)') '=== INPUT ECHO (BEGIN) ==='
call fileio_open_read(input_fname, input_file_unit)
do
  line = ''
  read(input_file_unit, '(a)', iostat=ios) line
  if (ios /= 0) then
    exit
  endif
  write(output_file_unit, '(a)') trim(line)
enddo
close(input_file_unit)
write(output_file_unit, '(a)') '=== INPUT ECHO (END) ==='
write(output_file_unit, *)

call timer_start('input_read')
call input_read(input_fname)
call timer_stop('input_read')

call timer_start('xs_read')
call xs_read_library(xslib_fname, xs)
call timer_stop('xs_read')

is_transient = (transient_fname /= '')
if (is_transient) then

  call transient_read(transient_fname, kindat)
  call transient_summary(kindat)

  if (kindat%reference == 'mms') then
    call transient_mms_init(xs, kindat)
  endif

  if (kindat%ng /= xs%ngroup) then
    call exception_fatal('Inconsistent number of energy groups in ' &
      // 'transient and cross section data.')
  endif
  if (pnorder /= 0) then
    call exception_fatal('Transient calculations are only supported ' &
      // 'for diffusion (pnorder=0).')
  endif
endif

! translate from the strings in the input file
! this has to be done after the xslib is read so that we
! know the correct indices
call material_idx_from_name(nx, xs, mat_map_name, mat_map)

if ((pnorder /= 0) .and. (xs%nmoment /= 1) .and. (xs%ngroup > 1) .and. (trim(adjustl(energy_solver_opt)) /= 'block')) then
  call exception_fatal(&
    'The onegroup PN solver is unstable for true anisotropic scattering. ' // &
    'You must use "energy_solver_opt block"')
endif

call output_write('(before refinement)')
call geometry_summary(nx, dx, mat_map)

if (refine > 0) then
  call timer_start('refinement')
  do i = 1,refine
    call geometry_uniform_refinement(nx, dx, mat_map)
  enddo
  call output_write('(after refinement)')
  call geometry_summary(nx, dx, mat_map)
  call timer_stop('refinement')
endif

call timer_start('solver')
allocate(phi(nx, xs%ngroup, pnorder+1))
if (pnorder == 0) then
  if (force_consistent_diffusion) then
    do i = 1,xs%niso
      xs%mat(i)%diffusion = 1.0_rk / (3.0_rk * xs%mat(i)%sigma_t)
    enddo ! i = 1,xs%nsio
  endif
  select case (energy_solver_opt)
    case ('block')
      call diffusion_block_power_iteration( &
        nx, dx, mat_map, xs, boundary_left, boundary_right, albedo_coeff, &
        k_tol, phi_tol, max_iter, keff, phi(:,:,1))
    case ('onegroup')
      call diffusion_power_iteration( &
        nx, dx, mat_map, xs, boundary_left, boundary_right, albedo_coeff, &
        k_tol, phi_tol, max_iter, keff, phi(:,:,1))
    case default
      call exception_fatal('unknown energy_solver_opt: ' // trim(adjustl(energy_solver_opt)))
  endselect
else
  allocate(sigma_tr(nx, xs%ngroup, pnorder+1))
  select case (energy_solver_opt)
    case ('bigblock')
      call transport_bigblock_power_iteration( &
        nx, dx, mat_map, xs, boundary_left, boundary_right, albedo_coeff, &
        calc_type, k_tol, phi_tol, max_iter, pnorder, keff, sigma_tr, phi)
    case ('block')
      call transport_block_power_iteration( &
        nx, dx, mat_map, xs, boundary_left, boundary_right, albedo_coeff, &
        calc_type, k_tol, phi_tol, max_iter, pnorder, keff, sigma_tr, phi)
      if (high_low) then
        call diffusion_power_iteration( &
          nx, dx, mat_map, xs, boundary_left, boundary_right, albedo_coeff, &
          k_tol, phi_tol, max_iter, keff, phi(:,:,1), &
          transportxs = sigma_tr(:,:,2))
      endif
    case ('onegroup')
      call transport_power_iteration(&
        nx, dx, mat_map, xs, boundary_left, boundary_right, albedo_coeff, &
        k_tol, phi_tol, max_iter, pnorder, keff, sigma_tr, phi)
    case default
      call exception_fatal('unknown energy_solver_opt: ' // trim(adjustl(energy_solver_opt)))
  endselect
endif
call timer_stop('solver')

write(line, '(a,f22.20)') 'keff = ', keff
call output_write(line)
call output_write('')

if (is_transient) then
  call timer_start('transient')
  call transient_solve(fname_stub, &
    nx, dx, mat_map, xs, kindat, boundary_left, boundary_right, albedo_coeff, &
    phi_tol, max_iter, keff, phi(:,:,1))
  call timer_stop('transient')
endif

if (analytic_reference /= 'none') then
  call analytic_error(analytic_reference, fname_analytic, &
    nx, xs%ngroup, pnorder, xs, dx, phi, keff)
endif

call timer_start('output')
call output_write('writing ' // trim(adjustl(fname_flux)))
call output_flux_csv(trim(adjustl(fname_flux)), nx, xs%ngroup, dx, phi(:,:,1))

call output_write('writing ' // trim(adjustl(fname_phi)))
call output_phi_csv(trim(adjustl(fname_phi)), nx, xs%ngroup, pnorder, dx, phi)

call output_write('writing ' // trim(adjustl(fname_power)))
allocate(power(nx))
call power_calculate(nx, mat_map, xs, phi(:,:,1), power)
call output_power_csv(trim(adjustl(fname_power)), nx, dx, power)

if (allocated(sigma_tr)) then
  call output_write('writing ' // trim(adjustl(fname_transportxs)))
  call output_transportxs_csv( &
    trim(adjustl(fname_transportxs)), nx, xs%ngroup, pnorder, dx, sigma_tr)
  deallocate(sigma_tr)
endif

call output_write('writing ' // trim(adjustl(fname_matmap)))
allocate(character(len=len(xs%mat(1)%name)) :: mat_name_list(xs%niso))
do i = 1,xs%niso
  mat_name_list(i) = xs%mat(i)%name
enddo
call output_matmap_csv(trim(adjustl(fname_matmap)), nx, dx, mat_map, xs%niso, mat_name_list)
deallocate(mat_name_list)

if (pnorder /= 0) then
  call output_write('writing ' // trim(adjustl(fname_angular_left)))
  call output_angular_left_csv(fname_angular_left, nx, xs%ngroup, pnorder, dx, phi)
  call output_write('writing ' // trim(adjustl(fname_angular_right)))
  call output_angular_right_csv(fname_angular_right, nx, xs%ngroup, pnorder, dx, phi)
endif

call output_write('')
call timer_stop('output')

call timer_summary()
call exception_summary()

deallocate(power)
deallocate(phi)
if (allocated(sigma_tr)) deallocate(sigma_tr)

call xs_cleanup(xs)
call input_cleanup()
if (is_transient) then
  call transient_cleanup(kindat)
  if (kindat%reference == 'mms') then
    call transient_mms_cleanup()
  endif
endif

call output_write('Normal Termination :)')
call output_write('end SIREN')

call output_close_file()

endprogram siren
