module output
use kind, only : rk, ik
use, intrinsic :: iso_fortran_env, only : stdin=>input_unit, &
                                          stdout=>output_unit, &
                                          stderr=>error_unit
implicit none

private

public :: output_open_file, output_close_file, output_write, &
  output_flux_csv, output_power_csv, output_phi_csv, output_transportxs_csv, &
  output_matmap_csv, output_angular_left_csv, output_angular_right_csv, &
  output_file_unit

integer, parameter :: output_file_unit = 99
integer, parameter, private :: output_list(2) = [ stdout, output_file_unit ]

contains

  subroutine output_open_file(fname)
    use fileio, only : fileio_open_write
    character(*), intent(in) :: fname
    call fileio_open_write(fname, output_file_unit)
  endsubroutine output_open_file

  subroutine output_close_file()
    close(output_file_unit)
  endsubroutine output_close_file

  subroutine output_write(str)
    character(*), intent(in) :: str
    integer :: i
    do i = 1,size(output_list)
      write(output_list(i), '(a)') trim(adjustl(str))
    enddo ! i = 1,size(output_list)
  endsubroutine output_write

  subroutine output_flux_csv(fname, nx, ng, dx, flux)
    use fileio, only : fileio_open_write
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx, ng
    real(rk), intent(in) :: dx(:) ! (nx)
    real(rk), intent(in) :: flux(:,:) ! (nx,ng)

    integer, parameter :: iounit = 17

    integer(ik) :: i, g
    real(rk) :: xx

    call fileio_open_write(fname, iounit)

    write(iounit, '(a)', advance='no') 'x [cm]'
    do g = 1,ng
      write(iounit, '(a,a,i0)', advance='no') ',', 'flux_g', g
    enddo
    write(iounit,*)

    xx = 0d0
    do i = 1,nx
      write(iounit, '(es23.16)', advance='no') xx + 0.5d0*dx(i) ! cell center
      do g = 1,ng
        write(iounit, '(a,es23.16)', advance='no') ',', flux(i,g)
      enddo
      write(iounit,*)
      xx = xx + dx(i)
    enddo

    close(iounit)
  endsubroutine output_flux_csv

  subroutine output_power_csv(fname, nx, dx, power)
    use fileio, only : fileio_open_write
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx
    real(rk), intent(in) :: dx(:) ! (nx)
    real(rk), intent(in) :: power(:) ! (nx)

    integer, parameter :: iounit = 17

    integer(ik) :: i
    real(rk) :: xx

    call fileio_open_write(fname, iounit)

    write(iounit, '(a)') 'x [cm], power'
    xx = 0d0
    do i = 1,nx
      write(iounit, '(es23.16,",",es23.16)') xx + 0.5d0*dx(i), power(i)
      xx = xx + dx(i)
    enddo

    close(iounit)
  endsubroutine output_power_csv

  subroutine output_phi_csv(fname, nx, ngroup, pnorder, dx, phi)
    use fileio, only : fileio_open_write
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx
    integer(ik), intent(in) :: ngroup
    integer(ik), intent(in) :: pnorder
    real(rk), intent(in) :: dx(:) ! (nx)
    real(rk), intent(in) :: phi(:,:,:) ! (nx,ngroup,pnorder+1)

    integer, parameter :: iounit = 17

    integer(ik) :: i, g, n
    real(rk) :: xx

    call fileio_open_write(fname, iounit)

    write(iounit, '(a)', advance='no') 'x [cm]'
    do n = 1,pnorder+1
      do g = 1,ngroup
        write(iounit, '(a,a,i0,a,i0)', advance='no') ',', 'phi_n', n-1, '_g', g
      enddo
    enddo
    write(iounit,*)

    xx = 0d0
    do i = 1,nx
      write(iounit, '(es23.16)', advance='no') xx + 0.5d0*dx(i) ! cell center
      do n = 1,pnorder+1
        do g = 1,ngroup
          write(iounit, '(a,es23.16)', advance='no') ',', phi(i,g,n)
        enddo
      enddo
      write(iounit,*)
      xx = xx + dx(i)
    enddo

    close(iounit)
  endsubroutine output_phi_csv

  subroutine output_transportxs_csv(fname, nx, ngroup, pnorder, dx, sigma_tr)
    use fileio, only : fileio_open_write
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx
    integer(ik), intent(in) :: ngroup
    integer(ik), intent(in) :: pnorder
    real(rk), intent(in) :: dx(:) ! (nx)
    real(rk), intent(in) :: sigma_tr(:,:,:) ! (nx,ngroup,pnorder+1)

    integer, parameter :: iounit = 17

    integer(ik) :: i, g, n
    real(rk) :: xx

    call fileio_open_write(fname, iounit)

    write(iounit, '(a)', advance='no') 'x [cm]'
    do n = 1,pnorder+1
      do g = 1,ngroup
        write(iounit, '(a,a,i0,a,i0)', advance='no') ',', 'sigma_tr_n', n-1, '_g', g
      enddo
    enddo
    write(iounit,*)

    xx = 0d0
    do i = 1,nx
      write(iounit, '(es23.16)', advance='no') xx + 0.5d0*dx(i) ! cell center
      do n = 1,pnorder+1
        do g = 1,ngroup
          write(iounit, '(a,es23.16)', advance='no') ',', sigma_tr(i,g,n)
        enddo
      enddo
      write(iounit,*)
      xx = xx + dx(i)
    enddo

    close(iounit)
  endsubroutine output_transportxs_csv

  subroutine output_matmap_csv(fname, nx, dx, mat_map, niso, xsname)
    use fileio, only : fileio_open_write
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx
    real(rk), intent(in) :: dx(:) ! (nx)
    integer(ik), intent(in) :: mat_map(:) ! (nx)
    integer(ik), intent(in) :: niso
    character(*), intent(in) :: xsname(:) ! niso

    integer, parameter :: iounit = 17

    integer(ik) :: i
    real(rk) :: xlo, xhi

    call fileio_open_write(fname, iounit)

    write(iounit, '(a,i0)') 'niso ', niso
    do i = 1,niso
      write(iounit, '(a)') trim(adjustl(xsname(i)))
    enddo

    write(iounit, '(a)') 'xstart [cm] , xend [cm] , matid'
    xlo = 0d0
    do i = 1,nx
      xhi = xlo + dx(i)
      write(iounit, '(es23.16," , ",es23.16," , ",i0)') xlo, xhi, mat_map(i)
      xlo = xhi
    enddo

    close(iounit)
  endsubroutine output_matmap_csv

  subroutine output_angular_left_csv(fname, nx, ngroup, pnorder, dx, phi)
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx, ngroup, pnorder
    real(rk), intent(in) :: dx(:) ! (nx)
    real(rk), intent(in) :: phi(:,:,:) ! (nx,ngroup,pnorder+1)
    call output_angular_csv('left', fname, nx, ngroup, pnorder, dx, phi)
  endsubroutine output_angular_left_csv

  subroutine output_angular_right_csv(fname, nx, ngroup, pnorder, dx, phi)
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx, ngroup, pnorder
    real(rk), intent(in) :: dx(:) ! (nx)
    real(rk), intent(in) :: phi(:,:,:) ! (nx,ngroup,pnorder+1)
    call output_angular_csv('right', fname, nx, ngroup, pnorder, dx, phi)
  endsubroutine output_angular_right_csv

  subroutine output_angular_csv(edge, fname, nx, ngroup, pnorder, dx, phi)
    use fileio, only : fileio_open_write
    use legendre, only : legendre_eval
    use exception_handler, only : 
    character(*), intent(in) :: edge
    character(*), intent(in) :: fname
    integer(ik), intent(in) :: nx, ngroup, pnorder
    real(rk), intent(in) :: dx(:) ! (nx)
    real(rk), intent(in) :: phi(:,:,:) ! (nx,ngroup,pnorder+1)

    integer(ik) :: i, g, n, idxn
    real(rk) :: xmu, xflux

    real(rk), allocatable :: phi_edge(:,:) ! (ngroup,pnorder+1)

    integer(ik), parameter :: nmu = 1024_ik
    real(rk), parameter :: dmu = 2.0_rk / (nmu-1_ik)

    integer, parameter :: iounit = 17

    allocate(phi_edge(ngroup,pnorder+1))
    phi_edge = 0.0_rk
    do n = 1,pnorder+1
      do g = 1,ngroup
        select case (edge)
          case ('left')
            phi_edge(g,n) = &
              -(phi(2,g,n)-phi(1,g,n)) * dx(1) / (dx(1) + dx(2)) + phi(1,g,n)
          case ('right')
            phi_edge(g,n) = &
              (phi(nx-1,g,n)-phi(nx,g,n)) * dx(nx) / (dx(nx) + dx(nx-1)) + phi(nx,g,n)
          case default
            stop 'UNKNOWN EDGE TYPE output_angular_csv'
        endselect
      enddo ! g = 1,ngroup
    enddo ! n = 1,pnorder+1

    ! normalization
    phi_edge = phi_edge / sum(phi_edge(1,:))

    call fileio_open_write(fname, iounit)

    write(iounit, '(a)', advance='no') 'mu'
    do g = 1,ngroup
      write(iounit, '(a,a,i0)', advance='no') ',', 'flux_g', g
    enddo ! g = 1,ngroup
    write(iounit,*)

    do i = 1,nmu
      xmu = (i-1)*dmu - 1.0_rk
      write(iounit,'(es23.16)', advance='no') xmu
      do g = 1,ngroup
        xflux = 0.0_rk
        do n = 1,pnorder+1
          idxn = n-1
          xflux = xflux + (2*idxn+1) * legendre_eval(idxn, xmu) * phi_edge(g,n)
        enddo ! n = 1,pnorder+1
        write(iounit, '(a,es23.16)', advance='no') ',', xflux
      enddo ! g = 1,ngroup
      write(iounit, *)
    enddo ! i = 1,nmu

    close(iounit)
    deallocate(phi_edge)
  endsubroutine output_angular_csv

endmodule output
