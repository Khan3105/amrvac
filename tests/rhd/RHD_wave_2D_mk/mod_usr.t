!> Linear RHD wave (Moens et al. 2022, Sect. 4.5), ported to the amrvac3.3 branch
!> (mod_hd + hd_radiation_fld, EoS via eos%, units set before hd_activate).
!> 1D: wave along x, driven where x < lambda
!> 2D: wave along the diagonal, driven where x + y < lambda (diagonal-copy boundaries)
module mod_usr

  use mod_hd
  use mod_eos, only: eos
  use mod_fld

  implicit none

  ! input (cgs, from &wave_list)
  double precision :: rho0, eg0, tau_wave, ampl, kappa0

  ! derived, cgs
  double precision :: p0_cgs, a0_cgs, ca_cgs, wvl_cgs

  ! derived, code units
  double precision :: rho0_n, p0_n, eg0_n, T0_n, Er0_n
  double precision :: omega, wavenumber
  double precision :: A_rho, A_v, A_p, A_e

contains

  subroutine usr_init()

    {^IFONED call set_coordinate_system("Cartesian_1D")}
    {^IFTWOD call set_coordinate_system("Cartesian_2D")}
    {^IFTHREED call set_coordinate_system("Cartesian_3D")}

    ! Independent units must be set BEFORE hd_activate, which derives
    ! unit_pressure, unit_temperature, arad_norm, c_norm, ... from them.
    call params_read(par_files)
    unit_density  = rho0       ! -> rho0 = 1 in code units
    unit_velocity = a0_cgs     ! isothermal sound speed -> p0 = 1 in code units
    unit_length   = wvl_cgs    ! one wavelength -> x in units of lambda

    usr_set_parameters => initglobaldata_usr
    usr_init_one_grid  => initial_conditions
    usr_internal_bc    => Initialize_Wave
    {^IFTWOD usr_special_bc => diagonal_bc}

    call hd_activate()

  end subroutine usr_init


  !> Read &wave_list (cgs) and derive the cgs quantities needed for the units
  subroutine params_read(files)
    use mod_global_parameters, only: unitpar
    character(len=*), intent(in) :: files(:)
    integer :: n

    namelist /wave_list/ rho0, eg0, tau_wave, ampl, kappa0

    kappa0 = 0.4d0
    do n = 1, size(files)
       open(unitpar, file=trim(files(n)), status="old")
       rewind(unitpar)
       read(unitpar, wave_list, end=113)
113    close(unitpar)
    end do

    ! eos%gamma is not set yet at this point, so read gamma from the same value
    ! you put in &eos_list (5/3 here); checked against eos%gamma later.
    p0_cgs  = eg0*(5.d0/3.d0 - 1.d0)
    a0_cgs  = dsqrt(p0_cgs/rho0)                 ! isothermal sound speed
    ca_cgs  = dsqrt(5.d0/3.d0*p0_cgs/rho0)       ! adiabatic sound speed
    wvl_cgs = tau_wave/(rho0*kappa0)             ! tau_wave across one wavelength

  end subroutine params_read


  !> Called after hd_activate: all units and EoS constants are known now
  subroutine initglobaldata_usr
    use mod_global_parameters

    if (abs(eos%gamma - 5.d0/3.d0) > 1.d-6) &
         call mpistop('mod_usr assumes gamma = 5/3 in params_read: update both')
    if (abs(fld_kappa0 - kappa0) > 1.d-12*kappa0) &
         call mpistop('kappa0 in &wave_list must equal fld_kappa0 in &fld_list')

    ! background in code units, gas and radiation in equilibrium
    rho0_n = rho0/unit_density
    p0_n   = p0_cgs/unit_pressure
    eg0_n  = eg0/unit_pressure
    T0_n   = p0_n/(rho0_n*RR)
    Er0_n  = arad_norm*T0_n**4

    ! wave: lambda = 1, phase speed = isothermal sound speed (= 1 in code units)
    wavenumber = 2.d0*dpi
    omega      = 2.d0*dpi*(a0_cgs/unit_velocity)

    A_rho = ampl*rho0_n
    A_v   = omega/(wavenumber*rho0_n)*A_rho
    A_p   = omega**2/wavenumber**2*A_rho
    A_e   = p0_n/(rho0_n*(eos%gamma - 1.d0))*A_rho

    if (mype == 0) then
      print*, '==== RHD wave ======================================'
      print*, 'unit_length (cm)   ', unit_length
      print*, 'unit_density       ', unit_density
      print*, 'unit_pressure      ', unit_pressure
      print*, 'unit_temperature   ', unit_temperature
      print*, 'unit_time          ', unit_time
      print*, 'T0 (K)             ', T0_n*unit_temperature
      print*, 'E0 (cgs)           ', Er0_n*unit_pressure, '  (paper: 17340)'
      print*, 'r  = E/(4 gamma e) ', Er0_n/(4.d0*eos%gamma*eg0_n)
      print*, 'Bo = 4 gamma ca e/(cE)', 4.d0*eos%gamma*ca_cgs*eg0/(const_c*Er0_n*unit_pressure)
      print*, 'omega, k (code)    ', omega, wavenumber
      print*, 'A_rho, A_v, A_e    ', A_rho, A_v, A_e
      print*, '===================================================='
    endif

  end subroutine initglobaldata_usr


  subroutine initial_conditions(ixI^L, ixO^L, w, x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L
    double precision, intent(in)    :: x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)

    w(ixI^S, rho_)   = rho0_n
    w(ixI^S, mom(:)) = 0.d0
    w(ixI^S, e_)     = eg0_n
    w(ixI^S, r_e)    = Er0_n

  end subroutine initial_conditions


  subroutine Initialize_Wave(level,qt,qdt,ixI^L,ixO^L,w,x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L,ixO^L,level
    double precision, intent(in)    :: qt, qdt
    double precision, intent(inout) :: w(ixI^S,1:nw)
    double precision, intent(in)    :: x(ixI^S,1:ndim)

    double precision :: press(ixI^S), phase(ixI^S), xdrive(ixI^S)

    ! use qt (time of the current stage), not global_time: with a two-stage
    ! scheme global_time stays at the start of the step
    {^IFONED
    xdrive(ixI^S) = x(ixI^S,1)
    phase(ixI^S)  = wavenumber*x(ixI^S,1) - omega*qt
    }
    {^IFTWOD
    xdrive(ixI^S) = x(ixI^S,1) + x(ixI^S,2)
    phase(ixI^S)  = wavenumber*(x(ixI^S,1) + x(ixI^S,2))/dsqrt(2.d0) - omega*qt
    }
    {^IFTHREED
    xdrive(ixI^S) = x(ixI^S,1)
    phase(ixI^S)  = wavenumber*x(ixI^S,1) - omega*qt
    }

    where (xdrive(ixI^S) .lt. one)
      w(ixI^S, rho_) = rho0_n + A_rho*dsin(phase(ixI^S))
      {^IFONED
      w(ixI^S, mom(1)) = w(ixI^S, rho_)*A_v*dsin(phase(ixI^S))
      }
      {^IFTWOD
      w(ixI^S, mom(1)) = w(ixI^S, rho_)*A_v*dsin(phase(ixI^S))/dsqrt(2.d0)
      w(ixI^S, mom(2)) = w(ixI^S, mom(1))
      }
      {^IFTHREED
      w(ixI^S, mom(1)) = w(ixI^S, rho_)*A_v*dsin(phase(ixI^S))
      w(ixI^S, mom(2)) = zero
      w(ixI^S, mom(3)) = zero
      }
      w(ixI^S, e_)   = eg0_n + A_e*dsin(phase(ixI^S))

      press(ixI^S)   = p0_n + A_p*dsin(phase(ixI^S))
      w(ixI^S, r_e)  = arad_norm*(press(ixI^S)/(w(ixI^S, rho_)*RR))**4
    endwhere

  end subroutine Initialize_Wave

  {^IFTWOD
  !> Diagonal-copy boundaries (Moens+22, Sect. 4.5); requires dx = dy
  subroutine diagonal_bc(qdt,qt,ixI^L,ixO^L,iB,w,x)
    use mod_global_parameters
    integer, intent(in)             :: ixI^L, ixO^L, iB
    double precision, intent(in)    :: qdt, qt, x(ixI^S,1:ndim)
    double precision, intent(inout) :: w(ixI^S,1:nw)
    integer :: i1, i2

    select case (iB)
    case (1)   ! left: bottom-right neighbour
      do i1 = ixOmax1, ixOmin1, -1
        do i2 = ixOmin2, ixOmax2
          w(i1,i2,:) = w(i1+1, max(i2-1,ixImin2), :)
        end do
      end do
    case (2)   ! right: top-left neighbour
      do i1 = ixOmin1, ixOmax1
        do i2 = ixOmin2, ixOmax2
          w(i1,i2,:) = w(i1-1, min(i2+1,ixImax2), :)
        end do
      end do
    case (3)   ! bottom: top-left neighbour
      do i2 = ixOmax2, ixOmin2, -1
        do i1 = ixOmin1, ixOmax1
          w(i1,i2,:) = w(max(i1-1,ixImin1), i2+1, :)
        end do
      end do
    case (4)   ! top: bottom-right neighbour
      do i2 = ixOmin2, ixOmax2
        do i1 = ixOmin1, ixOmax1
          w(i1,i2,:) = w(min(i1+1,ixImax1), i2-1, :)
        end do
      end do
    case default
      call mpistop('diagonal_bc: unexpected boundary')
    end select

  end subroutine diagonal_bc
  }

end module mod_usr
