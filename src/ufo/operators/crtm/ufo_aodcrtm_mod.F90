! (C) Copyright 2017-2018 UCAR
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.

!> Fortran module to handle aod observations

module ufo_aodcrtm_mod

 use fckit_configuration_module, only: fckit_configuration
 use, intrinsic :: iso_c_binding
 use kinds
 use missing_values_mod

 use ufo_geovals_mod, only: ufo_geovals, ufo_geoval, ufo_geovals_get_var
 use ufo_vars_mod
 use ufo_crtm_utils_mod
 use crtm_module
 use obsspace_mod
 use ODPS_CoordinateMapping, only: Geopotential_Height
 use fckit_exception_module, only: fckit_exception

 implicit none
 private

 !> Fortran derived type for aod trajectory
 type, public :: ufo_aodcrtm
 private
  character(len=MAXVARLEN), public, allocatable :: varin(:), varin_aero(:) ! variablesrequested from the model
  integer, allocatable                          :: channels(:)
  type(crtm_conf) :: conf
  ! Column quantity: aod (default), aaod, ssa, alh. aaod/ssa/alh are forward-only.
  character(len=MAXVARLEN) :: quantity = "aod"
  character(len=MAXVARLEN) :: alh_def  = "fastmapol"   ! or "centroid"
  real(kind_real) :: alh_sigma = 2.0_kind_real         ! km, FastMAPOL Gaussian width
  real(kind_real) :: alh_min   = 0.1_kind_real         ! km
  real(kind_real) :: alh_max   = 12.0_kind_real        ! km
  real(kind_real) :: min_aod   = 1.0e-3_kind_real
 contains
   procedure :: setup  => ufo_aodcrtm_setup
   procedure :: delete => ufo_aodcrtm_delete
   procedure :: simobs => ufo_aodcrtm_simobs
 end type ufo_aodcrtm
 CHARACTER(len=maxvarlen), DIMENSION(5), PARAMETER :: varin_default = [var_ts, var_mixr, var_rh, var_prs, var_prsi]

 CHARACTER(MAXVARLEN), PARAMETER :: varname_tmplate="aerosol_optical_depth"

contains

! ------------------------------------------------------------------------------

subroutine ufo_aodcrtm_setup(self, f_confOper, channels, midPointJulday)

implicit none
class(ufo_aodcrtm),        intent(inout) :: self
type(fckit_configuration), intent(in)    :: f_confOper
integer(c_int),            intent(in)    :: channels(:)  !List of channels to use
integer(c_int64_t),        intent(in)    :: midPointJulday

integer :: nvars_in
character(len=max_string) :: err_msg
type(fckit_configuration) :: f_confOpts
character(len=:), allocatable :: str
real(c_double) :: rval

CHARACTER(len=MAXVARLEN), ALLOCATABLE :: var_aerosols(:)

 call f_confOper%get_or_die("obs options",f_confOpts)

 call crtm_conf_setup(self%conf, f_confOpts, f_confOper, midPointJulday)
 if ( ufo_vars_getindex(self%conf%Absorbers, var_mixr) /= 1 ) then
   write(err_msg,*) "ufo_aodcrtm_setup error: H2O must be first in CRTM Absorbers for AOD"
   call abor1_ftn(err_msg)
 end if
 if ( ufo_vars_getindex(self%conf%Absorbers, var_oz) < 2 ) then
   write(err_msg,*) "ufo_aodcrtm_setup error: O3 must be included in CRTM Absorbers"
   call abor1_ftn(err_msg)
 end if

 if (f_confOper%has("aerosol quantity")) then
   call f_confOper%get_or_die("aerosol quantity", str);  self%quantity = str
 end if
 if (f_confOper%has("alh definition")) then
   call f_confOper%get_or_die("alh definition", str);    self%alh_def = str
 end if
 if (f_confOper%has("alh gaussian sigma km")) then
   call f_confOper%get_or_die("alh gaussian sigma km", rval); self%alh_sigma = rval
 end if
 if (f_confOper%has("alh minimum km")) then
   call f_confOper%get_or_die("alh minimum km", rval);   self%alh_min = rval
 end if
 if (f_confOper%has("alh maximum km")) then
   call f_confOper%get_or_die("alh maximum km", rval);   self%alh_max = rval
 end if
 if (f_confOper%has("minimum column aod")) then
   call f_confOper%get_or_die("minimum column aod", rval); self%min_aod = rval
 end if
 ! Option validation (catchable exceptions, so invalid configurations fail at setup)
 select case (trim(self%quantity))
 case ("aod", "alh")
 case ("aaod", "ssa")
#ifndef CRTM_AOD_SCATTERING_OD
   call fckit_exception%throw("ufo_aodcrtm_setup: aerosol quantity "//trim(self%quantity)// &
     " needs a CRTM whose CRTM_AOD returns the layer scattering optical depth "// &
     "(capability CRTM_AOD_SCATTERING_OD); this CRTM does not provide it")
#endif
 case default
   call fckit_exception%throw("ufo_aodcrtm_setup: unknown aerosol quantity "//trim(self%quantity))
 end select
 if (trim(self%alh_def) /= "fastmapol" .and. trim(self%alh_def) /= "centroid") &
   call fckit_exception%throw("ufo_aodcrtm_setup: alh definition must be fastmapol or centroid")
 if (.not. (self%min_aod > 0.0_kind_real)) &
   call fckit_exception%throw("ufo_aodcrtm_setup: minimum column aod must be > 0")
 if (.not. (self%alh_sigma > 0.0_kind_real)) &
   call fckit_exception%throw("ufo_aodcrtm_setup: alh gaussian sigma km must be > 0")
 if (.not. (self%alh_min >= 0.0_kind_real .and. self%alh_max > self%alh_min)) &
   call fckit_exception%throw("ufo_aodcrtm_setup: need 0 <= alh minimum km < alh maximum km")

 CALL assign_aerosol_names(self%conf%aerosol_option, var_aerosols)

 nvars_in = SIZE(varin_default)+SIZE(var_aerosols)
 if (self%conf%aero_model_geometry) then
   nvars_in = nvars_in + 2                                   ! dry_air_density, zgrid levels
 else if (trim(self%quantity) == "alh") then
   nvars_in = nvars_in + 1                                   ! surface height
 end if
 allocate(self%varin(nvars_in))
 self%varin(1:size(varin_default)) = varin_default
 self%varin(SIZE(varin_default)+1:SIZE(varin_default)+SIZE(var_aerosols)) = var_aerosols
 if (self%conf%aero_model_geometry) then
   self%varin(nvars_in-1) = var_rhod
   self%varin(nvars_in)   = var_zi
 else if (trim(self%quantity) == "alh") then
   self%varin(nvars_in) = var_sfc_z
 end if

 allocate(self%varin_aero(SIZE(var_aerosols)))
 self%varin_aero(:) = var_aerosols(:)

 ! save channels
 allocate(self%channels(size(channels)))
 self%channels(:) = channels(:)

 call f_confOpts%final()

end subroutine ufo_aodcrtm_setup

! ------------------------------------------------------------------------------

subroutine ufo_aodcrtm_delete(self)

implicit none
class(ufo_aodcrtm), intent(inout) :: self

 call crtm_conf_delete(self%conf)

end subroutine ufo_aodcrtm_delete

! ------------------------------------------------------------------------------

SUBROUTINE ufo_aodcrtm_simobs(self, geovals, obss, nvars, nlocs, hofx)

implicit none
class(ufo_aodcrtm),       intent(in)    :: self
type(ufo_geovals),        intent(in)    :: geovals
integer,                  intent(in)    :: nvars, nlocs
real(c_double),           intent(inout) :: hofx(nvars, nlocs)
type(c_ptr), value,       intent(in)    :: obss

! Local Variables
character(*), parameter :: PROGRAM_NAME = "ufo_aodcrtm_mod.F90"
character(len=MAXVARLEN) :: def_aero_mod
character(255) :: message, version
integer        :: err_stat, alloc_stat
integer        :: l, m, n, i
type(ufo_geoval), pointer :: temp, sfc_z, zi, rhod
logical :: skip_prof
real(c_double) :: missing
real(kind_real) :: tau_col, sca_col, zbar
real(kind_real), allocatable :: zlay(:)

integer :: n_Profiles
integer :: n_Layers
integer :: n_Channels

logical :: jacobian_needed

! Define the Channel Info and Geometry  arguments
type(CRTM_ChannelInfo_type)             :: chinfo(self%conf%n_Sensors)
type(CRTM_Geometry_type),   allocatable :: geo(:)

! Define the FORWARD variables
type(CRTM_Atmosphere_type), allocatable :: atm(:)
type(CRTM_Surface_type),    allocatable :: sfc(:)
type(CRTM_RTSolution_type), allocatable :: rts(:,:)

! Define the K-MATRIX variables - necessary for AOD call
! ---------------------------------
type(CRTM_Atmosphere_type), allocatable :: atm_K(:,:)
type(CRTM_RTSolution_type), allocatable :: rts_K(:,:)

 ! Get number of profile and layers from geovals
 ! ---------------------------------------------
 n_Profiles = geovals%nlocs
 call ufo_geovals_get_var(geovals, var_ts, temp)
 n_Layers = temp%nval
 nullify(temp)

 ! Program header
 ! --------------
 ! call CRTM_Version( Version )
 ! call Program_Message( PROGRAM_NAME, &
 !                       'Check/example program for the CRTM Forward and K-Matrix functions using '//&
 !                       trim(self%conf%ENDIAN_type)//' coefficient datafiles', &
 !                       'CRTM Version: '//TRIM(Version) )


 ! Initialise all the sensors at once
 ! ----------------------------------
 !** NOTE: CRTM_Init points to the various binary files needed for CRTM.  See the
 !**       CRTM_Lifecycle.f90 for more details.

 ! write( *,'(/5x,"Initializing the CRTM...")' )
 call define_aerosol_model(self%conf%AerosolCoeff_File, def_aero_mod)
 err_stat = CRTM_Init( self%conf%SENSOR_ID, &
            chinfo, &
            File_Path           = trim(self%conf%COEFFICIENT_PATH), &
            NC_File_Path        = trim(self%conf%NC_COEFFICIENT_PATH), &
            SpcCoeff_Format     = trim(self%conf%SpcCoeff_Format), &
            TauCoeff_Format     = trim(self%conf%TauCoeff_Format), &
            Aerosol_Model       = trim(def_aero_mod), &
            AerosolCoeff_Format = trim(self%conf%AerosolCoeff_Format), &
            AerosolCoeff_File   = trim(self%conf%AerosolCoeff_File), &
            Quiet=.TRUE.)
 if ( err_stat /= SUCCESS ) THEN
   message = "Error initializing CRTM"
   call Display_Message( PROGRAM_NAME, message, FAILURE )
   stop
 end if


 ! Loop over all sensors. Not necessary if we're calling CRTM for each sensor
 ! ----------------------------------------------------------------------------
 Sensor_Loop:DO n = 1, self%conf%n_Sensors


   ! Determine the number of channels for the current sensor
   ! -------------------------------------------------------
   N_Channels = CRTM_ChannelInfo_n_Channels(chinfo(n))


   ! Allocate the ARRAYS
   ! -------------------
   allocate( geo( n_Profiles ),               &
             atm( n_Profiles ),               &
             sfc( n_Profiles ),               &
             rts( N_Channels, n_Profiles ),   &
             STAT = alloc_stat )
   if ( alloc_stat /= 0 ) THEN
      message = "Error allocating structure arrays"
      call Display_Message( PROGRAM_NAME, message, FAILURE )
      stop
   end if


   ! Create the input FORWARD structure (atm)
   ! ----------------------------------------
   call CRTM_Atmosphere_Create( atm, n_Layers, self%conf%n_Absorbers, self%conf%n_Clouds, self%conf%n_Aerosols )
   if ( any(.not. CRTM_Atmosphere_Associated(atm)) ) then
      message = "Error allocating CRTM Forward Atmosphere structure"
      call Display_Message( PROGRAM_NAME, message, FAILURE )
      stop
   end if

   call CRTM_RTSolution_Create(rts, n_Layers )


   !Assign the data from the GeoVaLs
   !--------------------------------
   call Load_Atm_Data(n_Profiles,n_Layers,geovals,atm,self%conf)

   if (trim(self%conf%aerosol_option) /= "") then
     call load_aerosol_data(n_profiles, n_layers, geovals, &
       & self%conf, self%varin_aero, trim(def_aero_mod), atm)
   end if

   ! Call THE CRTM inspection
   ! ------------------------
   if (self%conf%inspect > 0) then
     call CRTM_Atmosphere_Inspect(atm(self%conf%inspect))
     call CRTM_ChannelInfo_Inspect(chinfo(n))
   end if

   ! Start processing the CRTM AOD
   ! |-> Jacobian K-Matrix .OR.
   ! |-> Forward Operator
   ! ------------------------------------------------
   jacobian_needed = .false.
   kmatrix : select case ( jacobian_needed )

     case(.true.)
       !
       ! Description:
       ! ===========
       ! For the time being this branch is NEVER executed because
       ! jacobian_needed = .false. . The Jacobian may be needed in the future
       ! for QC and bias correction but running the Forward operator alone for
       ! ufo simobs requires less resources. The CRTM AOD Jacobian code will
       ! remain unexecuted until the necessary configuration code is added.
       !

       ! The output K-MATRIX structure:

       ! Allocate the k-matrix arrays
       allocate( atm_K( n_channels, N_PROFILES ), &
                 rts_K( n_channels, N_PROFILES ), &
                 STAT = alloc_stat )
       if ( alloc_stat /= 0 ) then
         message = "Error allocating structure arrays"
         call Display_Message( PROGRAM_NAME, message, FAILURE )
         stop
       end if

       ! Call the constructor for the k-matrix output structure
       call CRTM_Atmosphere_Create( atm_K, n_layers, self%conf%n_Absorbers, self%conf%n_Clouds, self%conf%n_Aerosols)
       if ( any(.not. CRTM_Atmosphere_Associated(atm_K)) ) then
         message = "Error allocating CRTM K-matrix Atmosphere structure"
         call Display_Message( PROGRAM_NAME, message, FAILURE )
         stop
       end if

       ! Call the constructor for the k-matrix input structure
       call CRTM_RTSolution_Create(rts_k, n_Layers )

       ! ============================================================================
       !    **** INITIALIZE THE K-MATRIX ARGUMENTS ****
       !
       !     Zero the K-matrix OUTPUT structures
       ! ---------------------------------------
       call CRTM_Atmosphere_Zero( atm_k )

       !     Initialize the K-matrix INPUT
       ! ----------------------------------
       do m = 1, n_profiles
         do l = 1, SIZE(self%channels)
           rts_K(self%channels(l),m)%Layer_Optical_Depth = ONE
         end do
       end do
       ! ============================================================================


       !     The K-matrix model y = K.x for AOD
       ! -----------------------------------------
       err_stat = CRTM_AOD_K( atm,    &  ! FORWARD  Input
            rts_K                   , &  ! K-MATRIX Input
            chinfo(n:n)             , &  ! Input
            rts                     , &  ! FORWARD  Output
            atm_k        )               ! K-MATRIX Output

       if ( err_stat /= SUCCESS ) then
         message = "Error calling CRTM K-Matrix Model for "//TRIM(self%conf%SENSOR_ID(n))
         call Display_Message( PROGRAM_NAME, message, FAILURE )
         stop
       end if


       call CRTM_Atmosphere_Destroy(atm_k)
       call CRTM_RTSolution_Destroy(rts_k)

       deallocate( atm_K, rts_K )

       if ( alloc_stat /= 0 ) THEN
         message = "Error deallocating Jacobian structure arrays"
         call Display_Message( PROGRAM_NAME, message, FAILURE )
         stop
       end if

     case default

       !     The Forward Operator y = H(x) for AOD
       ! ------------------------------------------
       err_stat = CRTM_AOD( atm          , &  ! FORWARD  Input
                            chinfo(n:n)  , &  ! Input
                            rts          )    ! FORWARD  Output

       if ( err_stat /= SUCCESS ) then
         message = "Error calling CRTM Forward Model for "//TRIM(self%conf%SENSOR_ID(n))
         call Display_Message( PROGRAM_NAME, message, FAILURE )
         stop
       end if

   end select kmatrix


   ! Put simulated brightness temperature into hofx
   ! ----------------------------------------------

   ! Set missing value
   missing = missing_value(missing)
   hofx = missing

   if (self%conf%aero_model_geometry) then
     call ufo_geovals_get_var(geovals, var_zi, zi)
     call ufo_geovals_get_var(geovals, var_rhod, rhod)
   end if
   if (trim(self%quantity) == "alh") then
     if (.not. self%conf%aero_model_geometry) call ufo_geovals_get_var(geovals, var_sfc_z, sfc_z)
     allocate(zlay(n_Layers))
   end if

   do m = 1, n_profiles
     ! A missing geometry input leaves this profile's H(x) missing
     skip_prof = .false.
     if (self%conf%aero_model_geometry) then
       skip_prof = any(zi%vals(1:n_Layers+1,m) == missing) .or. any(rhod%vals(1:n_Layers,m) == missing)
     else if (trim(self%quantity) == "alh") then
       skip_prof = (sfc_z%vals(1,m) == missing)
     end if
     if (skip_prof) cycle
     if (trim(self%quantity) == "alh" .and. self%conf%aero_model_geometry) then
       ! Model (MPAS zgrid) level heights, top-to-bottom; layer mid-heights above the surface (km)
       zlay(:) = (0.5_kind_real*(zi%vals(1:n_Layers,m) + zi%vals(2:n_Layers+1,m)) &
                  - zi%vals(n_Layers+1,m)) / 1000.0_kind_real
     else if (trim(self%quantity) == "alh") then
       ! Level heights (km) from the hydrostatic equation, as in ObsExtCoeffProfCRTM.
       ! CRTM levels run top (0) to surface (n_Layers); H2O is absorber 1 (checked in setup).
       call Geopotential_Height(atm(m)%Level_Pressure, atm(m)%Temperature, &
                                atm(m)%Absorber(:,1), sfc_z%vals(1,m)/1000.0_kind_real, atm(m)%Height)
       ! Layer mid-heights above the surface (km)
       zlay(:) = 0.5_kind_real*(atm(m)%Height(0:n_Layers-1) + atm(m)%Height(1:n_Layers)) &
                 - atm(m)%Height(n_Layers)
     end if
     do l = 1, size(self%channels)
       associate (tau => rts(self%channels(l),m)%Layer_Optical_Depth, &
                  sca => rts(self%channels(l),m)%Single_Scatter_Albedo)
       tau_col = sum(tau)
       select case (trim(self%quantity))
       case ("aod")
         hofx(l,m) = tau_col
       case ("aaod")
         ! sca holds the layer scattering optical depth (see CRTM_AOD)
         hofx(l,m) = max(tau_col - sum(sca), 0.0_kind_real)
       case ("ssa")
         if (tau_col >= self%min_aod) hofx(l,m) = min(sum(sca)/tau_col, 1.0_kind_real)
       case ("alh")
         if (tau_col >= self%min_aod) then
           zbar = sum(zlay(:)*tau(1:n_Layers)) / tau_col
           if (trim(self%alh_def) == "centroid") then
             hofx(l,m) = zbar
           else
             hofx(l,m) = alh_fastmapol(zbar, self%alh_sigma, self%alh_min, self%alh_max)
           end if
         end if
       end select
       end associate
     end do
   end do
   if (allocated(zlay)) deallocate(zlay)

   ! Deallocate the structures
   ! -------------------------
   call CRTM_Atmosphere_Destroy(atm)
   call CRTM_RTSolution_Destroy(rts)

   ! Deallocate all arrays
   ! ---------------------
   deallocate(geo, atm, sfc, rts, STAT = alloc_stat)
   if ( alloc_stat /= 0 ) THEN
      message = "Error deallocating structure arrays"
      call Display_Message( PROGRAM_NAME, message, FAILURE )
      stop
   end if

end do Sensor_Loop

 ! Destroy CRTM instance
 ! ---------------------
 ! write( *, '( /5x, "Destroying the CRTM..." )' )
 err_stat = CRTM_Destroy( chinfo )
 if ( err_stat /= SUCCESS ) then
    message = "Error destroying CRTM"
    call Display_Message( PROGRAM_NAME, message, FAILURE )
    stop
 end if

end subroutine ufo_aodcrtm_simobs

! ------------------------------------------------------------------------------
!> Centre height z_c of the FastMAPOL profile n(z) ~ exp(-(z-z_c)^2/(2 s^2)), z >= 0,
!! whose first moment equals zbar.  For a Gaussian truncated at the surface,
!!   E[z] = g(z_c) = z_c + s*phi(a)/Phi(a),   a = z_c/s,
!! which increases monotonically in z_c; invert by bisection and clip to [zmin, zmax].
!! Note g(z_c) > z_c: a near-surface layer (z_c = 0.1 km, s = 2 km) has E[z] ~ 1.63 km.
function alh_fastmapol(zbar, s, zmin, zmax) result(zc)
implicit none
real(kind_real), intent(in) :: zbar, s, zmin, zmax
real(kind_real) :: zc, lo, hi, mid
integer :: it
 lo = zmin; hi = zmax
 if (zbar <= trunc_gauss_mean(lo, s)) then
   zc = lo; return
 end if
 if (zbar >= trunc_gauss_mean(hi, s)) then
   zc = hi; return
 end if
 do it = 1, 60
   mid = 0.5_kind_real*(lo + hi)
   if (trunc_gauss_mean(mid, s) < zbar) then
     lo = mid
   else
     hi = mid
   end if
 end do
 zc = 0.5_kind_real*(lo + hi)
end function alh_fastmapol

function trunc_gauss_mean(zc, s) result(m)
implicit none
real(kind_real), intent(in) :: zc, s
real(kind_real) :: m, a, phi, cdf
real(kind_real), parameter :: rsqrt2pi = 0.398942280401432678_kind_real
 a   = zc/s
 phi = rsqrt2pi*exp(-0.5_kind_real*a*a)
 cdf = 0.5_kind_real*erfc(-a/sqrt(2.0_kind_real))
 m   = zc + s*phi/cdf
end function trunc_gauss_mean

! ------------------------------------------------------------------------------

end module ufo_aodcrtm_mod
