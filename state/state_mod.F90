  module state_mod

#ifdef DM_PARALLEL
    use mpi
#endif
    use constants_mod, only : PI
    use datetime_mod, only : datetime_t
    use fmc_mod, only : fmc_t
    use fuel_mod, only : fuel_t, FUEL_ANDERSON, Crosswalk_from_scottburgan_to_anderson
    use geogrid_mod, only : geogrid_t
    use ignition_line_mod, only : ignition_line_t
    use namelist_mod, only : namelist_t
    use netcdf_mod, only : Create_netcdf_file, Add_netcdf_dim, Add_netcdf_var, Add_netcdf_var_mpi, Add_netcdf_global_att, &
        Get_netcdf_var_mpi, Get_netcdf_att, Is_netcdf_var_present, Is_netcdf_file_present, NAME_DIM_X, NAME_DIM_Y
    use proj_lc_mod, only : proj_lc_t
    use ros_mod, only : ros_t
    use stderrout_mod, only : Stop_simulation, Print_message
    use tiles_mod, only : Calc_tiles_dims
    use wrfdata_mod, only : wrfdata_t, G, RERADIUS
    use mpi_mod, only : Calc_tasks_in_x_and_y, Calc_patch_dims, Distribute_var2d, Print_cart_info, topology_dim_order

    implicit none

    private

    public :: state_fire_t, N_POINTS_IN_HALO, RESTART_FORMAT_VERSION

      ! Bumped whenever the set of fields or attributes a restart file must
      ! carry changes. Read_state refuses versions it does not know.
    integer, parameter :: RESTART_FORMAT_VERSION = 1

    integer, parameter :: N_POINTS_IN_HALO = 5, N_DIMS = 2
    logical, dimension(2), parameter :: PERIODS = [ .false., .false. ]
    logical, parameter :: REORDER = .true. ! Allow MPI recording tasks for performance

    type :: state_fire_t
      integer :: ifds, ifde, jfds, jfde, kfds, kfde, ifms, ifme, jfms, jfme, kfms, kfme, &
                 ifts, ifte, jfts, jfte, kfts, kfte, ifps, ifpe, jfps, jfpe, kfps, kfpe
      real :: dx = 200.0 , dy = 200.0
      real :: dt = 2.0              ! "TEMPORAL RESOLUTION"      "SECONDS"
      integer :: itimestep = 0
        ! Whether this run stages an observed perimeter in lfn_hist. Recorded in
        ! the restart file: lfn_hist means different things in the two modes, so a
        ! checkpoint must not be continued with the flag flipped.
      logical :: is_real_perim = .false.
      integer :: num_tiles = 1
      type (datetime_t) :: datetime_start, datetime_end, datetime_now, datetime_next_output, datetime_next_atm_update

      real, dimension(:, :), allocatable :: uf ! W-E winds used in fire module
      real, dimension(:, :), allocatable :: vf ! S-N winds used in fire module
      real, dimension(:, :), allocatable :: zsf    ! terrain height
      real, dimension(:, :), allocatable :: dzdxf  ! terrain grad
      real, dimension(:, :), allocatable :: dzdyf  ! terrain grad
      real, dimension(:, :), allocatable :: fmc_g  ! fuel moisture, ground
      real, dimension(:, :), allocatable :: lfn    ! "level function" "1"
      real, dimension(:, :), allocatable :: lfn_hist ! "level function history" "1"
      real, dimension(:, :), allocatable :: lfn_0 ! "level function for time integration, step 0" "1"
      real, dimension(:, :), allocatable :: lfn_1 ! "level function for time integration, step 1" "1"
      real, dimension(:, :), allocatable :: lfn_2 ! "level function for time integration, step 2" "1"
      real, dimension(:, :), allocatable :: lfn_s0 ! "level set sign function from LSM integration" "1"
      real, dimension(:, :), allocatable :: lfn_s1 ! "level set function for reinitialization integration" "1"
      real, dimension(:, :), allocatable :: lfn_s2 ! "level set function for reinitialization integration" "1"
      real, dimension(:, :), allocatable :: lfn_s3 ! "level set function for reinitialization integration" "1"
      real, dimension(:, :), allocatable :: lfn_out
      real, dimension(:, :), allocatable :: fuel_load_g ! [kg m-2]
      real, dimension(:, :), allocatable :: flame_length ! "fire flame length" "m"
      real, dimension(:, :), allocatable :: ros_front ! "rate of spread at fire front" "m/s"
      real, dimension(:, :), allocatable :: tign_g ! "ignition time on ground" "s"
      real, dimension(:, :), allocatable :: fuel_frac ! "fuel remaining" "1"
      real, dimension(:, :), allocatable :: fire_area ! "fraction of cell area on fire" "1"
      real, dimension(:, :), allocatable :: fuel_frac_burnt_dt ! "fraction of fuel burnt on current dt" "-"
      real, dimension(:, :), allocatable :: fgrnhfx ! "heat flux from ground fire" "W/m^2"
      real, dimension(:, :), allocatable :: fgrnqfx ! "moisture flux from ground fire" "W/m^2"
      real, dimension(:, :), allocatable :: fcanhfx ! "heat flux from crown fire" "W/m^2"
      real, dimension(:, :), allocatable :: fcanqfx ! "moisture flux from crown fire" "W/m^2"
      real, dimension(:, :), allocatable :: ros ! "rate of spread" "m/s"
      real, dimension(:, :), allocatable :: lats   ! "latitude of midpoints of fire cells" "degrees"
      real, dimension(:, :), allocatable :: lons   ! "longitude of midpoints of fire cells" "degrees"
      real, dimension(:, :), allocatable :: lats_c ! "latitude of corners of fire cells" "degrees"
      real, dimension(:, :), allocatable :: lons_c ! "longitude of corners of fire cells" "degrees"
      real, dimension(:, :), allocatable :: fz0 ! "roughness length of fire cells" "m"
      real, dimension(:, :), allocatable :: nfuel_cat ! "fuel data"
      real, dimension(:, :), allocatable :: fuel_time ! "fuel"
      real, dimension(:, :), allocatable :: emis_smoke
      real, dimension(:, :), allocatable :: grad_norm_ls ! Gracient norm of the level set function used to propagate level set function
      real, dimension(:, :), allocatable :: grad_norm_reinit ! Gracient norm of the level set function used to reinitilize the level set function

      class (fuel_t), allocatable :: fuels
      class (ros_t), allocatable :: ros_param
      type (ignition_line_t) :: ignition_lines
      class (fmc_t), allocatable :: fmc_param
      type (proj_lc_t) :: proj

        ! New vars defined on fire grid for NUOPC coupling
      real, dimension(:, :), allocatable :: fire_psfc       ! "Surface Pressure"  "Pa"
      real, dimension(:, :), allocatable :: fire_rain       ! "Accumulated total rain"  "mm"
      real, dimension(:, :), allocatable :: fire_t2         ! "TEMP at 2 M"       "K"
      real, dimension(:, :), allocatable :: fire_q2         ! "Value of 2m specific humidity" "kg/kg"
      real, dimension(:, :), allocatable :: fire_rh_fire    ! "relative humidity, diagnostics" ""
      real, dimension(:, :), allocatable :: fire_psfc_old   ! "Surface Pressure, previous value"  "Pa"
      real, dimension(:, :), allocatable :: fire_rain_old   ! "Accumulated total rain, previous value"  "mm"
      real, dimension(:, :), allocatable :: fire_t2_old     ! "TEMP at 2 M, previous value"       "K"
      real, dimension(:, :), allocatable :: fire_q2_old     ! "Value of 2m specific humidity, previous value" "kg/kg"

      integer, dimension(:), allocatable :: i_start, i_end, j_start, j_end

      real :: unit_fxlong, unit_fxlat
      integer :: nx ! "number of longitudinal grid points" "1"
      integer :: ny ! "number of latitudinal grid points" "1"
      real :: cen_lat, cen_lon

        ! Performance stats
      real :: grad_norm_residual_sq_sum
      real :: grad_norm_residual_sq_sum_band
      real :: grad_norm_residual_rms_band

        ! Output
      integer :: output_level

        ! For MPI tasks
      integer :: cfbm_comm ! The MPI communicator before the domain decomposition
      logical :: is_cfbm_comm_set = .false.
      integer :: cart_comm ! The MPI communicator with the domain decomposition
      integer :: ntasks ! Number of MPI tasks
      integer :: px, py ! Number of MPI tasks in X and Y, respectively
    contains
      procedure, public :: Allocate_vars => Allocate_vars
      procedure, public :: Apply_wafs => Apply_wafs
      procedure, public :: Convert_sb_to_ander => Convert_scottburgan_to_anderson
      procedure, public :: Handle_output => Handle_output
      procedure, public :: Handle_wrfdata_update => Handle_wrfdata_update
      procedure, public :: Init_fuel_vars => Init_fuel_vars
      procedure, public :: Initialization => Init_domain
      procedure, public :: Init_ignition_lines => Init_ignition_lines
      procedure :: Init_latlons => Init_latlons
      procedure :: Init_tiles => Init_tiles
      procedure :: Init_tiles_in_wrf => Init_tiles_in_wrf
      procedure :: Interpolate_vars_atm_to_fire => Interpolate_vars_atm_to_fire
      procedure, public :: Print => Print_domain ! private
      procedure, public :: Read_state => Read_state
      procedure, public :: Read_state_fmc => Read_state_fmc
      procedure, public :: Print_tiles => Print_tiles
      procedure, public :: Save_state => Save_state
      procedure, public :: Set_vars_to_default => Set_vars_to_default
      procedure, public :: Set_mpi_comm_cfbm => Set_mpi_comm_cfbm
      procedure, public :: Set_time_stamps => Set_time_stamps
    end type state_fire_t

  contains

    subroutine Allocate_vars (this, ifms, ifme, jfms, jfme)

      implicit none

      class (state_fire_t), intent(in out) :: this
      integer, intent (in) :: ifms, ifme, jfms, jfme


      allocate (this%uf(ifms:ifme, jfms:jfme))
      allocate (this%vf(ifms:ifme, jfms:jfme))
      allocate (this%fmc_g(ifms:ifme, jfms:jfme))
      allocate (this%lfn(ifms:ifme, jfms:jfme))
      allocate (this%lfn_hist(ifms:ifme, jfms:jfme))
      allocate (this%lfn_0(ifms:ifme, jfms:jfme))
      allocate (this%lfn_1(ifms:ifme, jfms:jfme))
      allocate (this%lfn_2(ifms:ifme, jfms:jfme))
      allocate (this%lfn_s0(ifms:ifme, jfms:jfme))
      allocate (this%lfn_s1(ifms:ifme, jfms:jfme))
      allocate (this%lfn_s2(ifms:ifme, jfms:jfme))
      allocate (this%lfn_s3(ifms:ifme, jfms:jfme))
      allocate (this%lfn_out(ifms:ifme, jfms:jfme))
      allocate (this%fuel_load_g(ifms:ifme, jfms:jfme))
      allocate (this%flame_length(ifms:ifme, jfms:jfme))
      allocate (this%ros_front(ifms:ifme, jfms:jfme))
      allocate (this%tign_g(ifms:ifme, jfms:jfme))
      allocate (this%fuel_frac(ifms:ifme, jfms:jfme))
      allocate (this%fire_area(ifms:ifme, jfms:jfme))
      allocate (this%fuel_frac_burnt_dt(ifms:ifme, jfms:jfme))
      allocate (this%fgrnhfx(ifms:ifme, jfms:jfme))
      allocate (this%fgrnqfx(ifms:ifme, jfms:jfme))
      allocate (this%fcanhfx(ifms:ifme, jfms:jfme))
      allocate (this%fcanqfx(ifms:ifme, jfms:jfme))
      allocate (this%ros(ifms:ifme, jfms:jfme))
      allocate (this%fz0(ifms:ifme, jfms:jfme))
      allocate (this%fuel_time(ifms:ifme, jfms:jfme))
      allocate (this%fire_psfc(ifms:ifme, jfms:jfme))
      allocate (this%fire_rain(ifms:ifme, jfms:jfme))
      allocate (this%fire_t2(ifms:ifme, jfms:jfme))
      allocate (this%fire_q2(ifms:ifme, jfms:jfme))
      allocate (this%fire_rh_fire(ifms:ifme, jfms:jfme))
      allocate (this%fire_psfc_old(ifms:ifme, jfms:jfme))
      allocate (this%fire_rain_old(ifms:ifme, jfms:jfme))
      allocate (this%fire_t2_old(ifms:ifme, jfms:jfme))
      allocate (this%fire_q2_old(ifms:ifme, jfms:jfme))
      allocate (this%zsf(ifms:ifme, jfms:jfme))
      allocate (this%dzdxf(ifms:ifme, jfms:jfme))
      allocate (this%dzdyf(ifms:ifme, jfms:jfme))
      allocate (this%nfuel_cat(ifms:ifme, jfms:jfme))
      allocate (this%emis_smoke(ifms:ifme, jfms:jfme))
      allocate (this%grad_norm_ls(ifms:ifme, jfms:jfme))
      allocate (this%grad_norm_reinit(ifms:ifme, jfms:jfme))

    end subroutine Allocate_vars

    subroutine Apply_wafs (this)

      implicit none

      class (state_fire_t), intent(in out) :: this

      integer :: i, j, ij, ifts, ifte, jfts, jfte
      real :: waf


      !$OMP PARALLEL DO   &
      !$OMP PRIVATE (ij, i, j, ifts, ifte, jfts, jfte, waf)
      do ij = 1, this%num_tiles
        ifts = this%i_start(ij)
        ifte = this%i_end(ij)
        jfts = this%j_start(ij)
        jfte = this%j_end(ij)

        do j = jfts, jfte
          do i = ifts, ifte
            waf = this%fuels%waf(int (this%nfuel_cat(i, j)))
            this%uf(i, j) = waf * this%uf(i, j)
            this%vf(i, j) = waf * this%vf(i, j)
          end do
        end do
      end do
      !$OMP END PARALLEL DO

    end subroutine Apply_wafs

    subroutine Convert_scottburgan_to_anderson (this)

      implicit none

      class (state_fire_t), intent(in out) :: this

      integer :: i, j, ij, ifts, ifte, jfts, jfte


      !$OMP PARALLEL DO   &
      !$OMP PRIVATE (ij, i, j, ifts, ifte, jfts, jfte)
      do ij = 1, this%num_tiles
        ifts = this%i_start(ij)
        ifte = this%i_end(ij)
        jfts = this%j_start(ij)
        jfte = this%j_end(ij)

        do j = jfts, jfte
          do i = ifts, ifte
            this%nfuel_cat(i, j) = real (Crosswalk_from_scottburgan_to_anderson (int (this%nfuel_cat(i, j))))
          end do
        end do
      end do
      !$OMP END PARALLEL DO

    end subroutine Convert_scottburgan_to_anderson

    subroutine Handle_output (this, config_flags)

      implicit none

      class (state_fire_t), intent(in out) :: this
      type (namelist_t), intent (in) :: config_flags

      logical, parameter :: DEBUG_LOCAL = .false.


      if (this%datetime_now == this%datetime_next_output) then
        if (DEBUG_LOCAL) call Print_message ('Writing output...')
        call this%Save_state ()
        call this%datetime_next_output%Add_seconds (config_flags%interval_output)
      end if

    end subroutine Handle_output

    subroutine Handle_wrfdata_update (this, wrf, config_flags)

      implicit none

      class (state_fire_t), intent(in out) :: this
      type (namelist_t), intent (in) :: config_flags
      type (wrfdata_t), intent (in out) :: wrf

      logical, parameter :: DEBUG_LOCAL = .false.


      if (DEBUG_LOCAL) call Print_message ('Entering Handle_wrfdata_update...')

      If_update_atm: if (this%datetime_now == this%datetime_next_atm_update) then
        if (DEBUG_LOCAL) call Print_message ('  Updating WRF atm state...')
        if (DEBUG_LOCAL) call this%datetime_now%Print_datetime ()

        call wrf%Update_atm_state (this%datetime_now, config_flags)

        if (DEBUG_LOCAL) call Print_message ('  Interpolating WRF vars...')
        call this%Interpolate_vars_atm_to_fire(wrf, config_flags)

        call this%datetime_next_atm_update%Add_seconds (config_flags%interval_atm)

      end if If_update_atm

      if (DEBUG_LOCAL) call Print_message ('Leaving Handle_wrfdata_update...')

    end subroutine Handle_wrfdata_update

    subroutine Init_domain (this, config_flags, geogrid, &
                            ifds, ifde, ifms, ifme, ifps, ifpe, &
                            jfds, jfde, jfms, jfme, jfps, jfpe, &
                            kfds, kfde, kfms, kfme, kfps, kfpe, &
                            kfts, kfte, ide, jde, &
                            cen_lat, cen_lon, truelat1, truelat2, stand_lon, &
                            dx, dy, sr_x, sr_y, nfuel_cat, zsf, dzdxf, dzdyf)


      implicit none

      class (state_fire_t), intent(in out) :: this
      type (namelist_t), intent (in) :: config_flags
      type (geogrid_t), intent (in out), optional :: geogrid
      integer, intent (in), optional :: ifds, ifde, ifms, ifme, ifps, ifpe, &
                                        jfds, jfde, jfms, jfme, jfps, jfpe, &
                                        kfds, kfde, kfms, kfme, kfps, kfpe, &
                                        kfts, kfte, sr_x, sr_y, ide, jde
      real, intent (in), optional :: cen_lat, cen_lon, truelat1, truelat2, stand_lon, dx, dy
      real, dimension(:, :), intent (in), optional :: nfuel_cat, zsf, dzdxf, dzdyf

      integer, parameter :: INIT_MODE_NONE = 0, INIT_MODE_GEOGRID = 1, INIT_MODE_WRF = 2, INIT_MODE_IDEAL = 3
      type (proj_lc_t) :: proj
      logical, parameter :: DEBUG_LOCAL = .false.
      integer :: ids0, ide0, jds0, jde0, i, j, init_mode, px, py, ntasks, ierr, cart_comm, rank, ips, ipe, jps, jpe, is_lfn_init_allocated
      integer, dimension(2) :: coords
      character (len = 300) :: msg


      if (DEBUG_LOCAL) call Print_message ('Entering Init_domain...')

      init_mode = INIT_MODE_NONE
      if (config_flags%ideal_opt == 1) init_mode = INIT_MODE_IDEAL
      if (present (geogrid)) init_mode = INIT_MODE_GEOGRID
      if (present (ifds) .and. present (ifde) .and. present (ifms) .and. present (ifme) .and. present (ifps) .and. present (ifpe) .and. &
          present (jfds) .and. present (jfde) .and. present (jfms) .and. present (jfme) .and. present (jfps) .and. present (jfpe) .and. &
          present (kfds) .and. present (kfde) .and. present (kfms) .and. present (kfme) .and. present (kfps) .and. present (kfpe) .and. &
          present (kfts) .and. present (kfte) .and. present (ide) .and. present (jde) .and. &
          present (cen_lat) .and. present (cen_lon) .and. present (truelat1) .and. present (truelat2) .and. present (stand_lon) .and. &
          present (dx) .and. present (dy) .and. present (sr_x) .and. present (sr_y) .and. present (nfuel_cat) .and. present (zsf) .and. &
          present (dzdxf) .and. present (dzdyf)) &
          init_mode = INIT_MODE_WRF

      if (init_mode == INIT_MODE_NONE) &
          call Stop_simulation ('Not enough information to initialize domain')

        ! Set dimensions
      if (DEBUG_LOCAL) call Print_message ('  Setting dimensions...')
      Set_dims: select case (init_mode)
        case (INIT_MODE_GEOGRID, INIT_MODE_IDEAL)

          if (init_mode == INIT_MODE_GEOGRID) then

            ids0 = geogrid%ifds
            ide0 = geogrid%ifde
            jds0 = geogrid%jfds
            jde0 = geogrid%jfde

#ifdef DM_PARALLEL

            if (.not. this%is_cfbm_comm_set) call Stop_simulation ('The MPI CFBM communicator has not been set')

            call Mpi_comm_size (this%cfbm_comm, ntasks, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems getting the number of MPI tasks')
            this%ntasks = ntasks

            call Calc_tasks_in_x_and_y (this%ntasks, ide0, jde0, px, py)
            this%px = px
            this%py = py
            write (msg, '(a25, 2(1x, i5))') 'MPI TASKS in x and y =', this%px, this%py
            call Print_message (msg)

            call Mpi_cart_create (this%cfbm_comm, N_DIMS, [this%px, this%py], PERIODS, REORDER, cart_comm, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems with Mpi_cart_create')
            this%cart_comm = cart_comm

            call Mpi_comm_rank (this%cart_comm, rank, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems with Mpi_comm_rank ')

            call Mpi_cart_coords (this%cart_comm, rank, N_DIMS, coords, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems with Mpi_cart_coords')

            call Calc_patch_dims (ide0, jde0, this%px, this%py, coords, ips, ipe, jps, jpe)

              ! Distribute global vars of geogrid from Rank0 to the other tasks
            call Distribute_var2d (geogrid%elevations, ips, ipe, jps, jpe, this%cart_comm)
            call Distribute_var2d (geogrid%dz_dxs, ips, ipe, jps, jpe, this%cart_comm)
            call Distribute_var2d (geogrid%dz_dys, ips, ipe, jps, jpe, this%cart_comm)
            call Distribute_var2d (geogrid%fuel_cats, ips, ipe, jps, jpe, this%cart_comm)

              ! Distribute lfn_init if available
           if (rank == 0 .and. allocated (geogrid%lfn_init)) then
             is_lfn_init_allocated = 1
           else
             is_lfn_init_allocated = 0
           end if
           call MPI_Bcast(is_lfn_init_allocated, 1, MPI_INTEGER, 0, this%cart_comm, ierr)

           if (is_lfn_init_allocated == 1) call Distribute_var2d (geogrid%lfn_init, ips, ipe, jps, jpe, this%cart_comm)

           ! Other atm vars in geogrid derived type that may not be needed: xlat, xlong, xlat_c, xlong_c
#else
            ips = ids0
            ipe = ide0
            jps = jds0
            jpe = jde0
#endif

          else if (init_mode == INIT_MODE_IDEAL) then

            ids0 = 1
            ide0 = config_flags%nx
            jds0 = 1
            jde0 = config_flags%ny

#ifdef DM_PARALLEL
            call Mpi_comm_size (this%cfbm_comm, ntasks, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems getting the number of MPI tasks')
            this%ntasks = ntasks

            call Calc_tasks_in_x_and_y (this%ntasks, config_flags%nx, config_flags%ny, px, py)
            this%px = px
            this%py = py
            write (msg, '(a25, 2(1x, i5))') 'MPI TASKS in x and y =', this%px, this%py
            call Print_message (msg)

            call Mpi_cart_create (this%cfbm_comm, N_DIMS, [this%px, this%py], PERIODS, REORDER, cart_comm, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems with Mpi_cart_create')
            this%cart_comm = cart_comm

            call Mpi_comm_rank (this%cart_comm, rank, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems with Mpi_comm_rank ')

            call Mpi_cart_coords (this%cart_comm, rank, N_DIMS, coords, ierr)
            if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems with Mpi_cart_coords')

            call Calc_patch_dims (config_flags%nx, config_flags%ny, this%px, this%py, coords, ips, ipe, jps, jpe)

#else
            ips = ids0
            ipe = ide0
            jps = jds0
            jpe = jde0
#endif
          end if 

          this%ifds = ids0
          this%ifde = ide0
          this%ifms = ips - N_POINTS_IN_HALO
          this%ifme = ipe + N_POINTS_IN_HALO
          this%ifps = ips
          this%ifpe = ipe

          this%jfds = jds0
          this%jfde = jde0
          this%jfms = jps - N_POINTS_IN_HALO
          this%jfme = jpe + N_POINTS_IN_HALO
          this%jfps = jps
          this%jfpe = jpe

          this%kfds = 1
          this%kfde = config_flags%kde
          this%kfms = 1
          this%kfme = config_flags%kde
          this%kfps = 1
          this%kfpe = config_flags%kde
          this%kfts = 1
          this%kfte = config_flags%kde

          call this%Init_tiles (config_flags)

        case (INIT_MODE_WRF)
          this%ifds = ifds
          this%ifde = ifde
          this%ifms = ifms
          this%ifme = ifme
          this%ifps = ifps
          this%ifpe = ifpe

          this%jfds = jfds
          this%jfde = jfde
          this%jfms = jfms
          this%jfme = jfme
          this%jfps = jfps
          this%jfpe = jfpe

          this%kfds = kfds
          this%kfde = kfde
          this%kfms = kfms
          this%kfme = kfme
          this%kfps = kfps
          this%kfpe = kfpe
          this%kfts = kfts
          this%kfte = kfte

          call this%Init_tiles_in_wrf (config_flags, sr_x, sr_y)

#ifdef DM_PARALLEL
!          call Mpi_comm_size (this%cfbm_comm, ntasks, ierr)
!          if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems getting the number of MPI tasks in WRF')
!          this%ntasks = ntasks

          this%cart_comm = this%cfbm_comm
            ! Chaning the way halo exchange is done
          topology_dim_order = 1

            ! Debug the topology here
          if (DEBUG_LOCAL) call Print_cart_info (this%cart_comm)
#endif

        case default

          call Stop_simulation ('Not ready to complete fire state initialization 1')

      end select Set_dims

      write (msg, '(a11, 4(a4, i7))') &
          'CFBM Patch:', ' IPS', this%ifps, ' IPE', this%ifpe, ' JPS', this%jfps, ' JPE', this%jfpe
      call Print_message (msg)

      call this%Print_tiles ()

      this%nx = this%ifde
      this%ny = this%jfde
      this%dt = config_flags%dt

        ! Init memory
      if (DEBUG_LOCAL) call Print_message ('  Allocating memory...')
      call this%Allocate_vars (this%ifms, this%ifme, this%jfms, this%jfme)

        ! Set projection
      if (DEBUG_LOCAL) call Print_message ('  Setting projection...')
      Set_proj: select case (init_mode)
        case (INIT_MODE_GEOGRID)
          proj = geogrid%Get_atm_proj ()
          call this%Init_latlons (proj, srx = geogrid%sr_x, sry = geogrid%sr_y)

          this%cen_lat = geogrid%cen_lat
          this%cen_lon = geogrid%cen_lon

          this%dx = geogrid%dx / geogrid%sr_x
          this%dy = geogrid%dy / geogrid%sr_y

        case (INIT_MODE_WRF)
          proj = proj_lc_t (cen_lat = cen_lat , cen_lon = cen_lon, dx = dx, dy = dy, &
            standard_lon = stand_lon, true_lat_1 = truelat1, true_lat_2 = truelat2, nx = ide - 1, ny = jde - 1)
          call this%Init_latlons (proj, srx = sr_x, sry = sr_y)

          this%cen_lat = cen_lat
          this%cen_lon = cen_lon

          this%dx = dx / sr_x
          this%dy = dy / sr_y

        case (INIT_MODE_IDEAL)
          this%dx = config_flags%dx
          this%dy = config_flags%dy

          this%cen_lat = config_flags%cen_lat
          this%cen_lon = config_flags%cen_lon

          proj = proj_lc_t (cen_lat = this%cen_lat , cen_lon = this%cen_lon, dx = this%dx, dy = this%dy, &
              standard_lon = config_flags%stand_lon, true_lat_1 = config_flags%true_lat_1, &
              true_lat_2 = config_flags%true_lat_2, nx = config_flags%nx, ny = config_flags%ny)

          call this%Init_latlons (proj)

        case default
          call Stop_simulation ('Not ready to complete fire state initialization 2')

      end select Set_proj
      this%proj = proj

        ! Init vars
      if (DEBUG_LOCAL) call Print_message ('  Initializing default variables...')
      call this%Set_vars_to_default (config_flags)

      if (DEBUG_LOCAL) call Print_message ('  Setting topo and fuels...')
      Set_topo_fuels: select case (init_mode)
        case (INIT_MODE_GEOGRID)
          this%zsf(this%ifps:this%ifpe, this%jfps:this%jfpe) = geogrid%elevations
          this%dzdxf(this%ifps:this%ifpe, this%jfps:this%jfpe) = geogrid%dz_dxs
          this%dzdyf(this%ifps:this%ifpe, this%jfps:this%jfpe) = geogrid%dz_dys
          this%nfuel_cat(this%ifps:this%ifpe, this%jfps:this%jfpe) = geogrid%fuel_cats

          if (config_flags%fire_is_real_perim) then
            if (allocated (geogrid%lfn_init)) then
              this%lfn_hist(this%ifps:this%ifpe, this%jfps:this%jfpe) = geogrid%lfn_init
            else
              Call Stop_simulation ('Attenting to initialize fire from given  perimeter but no initialization data present')
            end if
          end if

        case (INIT_MODE_WRF)
          this%zsf(this%ifms:this%ifme, this%jfms:this%jfme) = zsf
          this%dzdxf(this%ifms:this%ifme, this%jfms:this%jfme) = dzdxf
          this%dzdyf(this%ifms:this%ifme, this%jfms:this%jfme) = dzdyf
          this%nfuel_cat(this%ifms:this%ifme, this%jfms:this%jfme) = nfuel_cat
          if (config_flags%fire_is_real_perim) &
              !this%lfn_hist(this%ifms:this%ifme, this%jfms:this%jfme) = lfn_hist
              call Stop_simulation ('Not ready to initialize from fire perimeter inside WRF')

        case (INIT_MODE_IDEAL)
          do j = this%jfps, this%jfpe
            do i = this%ifps, this%ifpe
              this%zsf(i, j) = config_flags%elevation + &
                               (i - this%ifds) * config_flags%dz_dx * config_flags%dx + &
                               (j - this%jfds) * config_flags%dz_dy * config_flags%dy
            end do
          end do
          this%dzdxf(this%ifps:this%ifpe, this%jfps:this%jfpe) = config_flags%dz_dx
          this%dzdyf(this%ifps:this%ifpe, this%jfps:this%jfpe) = config_flags%dz_dy
          this%nfuel_cat(this%ifps:this%ifpe, this%jfps:this%jfpe) = config_flags%fuel_cat

          if (config_flags%fire_is_real_perim) &
              call Stop_simulation ('Not ready to initialize from fire perimeter in idealized mode')

        case default
          call Stop_simulation ('Not ready to complete fire state initialization 3')

      end select Set_topo_fuels

      if (config_flags%fuel_opt == FUEL_ANDERSON) call this%Convert_sb_to_ander ()

        ! Set clock
      if (DEBUG_LOCAL) call Print_message ('  Setting clock...')
      call this%Set_time_stamps (config_flags)

        ! Output
      this%output_level = config_flags%output_level

      if (DEBUG_LOCAL) call this%Print()

      if (DEBUG_LOCAL) call Print_message ('Leaving Init_domain...')

    end subroutine Init_domain

    subroutine Init_fuel_vars (this)

      implicit none

      class (state_fire_t), intent(in out) :: this

      integer :: ij, i, j, ifts, ifte, jfts, jfte, k


      !$OMP PARALLEL DO   &
      !$OMP PRIVATE (ij, i, j, k, ifts, ifte, jfts, jfte)
      do ij = 1, this%num_tiles
        ifts = this%i_start(ij)
        ifte = this%i_end(ij)
        jfts = this%j_start(ij)
        jfte = this%j_end(ij)
        do j = jfts, jfte
          do i = ifts, ifte
            k = int (this%nfuel_cat(i, j))
            this%fuel_load_g(i, j) = this%fuels%fgi(k)
            if (k == this%fuels%no_fuel_cat) then
                ! Just what was there before
              this%fuel_time(i, j) = 7.0 / 0.85
            else
                ! set fuel time constant (the e-folding time)
                ! burn time from fuels: weight=1000 => 40% decrease over 10 min
                ! fuel decreases as exp(-t/fuel_time)
                ! exp(-600*0.85/1000) = approx 0.6
              this%fuel_time(i, j) = this%fuels%weight(k) / 0.85
            end if
          end do
        end do
      end do
      !$OMP END PARALLEL DO

    end subroutine Init_fuel_vars

    subroutine Init_ignition_lines (this, config_flags)

      implicit none

      class (state_fire_t), intent (in out) :: this
      type (namelist_t), intent (in) :: config_flags


      call this%ignition_lines%Init (config_flags)

    end subroutine Init_ignition_lines

    subroutine Init_latlons (this, proj, srx, sry)

      implicit none

      class (state_fire_t), intent (in out) :: this
      type (proj_lc_t), intent(in) :: proj
      integer, optional :: srx, sry

      real, parameter :: OFFSET = 0.5
      integer :: i, j, sr_x, sr_y, iend, jend
      real :: i_atm, j_atm, offset_corners_x, offset_corners_y


      if (present (srx) .and. present (sry)) then
        sr_x = srx
        sr_y = sry
      else
        sr_x = 1
        sr_y = 1
      end if

      allocate (this%lons(this%ifms:this%ifme, this%jfms:this%jfme))
      allocate (this%lats(this%ifms:this%ifme, this%jfms:this%jfme))

      iend = this%ifpe + 1
      jend = this%jfpe + 1

      allocate (this%lons_c(this%ifps:iend, this%jfps:jend))
      allocate (this%lats_c(this%ifps:iend, this%jfps:jend))

      offset_corners_x = (1.0 / real (sr_x)) / 2.0
      offset_corners_y = (1.0 / real (sr_y)) / 2.0

      do j = this%jfps, this%jfpe
        do i = this%ifps, this%ifpe
          i_atm = (i - OFFSET) / sr_x + OFFSET
          j_atm = (j - OFFSET) / sr_y + OFFSET
          call proj%Calc_latlon (i = i_atm, j = j_atm, lat = this%lats(i, j), lon = this%lons(i, j))
          call proj%Calc_latlon (i = i_atm - offset_corners_x, j = j_atm - offset_corners_y, &
              lat = this%lats_c(i, j), lon = this%lons_c(i, j))
        end do
      end do

        ! Right hand side of the patch
      do j = this%jfps, this%jfpe
        i_atm = (this%ifde - OFFSET) / sr_x + OFFSET
        j_atm = (j - OFFSET) / sr_y + OFFSET
        call proj%Calc_latlon (i = i_atm + offset_corners_x, j = j_atm - offset_corners_y, &
            lat = this%lats_c(iend, j), lon = this%lons_c(iend, j))
      end do

        ! Top of the patch
      do i = this%ifps, this%ifpe
        i_atm = (i - OFFSET) / sr_x + OFFSET
         j_atm = (this%jfde - OFFSET) / sr_y + OFFSET
        call proj%Calc_latlon (i = i_atm - offset_corners_x, j = j_atm + offset_corners_y, &
            lat = this%lats_c(i, jend), lon = this%lons_c(i, jend))
      end do

        ! top right corner
      i_atm = (this%ifpe - OFFSET) / sr_x + OFFSET
      j_atm = (this%jfpe - OFFSET) / sr_y + OFFSET
      call proj%Calc_latlon (i = i_atm + offset_corners_x, j = j_atm + offset_corners_y, &
          lat = this%lats_c(iend, jend), lon = this%lons_c(iend, jend))

    end subroutine Init_latlons

    subroutine Init_tiles (this, config_flags)

      implicit none

      class (state_fire_t), intent(in out) :: this
      type (namelist_t), intent (in) :: config_flags


      this%num_tiles = config_flags%num_tiles
      call Calc_tiles_dims (this%ifps, this%ifpe, this%jfps, this%jfpe, this%num_tiles, config_flags%tile_strategy, &
          this%i_start, this%i_end, this%j_start, this%j_end)

      if (this%num_tiles /= config_flags%num_tiles) then
        call Stop_simulation ('Not able to use the number of tiles specified')
      end if

    end subroutine Init_tiles

    subroutine Init_tiles_in_wrf (this, config_flags, sr_x, sr_y)

      implicit none

      class (state_fire_t), intent(in out) :: this
      type (namelist_t), intent (in) :: config_flags
      integer, intent (in) :: sr_x, sr_y

      integer :: ips, ipe, jps, jpe, ij


      this%num_tiles = config_flags%num_tiles
      ips = (this%ifps - 1) / sr_x + 1
      ipe = this%ifpe / sr_x
      jps = (this%jfps - 1) / sr_y + 1
      jpe = this%jfpe / sr_y
      call Calc_tiles_dims (ips, ipe, jps, jpe, this%num_tiles, config_flags%tile_strategy, &
          this%i_start, this%i_end, this%j_start, this%j_end)

      if (this%num_tiles /= config_flags%num_tiles) then
        call Stop_simulation ('Not able to use the number of tiles specified')
      end if

      do ij = 1, this%num_tiles
        this%i_start(ij) = this%i_start(ij) * sr_x - sr_x + 1
        this%i_end(ij) = this%i_end(ij) * sr_x
        this%j_start(ij) = this%j_start(ij) * sr_y - sr_y + 1
        this%j_end(ij) = this%j_end(ij) * sr_y
      end do

    end subroutine Init_tiles_in_wrf

    subroutine Interpolate_vars_atm_to_fire (this, wrf, config_flags)

      implicit none

      class (state_fire_t), intent(in out) :: this
      type (wrfdata_t), intent(in out) :: wrf
      type (namelist_t), intent (in) :: config_flags

      integer :: i, j


      if (.not. allocated (this%lats) .or. .not. allocated (this%lons)) &
          call Stop_simulation ('Init lats/lons before calling hinterp atm variables')

      call wrf%Interp_var2grid (this%lats, this%lons, this%ifms, this%ifme, this%jfms, this%jfme, &
          config_flags%num_tiles, this%i_start, this%i_end, this%j_start, this%j_end, &
          'ua', config_flags%hinterp_opt, this%uf)

      call wrf%Interp_var2grid (this%lats, this%lons, this%ifms, this%ifme, this%jfms, this%jfme, &
          config_flags%num_tiles, this%i_start, this%i_end, this%j_start, this%j_end, &
          'va', config_flags%hinterp_opt, this%vf)

      if (config_flags%wind_vinterp_opt == 1) then
        call this%Apply_wafs ()
        call wrf%Destroy_u10 ()
        call wrf%Destroy_v10 ()
      end if

      call wrf%Interp_var2grid (this%lats, this%lons, this%ifms, this%ifme, this%jfms, this%jfme, &
          config_flags%num_tiles, this%i_start, this%i_end, this%j_start, this%j_end, &
          't2', config_flags%hinterp_opt, this%fire_t2)

      call wrf%Interp_var2grid (this%lats, this%lons, this%ifms, this%ifme, this%jfms, this%jfme, &
          config_flags%num_tiles, this%i_start, this%i_end, this%j_start, this%j_end, &
          'q2', config_flags%hinterp_opt, this%fire_q2)

      call wrf%Interp_var2grid (this%lats, this%lons, this%ifms, this%ifme, this%jfms, this%jfme, &
          config_flags%num_tiles, this%i_start, this%i_end, this%j_start, this%j_end, &
          'psfc', config_flags%hinterp_opt, this%fire_psfc)

      call wrf%Interp_var2grid (this%lats, this%lons, this%ifms, this%ifme, this%jfms, this%jfme, &
          config_flags%num_tiles, this%i_start, this%i_end, this%j_start, this%j_end, &
          'rain', config_flags%hinterp_opt, this%fire_rain)

    end subroutine Interpolate_vars_atm_to_fire

    subroutine Print_domain (this)

      use, intrinsic :: iso_fortran_env, only : OUTPUT_UNIT

      implicit none

      class (state_fire_t), intent(in out) :: this


      write (OUTPUT_UNIT, *) ''

      write (OUTPUT_UNIT, *) 'ifds = ', this%ifds, 'ifde = ', this%ifde
      write (OUTPUT_UNIT, *) 'jfds = ', this%jfds, 'jfde = ', this%jfde
      write (OUTPUT_UNIT, *) 'kfds = ', this%kfds, 'kfde = ', this%kfde

      write (OUTPUT_UNIT, *) 'ifms = ', this%ifms, 'ifme = ', this%ifme
      write (OUTPUT_UNIT, *) 'jfms = ', this%jfms, 'jfme = ', this%jfme
      write (OUTPUT_UNIT, *) 'kfms = ', this%kfms, 'kfme = ', this%kfme

      write (OUTPUT_UNIT, *) 'ifps = ', this%ifps, 'ifpe = ', this%ifpe
      write (OUTPUT_UNIT, *) 'jfps = ', this%jfps, 'jfpe = ', this%jfpe
!      write (OUTPUT_UNIT, *) 'kfps = ', this%kfps, 'kfpe = ', this%kfpe

!      write (OUTPUT_UNIT, *) 'ifts = ', this%ifts, 'ifte = ', this%ifte
!      write (OUTPUT_UNIT, *) 'jfts = ', this%jfts, 'jfte = ', this%jfte
      write (OUTPUT_UNIT, *) 'kfts = ', this%kfts, 'kfte = ', this%kfte

      write (OUTPUT_UNIT, *) ''

    end subroutine Print_domain

    subroutine Print_tiles (this)

      implicit none

      class (state_fire_t), intent(in) :: this

      integer :: ij
      character (len = 300) :: msg


      do ij = 1, this%num_tiles
        write (msg, '(a10, 1x, i3, a4, i7, a4, i7, a4, i7, a4, i7)') &
            'CFBM TILE', ij, ' IS', this%i_start(ij), ' IE', this%i_end(ij), ' JS', this%j_start(ij), ' JE', this%j_end(ij)
        call Print_message (trim (msg))
      end do

    end subroutine Print_tiles

    subroutine Read_state (this, config_flags, file_name)

        ! Warm start: restore the prognostic fire state and the model clock from
        ! a file written by Save_state.
        !
        ! The namelist start time stays the ORIGINAL simulation start, so that
        ! ignition schedules -- which are expressed relative to that start --
        ! remain valid across the restart. The current time comes from the file.
        !
        ! Must be called after Initialization (which allocates the arrays and
        ! sets the patch bounds) and before Init_fire_components (which
        ! extrapolates lfn and tign_g into the halos and sets the rate-of-spread
        ! parameters from fmc_g). The moisture model's own state is restored
        ! separately by Read_state_fmc, because the object does not exist until
        ! Init_fire_components has run.

      implicit none

      class (state_fire_t), intent (in out) :: this
      type (namelist_t), intent (in) :: config_flags
      character (len = *), intent (in) :: file_name

      character (len = 19) :: simulation_start, datetime_str
      character (len = 256) :: msg
      integer :: version, itimestep_file, nx_file, ny_file, perim_file
      real :: dt_file, frac


      call Is_netcdf_file_present (file_name)

      call Get_netcdf_att (file_name, 'global', 'restart_format_version', version)
      if (version /= RESTART_FORMAT_VERSION) then
        write (msg, *) 'Restart file ', trim (file_name), ' has format version', version, &
            ' but this build understands version', RESTART_FORMAT_VERSION
        call Stop_simulation (trim (msg))
      end if

        ! The file must belong to the same simulation and the same grid
      call Get_netcdf_att (file_name, 'global', 'simulation_start', simulation_start)
      if (simulation_start /= this%datetime_start%datetime) then
        call Stop_simulation ('Restart file simulation_start ' // simulation_start // &
            ' does not match the namelist start time ' // this%datetime_start%datetime // &
            '. The namelist start must stay the original simulation start.')
      end if

      call Get_netcdf_att (file_name, 'global', 'nx', nx_file)
      call Get_netcdf_att (file_name, 'global', 'ny', ny_file)
      if (nx_file /= this%nx .or. ny_file /= this%ny) then
        write (msg, *) 'Restart file grid is', nx_file, ny_file, ' but this run is', this%nx, this%ny
        call Stop_simulation (trim (msg))
      end if

        ! lfn_hist stages an observed perimeter in one mode and holds the
        ! empty-fire sentinel in the other, so continuing a checkpoint with the
        ! flag flipped would either discard the geogrid perimeter or promote a
        ! sentinel into lfn.
      call Get_netcdf_att (file_name, 'global', 'fire_is_real_perim', perim_file)
      if ((perim_file /= 0) .neqv. config_flags%fire_is_real_perim) then
        call Stop_simulation ('Restart file was written with fire_is_real_perim = ' // &
            trim (merge ('.true. ', '.false.', perim_file /= 0)) // ' but this run sets the opposite. ' // &
            'lfn_hist is not interchangeable between the two modes.')
      end if

      call Get_netcdf_att (file_name, 'global', 'dt', dt_file)
      if (abs (dt_file - this%dt) > 1.0e-6) then
        write (msg, *) 'Restart file was written with dt =', dt_file, ' but this run uses dt =', this%dt
        call Stop_simulation (trim (msg))
      end if

        ! Clock. itimestep is the authority; the datetime stamps are restored
        ! verbatim so the output and atmospheric cadences keep their phase.
      call Get_netcdf_att (file_name, 'global', 'itimestep', itimestep_file)
      this%itimestep = itimestep_file

      call Get_netcdf_att (file_name, 'global', 'datetime_now', datetime_str)
      call Get_netcdf_att (file_name, 'global', 'datetime_now_frac', frac)
      this%datetime_now%datetime = datetime_str
      this%datetime_now%fractional_seconds = frac

      call Get_netcdf_att (file_name, 'global', 'datetime_next_atm_update', datetime_str)
      call Get_netcdf_att (file_name, 'global', 'datetime_next_atm_update_frac', frac)
      this%datetime_next_atm_update%datetime = datetime_str
      this%datetime_next_atm_update%fractional_seconds = frac

      call Get_netcdf_att (file_name, 'global', 'datetime_next_output', datetime_str)
      call Get_netcdf_att (file_name, 'global', 'datetime_next_output_frac', frac)
      this%datetime_next_output%datetime = datetime_str
      this%datetime_next_output%fractional_seconds = frac

        ! Save_state runs from Handle_output BEFORE next_output is advanced, so
        ! a checkpoint always records next_output == now. Step it on, or the
        ! restarted run would write the same time twice.
      if (this%datetime_next_output == this%datetime_now) then
        call this%datetime_next_output%Add_seconds (config_flags%interval_output)
      end if

        ! Prognostic and carried-over fields, all required. Treating any of
        ! them as optional would mean continuing from a cold-start default
        ! rather than from the state the parent run actually had.
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'lfn', this%lfn(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'lfn_hist', this%lfn_hist(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'tign_g', this%tign_g(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fuel_frac', this%fuel_frac(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_area', this%fire_area(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fmc_g', this%fmc_g(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'uf', this%uf(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'vf', this%vf(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fgrnhfx', this%fgrnhfx(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fgrnqfx', this%fgrnqfx(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'emis_smoke', this%emis_smoke(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_t2', this%fire_t2(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_q2', this%fire_q2(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_psfc', this%fire_psfc(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_rain', this%fire_rain(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_rh_fire', this%fire_rh_fire(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_psfc_old', this%fire_psfc_old(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_rain_old', this%fire_rain_old(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_t2_old', this%fire_t2_old(this%ifps:this%ifpe, this%jfps:this%jfpe))
      call Read_state_var (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, &
          'fire_q2_old', this%fire_q2_old(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Print_message ('Warm start: fire state read from ' // trim (file_name))

    end subroutine Read_state

    subroutine Read_state_var (file_name, cfbm_comm, nx, ny, ifps, ifpe, jfps, jfpe, var_name, field)

        ! One restart field, read on rank 0 and scattered to the owning patch.

      implicit none

      character (len = *), intent (in) :: file_name, var_name
      integer, intent (in) :: cfbm_comm, nx, ny, ifps, ifpe, jfps, jfpe
      real, dimension (ifps:ifpe, jfps:jfpe), intent (out) :: field


      if (.not. Is_netcdf_var_present (file_name, var_name)) then
        call Stop_simulation ('Variable ' // trim (var_name) // ' is missing from restart file ' // trim (file_name))
      end if

      call Get_netcdf_var_mpi (file_name, cfbm_comm, nx, ny, ifps, ifpe, jfps, jfpe, var_name, field)

    end subroutine Read_state_var

    subroutine Read_state_fmc (this, config_flags, file_name)

        ! Second half of the warm start, run after Init_fire_components has
        ! allocated the moisture model. Init_fmc_wrffire allocates fmc_gc
        ! without initialising it and the first advance after a restart uses it
        ! as prior state (Advance_moisture_classes is only told to initialise
        ! when itimestep == 1), so without this the model would evolve moisture
        ! from uninitialised memory.

      implicit none

      class (state_fire_t), intent (in out) :: this
      type (namelist_t), intent (in) :: config_flags
      character (len = *), intent (in) :: file_name

      integer :: has_fmc


      if (.not. config_flags%fmoist_run) return
      if (.not. allocated (this%fmc_param)) return

      call Get_netcdf_att (file_name, 'global', 'has_fmc_state', has_fmc)
      if (has_fmc == 0) then
        call Stop_simulation ('Restart file ' // trim (file_name) // ' carries no fuel moisture state, so it cannot ' // &
            'restart a run with fmoist_run = .true. Rerun the parent simulation with the moisture model on.')
      end if

      call this%fmc_param%Read_restart (file_name, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, &
          this%jfps, this%jfpe)

      call Print_message ('Warm start: fuel moisture state read from ' // trim (file_name))

    end subroutine Read_state_fmc

    subroutine Save_state (this)

      implicit none

      class (state_fire_t), intent (in) :: this

      character (len = :), allocatable :: file_output
      integer :: rank, ierr
      logical :: has_fmc_state
      logical, parameter :: DEBUG_LOCAL = .false.


      if (DEBUG_LOCAL) call Print_message ('Entering Save_state...')

#ifdef DM_PARALLEL
      call Mpi_comm_rank (this%cfbm_comm, rank, ierr)
      if (ierr /= MPI_SUCCESS) call Stop_simulation ('Problems with Mpi_comm_rank ')
#else
      rank = 0
#endif

      if (DEBUG_LOCAL) call Print_message ('  Creating output file...')
      file_output='fire_output_'//this%datetime_now%datetime//'.nc'
      if (rank == 0) then
        call Create_netcdf_file (file_name = file_output)

        call Add_netcdf_dim (file_output, NAME_DIM_X, this%nx)
        call Add_netcdf_dim (file_output, NAME_DIM_Y, this%ny)
      end if

      if (DEBUG_LOCAL) call Print_message ('  Saving variables...')
      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'lats', &
          this%lats(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'lons', &
          this%lons(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fgrnhfx', &
          this%fgrnhfx(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fgrnqfx', &
          this%fgrnqfx(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_area', &
          this%fire_area(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fuel_frac_burnt_dt', &
          this%fuel_frac_burnt_dt(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fuel_frac', &
          this%fuel_frac(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'emis_smoke', &
          this%emis_smoke(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_t2', &
          this%fire_t2(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_q2', &
          this%fire_q2(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_psfc', &
          this%fire_psfc(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_rain', &
          this%fire_rain(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fz0', &
          this%fz0(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fmc_g', &
          this%fmc_g(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'uf', &
          this%uf(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'vf', &
          this%vf(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'zsf', &
          this%zsf(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'lfn', &
          this%lfn(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'nfuel_cat', &
          this%nfuel_cat(this%ifps:this%ifpe, this%jfps:this%jfpe))

        ! Fields a warm start needs that the diagnostic output does not already
        ! carry: the ignition-time field, the staged perimeter, and the
        ! previous-step atmospheric values the moisture model differences
        ! against. None of them can be reconstructed from the others.
      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'tign_g', &
          this%tign_g(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'lfn_hist', &
          this%lfn_hist(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_psfc_old', &
          this%fire_psfc_old(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_rain_old', &
          this%fire_rain_old(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_t2_old', &
          this%fire_t2_old(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_q2_old', &
          this%fire_q2_old(this%ifps:this%ifpe, this%jfps:this%jfpe))

      call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'fire_rh_fire', &
          this%fire_rh_fire(this%ifps:this%ifpe, this%jfps:this%jfpe))

        ! The moisture model keeps its own prognostic state (the individual
        ! moisture classes); fmc_g alone is only their weighted average.
      has_fmc_state = .false.
      if (allocated (this%fmc_param)) has_fmc_state = this%fmc_param%Has_restart_state ()
      if (has_fmc_state) then
        call this%fmc_param%Save_restart (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, &
            this%jfps, this%jfpe)
      end if

        ! Time bookkeeping. itimestep is the authority: the output, moisture and
        ! ignition cadences are all driven by it. The datetime stamps are stored
        ! verbatim so the scheduler phase is restored exactly rather than being
        ! rebuilt as "now + interval", which is only equivalent when the output
        ! and atmospheric schedules happen to coincide.
      if (rank == 0) then
        call Add_netcdf_global_att (file_output, 'restart_format_version', RESTART_FORMAT_VERSION)
        call Add_netcdf_global_att (file_output, 'simulation_start', this%datetime_start%datetime)
        call Add_netcdf_global_att (file_output, 'itimestep', this%itimestep)
        call Add_netcdf_global_att (file_output, 'dt', this%dt)
        call Add_netcdf_global_att (file_output, 'elapsed_seconds', real (this%itimestep) * this%dt)
        call Add_netcdf_global_att (file_output, 'nx', this%nx)
        call Add_netcdf_global_att (file_output, 'ny', this%ny)
        call Add_netcdf_global_att (file_output, 'has_fmc_state', merge (1, 0, has_fmc_state))
        call Add_netcdf_global_att (file_output, 'fire_is_real_perim', merge (1, 0, this%is_real_perim))

        call Add_netcdf_global_att (file_output, 'datetime_now', this%datetime_now%datetime)
        call Add_netcdf_global_att (file_output, 'datetime_now_frac', this%datetime_now%fractional_seconds)
        call Add_netcdf_global_att (file_output, 'datetime_next_output', this%datetime_next_output%datetime)
        call Add_netcdf_global_att (file_output, 'datetime_next_output_frac', this%datetime_next_output%fractional_seconds)
        call Add_netcdf_global_att (file_output, 'datetime_next_atm_update', this%datetime_next_atm_update%datetime)
        call Add_netcdf_global_att (file_output, 'datetime_next_atm_update_frac', this%datetime_next_atm_update%fractional_seconds)
      end if

      if (this%output_level > 0) then
          call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'grad_norm_ls', &
              this%grad_norm_ls(this%ifps:this%ifpe, this%jfps:this%jfpe))

          call Add_netcdf_var_mpi (file_output, this%cfbm_comm, this%nx, this%ny, this%ifps, this%ifpe, this%jfps, this%jfpe, 'grad_norm_reinit', &
              this%grad_norm_reinit(this%ifps:this%ifpe, this%jfps:this%jfpe))
      end if

      if (DEBUG_LOCAL) call Print_message ('Leaving Save_state...')

    end subroutine Save_state

    subroutine Set_mpi_comm_cfbm (this, mpi_comm_cfbm)

      implicit none

      class (state_fire_t), intent (in out) :: this
      integer, intent (in) :: mpi_comm_cfbm


      this%cfbm_comm = mpi_comm_cfbm
      this%is_cfbm_comm_set = .true.

    end subroutine Set_mpi_comm_cfbm

    subroutine Set_time_stamps (this, config_flags)

      implicit none

      class (state_fire_t), intent (in out) :: this
      type (namelist_t), intent (in) :: config_flags


      this%datetime_start = datetime_t (config_flags%start_year, config_flags%start_month, config_flags%start_day, &
          config_flags%start_hour, config_flags%start_minute, config_flags%start_second)
      this%datetime_end = datetime_t (config_flags%end_year, config_flags%end_month, config_flags%end_day, &
          config_flags%end_hour, config_flags%end_minute, config_flags%end_second)
      this%datetime_now = this%datetime_start

      this%datetime_next_output = this%datetime_start
      call this%datetime_next_output%Add_seconds (config_flags%interval_output)

      this%datetime_next_atm_update = this%datetime_start

    end subroutine Set_time_stamps

    subroutine Set_vars_to_default (this, config_flags)

      implicit none

      class (state_fire_t), intent (in out) :: this
      type (namelist_t), intent (in) :: config_flags

      real :: no_fire_lfn


      if (config_flags%ideal_opt == 1) then
        this%uf(this%ifps:this%ifpe, this%jfps:this%jfpe) = config_flags%zonal_wind
        this%vf(this%ifps:this%ifpe, this%jfps:this%jfpe) = config_flags%meridional_wind
      else
        this%uf = 0.0
        this%vf = 0.0
      end if
      this%fmc_g = config_flags%fuelmc_g
        ! The empty-fire sentinel: further outside than any point of the domain
        ! can be, so the level set has no zero contour and no fire exists.
      this%is_real_perim = config_flags%fire_is_real_perim

      no_fire_lfn = 2.0 * max ((this%ifde - this%ifds + 1) * this%dx, (this%jfde - this%jfds + 1) * this%dy)

      this%lfn(this%ifps:this%ifpe, this%jfps:this%jfpe) = no_fire_lfn

        ! lfn_hist stages an observed fire perimeter, which Ignite_fire copies
        ! into lfn at the scheduled ignition time when fire_is_real_perim is
        ! set. With no perimeter supplied there is no meaningful value for it,
        ! so it gets the same empty-fire sentinel. A perimeter run overwrites
        ! the owned patch from the geogrid further down.
        ! The whole allocated array is set, halo included: nothing else ever
        ! fills lfn_hist's halo, and leaving any of it undefined is what let
        ! Save_state emit uninitialised memory once the field was serialised.
      this%lfn_hist = no_fire_lfn
        ! Init tign_g a bit into the future
      this%tign_g(this%ifps:this%ifpe, this%jfps:this%jfpe) = epsilon (this%tign_g)

      this%fuel_frac(this%ifps:this%ifpe, this%jfps:this%jfpe) = 1.0
      this%fire_area(this%ifps:this%ifpe, this%jfps:this%jfpe) = 0.0

      this%emis_smoke = 0.0

      this%unit_fxlat = 2.0 * PI / (360.0 * RERADIUS)  ! earth circumference in m / 360 degrees
      this%unit_fxlong = cos (this%cen_lat * 2.0 * PI / 360.0) * this%unit_fxlat  ! latitude

    end subroutine Set_vars_to_default

  end module state_mod

