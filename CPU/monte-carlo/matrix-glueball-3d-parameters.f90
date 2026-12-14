module matrix_glueball_3d_parameters
    use iso_fortran_env, only : int8, int32, int64, real32, real64
    implicit none

    !! Define pi
    real(real64), parameter :: PI = 4.0_real64 * atan(1.0_real64)

    !! Declare input parameters
    ! Lattice parameters
    integer(int32) :: NCOL, LS, LT
    real(real32) :: BETA

    ! Monte Carlo parameters
    integer(int32) :: CONFIG_STEP ! Minimum number of configurations between measurements
    character(len=256) :: FILEPATH, FILENAME ! Configuration file path and file name
    integer :: CONFIG_START ! Index of first configuration to be read

    ! Matrix method parameters
    real(real32) :: BARE_MASS ! Bare mass of matter field
    real(real32) :: TOL_CG ! Tolerance on Conjugate Gradient algorithm. Set between 1e-2 - 1e-6.
    real(real32) :: TOL_SVD ! Tolerance on SVD-unitarisation algorithm. Set to between 1e-6 - 1e-10.

    ! Measurement parameters
    integer(int32) :: MEASURE_PER_BIN ! Number of measurements per jackknife bin
    integer :: NUM_BINS ! Number of jackknife bins for this calculation
    character(len=256) :: LOOP_DATA ! Filepath of input loop data
    character(len=256) :: OUTPUT ! Filepath of output files

    !! Declare dependant parameters
    ! Lattice parameters
    integer(int32) :: SLICE_VOLUME ! Number of sites in one slice
    integer(int32) :: SLICE_SUBSET_VOLUME ! Number of sites in even/odd subsets on one time slice
    integer(int32) :: LATTICE_VOLUME ! Total number of sites
    integer(int32) :: NCOL2 ! Square number of colours
    integer(int32) :: MAX_DELTA_T ! Maximum time extent of correlation functions

    ! Monte Carlo parameters
    integer(int32) :: NCONFIG ! Total number of configurations generated during simulation

    ! Measurement parameters
    integer(int32) :: NMEASURE ! Total number of measurements to make during calculation

    contains

    ! Read all parameters from file and set dependant parameters
    subroutine initialise_parameters(parameter_filename, my_rank)
        implicit none
        character(len=*), intent(in) :: parameter_filename
        integer(int32), intent(in), optional :: my_rank

        integer(int32) :: stat, my_rank_
        character(len=255) :: msg

        ! Define variables to read in from parameter file
        namelist /params/ FILEPATH, FILENAME, LOOP_DATA, OUTPUT, NCOL, LS, LT, BETA, CONFIG_STEP, &
        CONFIG_START, BARE_MASS, TOL_CG, TOL_SVD, MEASURE_PER_BIN, NUM_BINS

        ! Read parameters from parameter file
        open(10, file=trim(parameter_filename))
        read(10, params)
        close(10)

        ! Verify output directory exists by trying to create a temporary file there (only on master rank)
        my_rank_ = 0
        if (present(my_rank)) my_rank_ = my_rank
        if (my_rank_ == 0) then
            open(10, file=trim(OUTPUT) // "directory_test.tmp", iostat=stat, iomsg=msg, status='replace')
            if (stat == 0) then
                close(10, status='delete')
            else
                write(*, '(a, 4x, a)') "[Error][initialise_parameters]", msg
                error stop
            endif
        endif

        ! Validate parameters
        if (NCOL < 2) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "This is an SU(NCOL) simulation. Ensure NCOL >= 2."
            error stop
        endif
        if (LS <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "LS must be positive"
            error stop
        endif
        if (LT <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "LT must be positive"
            error stop
        endif
        if (BETA <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "BETA must be positive"
            error stop
        endif
        if (CONFIG_STEP <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "CONFIG_STEP must be positive"
            error stop
        endif
        if (CONFIG_START <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "CONFIG_START must be positive"
            error stop
        endif
        if (BARE_MASS <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "BARE_MASS must be positive"
            error stop
        endif
        if (TOL_CG <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "TOL_CG must be positive"
            error stop
        endif
        if (TOL_SVD <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "TOL_SVD must be positive"
            error stop
        endif
        if (MEASURE_PER_BIN <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "MEASURE_PER_BIN must be positive"
            error stop
        endif
        if (NUM_BINS <= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "NUM_BINS must be positive"
            error stop
        endif
        if (mod(LS, 2) /= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "LS must be even"
            error stop
        endif
        if (mod(LT, 2) /= 0) then
            write(*, '(a, 4x, a)') "[Error][initialise_parameters]", &
            "LT must be even"
            error stop
        endif

        ! Set dependant parameters
        SLICE_VOLUME = LS ** 2
        SLICE_SUBSET_VOLUME = SLICE_VOLUME / 2
        LATTICE_VOLUME = SLICE_VOLUME * LT
        NCOL2 = NCOL * NCOL
        MAX_DELTA_T = LT / 2
        NMEASURE = MEASURE_PER_BIN * NUM_BINS

        ! Initialise configuration count
        NCONFIG = 0
    end subroutine initialise_parameters
end module matrix_glueball_3d_parameters