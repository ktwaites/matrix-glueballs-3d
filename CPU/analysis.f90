module analysis
    use iso_fortran_env, only : int8, int32, int64, real32, real64
    use ieee_arithmetic, only: ieee_is_finite
    use elementary_functions, only: sgn
    use linalg, only: generalised_eigenpairs, eigenpairs, linspace

    implicit none

    ! Simulation parameters
    integer :: NUM_OPERATORS, MAX_DELTA_T, NUM_BINS, NMEASURE, NUM_STATES, LT

    contains

    ! Provide help with options
    subroutine options_help()
        write(*, '(a)') "[Help]    Usage: ./analysis <options>"
        write(*, '(a)') "[Help]"
        write(*, '(a)') "[Help]    Required options for all states:"

        write(*, '(a, 20x, a)') "[Help]     * '-g/--glueball'", &
        "State is a glueball state"

        write(*, '(a, 21x, a)') "[Help]     * '-t/--torelon'", &
        "State is a torelon state"

        write(*, '(a, 10x, a)') "[Help]     * '-C <charge conjugation>'", &
        "Charge conjugation of state for masses to be calculated"

        write(*, '(a)') "[Help]"

        write(*, '(a)') "[Help]    Required options for glueball states:"

        write(*, '(a, 24x, a)') "[Help]     * '-J <spin>'", &
        "Spin of glueball state for masses to be calculated"

        write(*, '(a, 22x, a)') "[Help]     * '-P <parity>'", &
        "Parity of glueball state for masses to be calculated"

        write(*, '(a)') "[Help]"

        write(*, '(a)') "[Help]    Required options for torelon states:"

        write(*, '(a, 7x, a)') "[Help]     * '-q <longitudinal momentum>'", &
        "Longitudinal momentum of flux tube state for masses to be calculated"

        write(*, '(a, 11x, a)') "[Help]     * '-P <transverse parity>'", &
        "Transverse parity of torelon state for masses to be calculated"

        write(*, '(a)') "[Help]"

        write(*, '(a)') "[Help]    Additional required options for q=0 torelon states:"

        write(*, '(a, 12x, a)') "[Help]     * '-R <intrinsic parity>'", &
        "Intrinsic parity of torelon state for masses to be calculated"

        write(*, '(a)') "[Help]"

        write(*, '(a)') "[Help]    Other passable options:"

        write(*, '(a, 9x, a)') "[Help]     * '-n <number_of_states>'", &
        "Total of number of states calculated in GEVP. Defaults to n = 3 if not passed."

        write(*, '(a, 4x, a)') "[Help]     * '-d/--directory <runs loc.>'", &
        "Directory of folders run1/,... containing vevs and correlation matrices"

        write(*, '(a, 6x, a)') "[Help]     * '--runs <number of runs>'", &
        " Total number of runs to used in calculation of states. Defaults to runs = 10 if not passed."

        write(*, '(a, 4x, a)') "[Help]     * '--max-dt <maximum delta t>'", &
        "Report effective masses upto and including maximum delta t. Defaults to max_dt = 7 if not passed."

        write(*, '(a, 23x, a, a)') "[Help]     * '--lines'", &
        "Show correlation functions and effective masses for individual line operators. ", &
        "Defaults to FALSE if not passed."

        write(*, '(a, 14x, a, a)') "[Help]     * '--lines-filtered'", &
        "Show correlation functions and effective masses for individual line operators, ", &
        "after filtering bad and identical operators. Defaults to FALSE if not passed."

        write(*, '(a, 25x, a)') "[Help]     * '--fit'", &
        "Use numerical cosh fit in calculation of effective masses. Defaults to TRUE if not passed."

        write(*, '(a, 23x, a)') "[Help]     * '--exact'", &
        "Use exact cosh formula in calculation of effective masses. Defaults to FALSE if not passed."

        stop
    end subroutine

    ! Calculate errors on quantity from jacknife bins
    pure function jacknife_error(data, average) result(error)
        implicit none
        real(real64), intent(in) :: data(:)
        real(real64), intent(in) :: average
        real(real64) :: error

        integer :: bin, nbins

        nbins = size(data)

        error = 0.0d0
        do bin = 1, nbins
            error = error + (data(bin) - average)**2
        enddo
        error = sqrt(real(nbins-1, kind=real64) * error / real(nbins, kind=real64))
    end function

    ! Read vevs and correlation matrix into memory, and remove duplicate operators and zero operators
    subroutine read_clean_data(&
        vevs_filename, &
        corr_matrix_filename, &
        vevs, &
        corr_matrix, &
        nruns, &
        dir, &
        lines_passed&
        )
        implicit none
        character(len=*), intent(in) :: vevs_filename, corr_matrix_filename, dir
        complex(real64), allocatable, intent(out) :: vevs(:,:), corr_matrix(:,:,:,:)
        integer, intent(in) :: nruns
        logical, intent(in), optional :: lines_passed

        character(len=512) :: filepath
        character(len=32) :: file_run_id
        complex(real64), allocatable :: vevs_from_file(:,:), corr_matrix_from_file(:,:,:,:), &
        diagonal_correlators(:,:), corr_matrix_from_file_avg(:,:,:), &
        corr_matrix_from_file_jackknife(:,:,:,:), vevs_from_file_avg(:)
        integer(int32) :: dim1, dim2, dim3, dim4, i, j, nconfig_check, dt, run, operator_index
        integer, allocatable :: distinct_operators(:)
        logical, allocatable :: operator_comparison(:)

        !! Read vevs from file from run 1
        ! Write run1 to filepath
        filepath = trim(dir) // 'run1/'

        ! Open file
        open(11, file=trim(filepath) // trim(vevs_filename), form='unformatted', access='stream', status='old')

        ! Read number of configurations
        read(11) NMEASURE

        ! Read dimensions of array
        read(11) dim1 ! NUM_OPERATORS
        read(11) dim2 ! NUM_BINS (per run)

        ! Allocate vevs array to take data from nruns runs
        allocate(vevs_from_file(dim1, nruns * dim2))

        ! Read vevs data from file
        read(11) vevs_from_file(:, 1:dim2)

        ! Close file
        close(11)

        !! Read correlation matrix from file
        ! Open file
        open(11, file=trim(filepath) // trim(corr_matrix_filename), &
        form='unformatted', access='stream', status='old')

        ! Check number of configurations is the same as for the vevs
        read(11) nconfig_check
        if (nconfig_check /= NMEASURE) then
            write(*, '(a)') &
            "[Error]    Number of measurements not consistent between vevs and correlation matrix"
            stop
        endif

        ! Read dimensions of array
        read(11) dim1 ! NUM_OPERATORS
        read(11) dim2 ! NUM_OPERATORS
        read(11) dim3 ! MAX_DELTA_T + 1
        read(11) dim4 ! NUM_BINS (per run)

        ! Allocate correlation matrix array to take data from nruns runs
        allocate(corr_matrix_from_file(dim1, dim2, dim3, nruns * dim4))

        ! Read vevs data from file
        read(11) corr_matrix_from_file(:, :, :, 1:dim4)

        ! Close file
        close(11)


        !! Find values of NUM_OPERATORS, MAX_DELTA_T and NUM_BINS
        ! Assume operators contained in vevs(:,j), corr_matrix(:,:,k,l)
        NUM_OPERATORS = size(vevs_from_file, dim=1)

        ! Check there are the same number of operators in corr_matrix as in vevs
        if (size(corr_matrix_from_file, dim=1) /= NUM_OPERATORS) &
        error stop "vevs and corr_matrix incompatible: different number of operators"
        if (size(corr_matrix_from_file, dim=1) /= size(corr_matrix_from_file, dim=2)) &
        error stop "corr_matrix not square"

        ! Assume time seperations contained in corr_matrix(i,j,:,l)
        MAX_DELTA_T = size(corr_matrix_from_file, dim=3) - 1
        LT = 2 * MAX_DELTA_T

        ! Assume bins contained in vevs(i,:), corr_matrix(i,j,k,:)
        NUM_BINS = size(vevs_from_file, dim=2)

        ! Check there are the same number of bins in corr_matrix as in vevs
        if (size(corr_matrix_from_file, dim=4) /= NUM_BINS) &
        error stop "vevs and corr_matrix incompatible: different number of bins"

        ! Output dimensions found
        write(*, '(a, i0)') "[Info]    Number of operators from file: ", NUM_OPERATORS
        write(*, '(a, i0)') "[Info]    Number time seperations from file: ", MAX_DELTA_T + 1
        write(*, '(a, i0)') "[Info]    Number of bins from file: ", NUM_BINS


        !! Read data from other requested runs
        do run = 2, nruns
            ! Set file path
            write(file_run_id, '(i0)') run
            filepath = trim(dir) // 'run' // trim(file_run_id) // '/'

            ! Read vev dimensions from file
            open(11, &
                file=trim(filepath) // trim(vevs_filename), &
                form='unformatted', &
                access='stream', &
                status='old'&
                )
            read(11) nconfig_check
            if (nconfig_check /= NMEASURE) then
                write(*, '(a, i0)') &
                "[Error]    Number of measurements not consistent between run 1 and run ", run
                stop
            endif
            read(11) dim1
            read(11) dim2

            ! Check dimensions are correct
            if (dim1 /= NUM_OPERATORS) then
                write(*, '(a, i0)') &
                "[Error]    Number of operators in vevs file not consistent between run 1 and run ", run
                stop
            endif
            if (nruns * dim2 /= NUM_BINS) then
                write(*, '(a, i0)') &
                "[Error]    Number of bins in vevs file not consistent between run 1 and run ", run
                stop
            endif

            ! Read vevs from file
            read(11) vevs_from_file(:, 1 + (run-1)*dim2 : run*dim2)
            close(11)

            ! Read correlation matrix dimensions from file
            open(11, &
                file=trim(filepath) // trim(corr_matrix_filename), &
                form='unformatted', &
                access='stream', &
                status='old'&
                )
            read(11) nconfig_check
            if (nconfig_check /= NMEASURE) then
                write(*, '(a, i0)') &
                "[Error]    Number of measurements not consistent between run 1 and run ", run
                stop
            endif
            read(11) dim1
            read(11) dim2
            read(11) dim3
            read(11) dim4

            ! Check dimensions are correct
            if (dim1 /= NUM_OPERATORS .or. dim2 /= NUM_OPERATORS) then
                write(*, '(a, i0)') &
                "[Error]    Number of operators in corr_matrix file not consistent between run 1 and run ", run
                stop
            endif
            if (dim3 /= MAX_DELTA_T+1) then
                write(*, '(a, i0)') &
                "[Error]    Number of time slices in corr_matrix file not consistent between run 1 and run ", &
                run
                stop
            endif
            if (nruns * dim4 /= NUM_BINS) then
                write(*, '(a, i0)') &
                "[Error]    Number of bins in corr_matrix file not consistent between run 1 and run ", run
                stop
            endif

            ! Read correlation matrix from file
            read(11) corr_matrix_from_file(:, :, :, 1 + (run-1)*dim4 : run*dim4)
            close(11)
        enddo


        ! Output diagonal correlators if requested
        print *, ""
        if (lines_passed) then
            allocate(corr_matrix_from_file_avg(NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1), &
            corr_matrix_from_file_jackknife(NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1, NUM_BINS), &
            vevs_from_file_avg(NUM_OPERATORS))
            corr_matrix_from_file_avg = sum(corr_matrix_from_file, dim=4)
            corr_matrix_from_file_jackknife = corr_matrix_from_file
            vevs_from_file_avg = sum(vevs_from_file, dim=2)
            call jackknife(vevs_from_file, corr_matrix_from_file_jackknife, vevs_from_file_avg, corr_matrix_from_file_avg)
            write(*, '(a)') " *"
            write(*, '(a)') " *******************************************************"
            write(*, '(a)') " *"
            do i = 1, NUM_OPERATORS
                write(*, '(a, i0)') "Operator ", i
                call output_effective_masses(corr_matrix_from_file_jackknife(i, i, :, :)%re, &
                corr_matrix_from_file_avg(i, i, :)%re, .true.)
                print *, ""
            enddo
        endif
        write(*, '(a)') " *"
        write(*, '(a)') " *******************************************************"
        write(*, '(a)') " *"
        print *, ""


        !! Find duplicate operators by comparing diagonal elements of correlation matrix at zero seperation
        ! Compute average diagonal correlation matrix elements at 0, 1 seperation
        allocate(diagonal_correlators(NUM_OPERATORS, 2))
        do i = 1, NUM_OPERATORS
            do dt = 1, 2
                diagonal_correlators(i, dt) = sum(corr_matrix_from_file(i, i, dt, :))
            enddo
            diagonal_correlators(i, 2) = diagonal_correlators(i, 2) / diagonal_correlators(i, 1)
        enddo

        ! Find non-duplicate operators by comparing diagonal correlators
        allocate(distinct_operators(NUM_OPERATORS))
        distinct_operators = 0
        operator_index = 0
        do i = 1, NUM_OPERATORS
            ! Exclude operators that are exactly 0
            if ((abs(diagonal_correlators(i, 1)) <= epsilon(1.0d0))) then
                write(*, '(a, i0, a, f12.10)') "[Info]    Operator ", i, " diagonal correlator at dt=0 is ", &
                diagonal_correlators(i, 1)%re
                cycle
            ! Exclude operators that have a correlator that vanishes at 1 seperation
            elseif ((diagonal_correlators(i, 2)%re <= epsilon(1.0d0))) then
                write(*, '(a, i0, a, f12.10)') "[Info]    Operator ", i, " diagonal correlator at dt=1 is ", &
                diagonal_correlators(i, 2)%re
                cycle
            ! Exclude identical operators
            else
                allocate(operator_comparison(i-1))
                do j = 1, i-1
                    operator_comparison(j) &
                    = (1.0 - abs(sum(corr_matrix_from_file(i,j,1,:))) &
                    / sqrt(diagonal_correlators(i, 1)%re * diagonal_correlators(j, 1)%re) &
                    <= epsilon(1.0d0))
                enddo
                if (.not.any(operator_comparison)) then
                    ! Accept operator
                    operator_index = operator_index + 1
                    distinct_operators(operator_index) = i
                endif
                deallocate(operator_comparison)
            endif
        enddo

        !! Fill correlation matrix with distinct operators only
        ! Reset number of operators to number of distinct operators
        NUM_OPERATORS = NUM_OPERATORS - count(distinct_operators == 0)
        write(*, '(a, i0)') "[Info]    Number of operators after filter: ", NUM_OPERATORS

        ! Allocate vevs and correlation matrix outputs
        allocate(vevs(NUM_OPERATORS, NUM_BINS), &
        corr_matrix(NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1, NUM_BINS))

        ! Fill vevs with distinct operators
        do i = 1, NUM_OPERATORS
            vevs(i, :) = vevs_from_file(distinct_operators(i), :)
        enddo

        ! Fill corr_matrix with distinct operators
        do j = 1, NUM_OPERATORS
            do i = 1, NUM_OPERATORS
                corr_matrix(i, j, :, :) &
                = corr_matrix_from_file(distinct_operators(i), distinct_operators(j), :, :)
            enddo
        enddo
    end subroutine

    ! Arrange bins into jacknife bins
    subroutine jackknife(vevs, corr_matrix, vevs_avg, corr_matrix_avg)
        implicit none
        complex(real64), intent(inout) :: vevs(:,:), corr_matrix(:,:,:,:)
        complex(real64), intent(out), allocatable :: vevs_avg(:), corr_matrix_avg(:,:,:)
        integer :: i, j, dt

        ! Allocate average containers
        allocate(vevs_avg(NUM_OPERATORS), corr_matrix_avg(NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1))

        ! Divide vevs and correlation matrix by number of measurements
        vevs = vevs / (NMEASURE * MAX_DELTA_T * 2)
        corr_matrix = corr_matrix / (NMEASURE * MAX_DELTA_T * 2)

        ! Sum vevs and correlation matrix over bins to get average values
        vevs_avg = sum(vevs, dim=2)
        corr_matrix_avg = sum(corr_matrix, dim=4)

        ! Get jacknife bins
        if (NUM_BINS > 1) then
            ! Vev bins
            do concurrent (i = 1:NUM_OPERATORS)
                vevs(i, :) = (vevs_avg(i) - vevs(i,:)) &
                * real(NUM_BINS, kind=real64) / real(NUM_BINS-1, kind=real64)
            enddo

            ! Correlation matrix bins
            do concurrent (i = 1:NUM_OPERATORS, j = 1:NUM_OPERATORS, dt = 1:MAX_DELTA_T+1)
                corr_matrix(i, j, dt, :) = (corr_matrix_avg(i, j, dt) - corr_matrix(i, j, dt, :)) &
                * real(NUM_BINS, kind=real64) / real(NUM_BINS-1, kind=real64)
            enddo
        endif
    end subroutine

    ! Remove vevs from correlation matrix
    subroutine subtract_vevs(vevs, corr_matrix, vevs_avg, corr_matrix_avg)
        implicit none
        complex(real64), intent(in) :: vevs(:,:), vevs_avg(:)
        complex(real64), intent(inout) :: corr_matrix(:,:,:,:), corr_matrix_avg(:,:,:)
        integer :: i, j, bin

        ! Subtract vevs from average correlation matrices to form connected correlation matrcies
        do concurrent (i = 1:NUM_OPERATORS, j = 1:NUM_OPERATORS)
            corr_matrix_avg(i, j, :) = corr_matrix_avg(i, j, :) - vevs_avg(i) * conjg(vevs_avg(j))
        enddo

        ! Subtract vevs from jacknife bins of correaltion matrices
        do concurrent (i = 1:NUM_OPERATORS, j = 1:NUM_OPERATORS, bin = 1:NUM_BINS)
            corr_matrix(i, j, :, bin) = corr_matrix(i, j, :, bin) - vevs(i, bin) * conjg(vevs(j, bin))
        enddo
    end subroutine

    ! Run GEVP on correlation matrix. Return mass upper bounds and eigenvectors used to weight operators.
    subroutine GEVP(corr_matrix, corr_matrix_avg, mass_bound, mass_bound_avg, eigenvectors, eigenvectors_avg)
        implicit none
        complex(real64), intent(in) :: corr_matrix(:,:,:,:), corr_matrix_avg(:,:,:)
        real(real64), intent(out), allocatable :: mass_bound(:,:), mass_bound_avg(:)
        complex(real64), intent(out), allocatable :: eigenvectors(:,:,:), eigenvectors_avg(:,:)

        real(real64), allocatable :: eigenvalues(:)
        integer :: bin

        ! Check dimensions
        if (size(corr_matrix, dim=1) /= NUM_OPERATORS .or. size(corr_matrix, dim=2) /= NUM_OPERATORS) &
        error stop "[Error][GEVP]    corr_matrix_avg must have NUM_OPERATORS as size of first two dimensions"

        ! Allocate mass_bound and eigen arrays
        allocate(mass_bound(NUM_STATES, NUM_BINS), mass_bound_avg(NUM_STATES), &
        eigenvalues(NUM_STATES), &
        eigenvectors(NUM_OPERATORS, NUM_STATES, NUM_BINS), eigenvectors_avg(NUM_OPERATORS, NUM_STATES))

        ! Run GEVP on correlation matrix average values
        call generalised_eigenpairs(corr_matrix_avg(:,:,2), corr_matrix_avg(:,:,1), &
        eigenvalues, eigenvectors_avg)

        ! Calculate upper bounds on masses of states from eigenvalues
        mass_bound_avg = -log(eigenvalues)

        ! Run GEVP and get mass upper bounds on all jackknife bins
        do bin = 1, NUM_BINS
            call generalised_eigenpairs(corr_matrix(:,:,2,bin), corr_matrix(:,:,1,bin), &
            eigenvalues, eigenvectors(:,:,bin))
            mass_bound(:,bin) = -log(eigenvalues)
        enddo
    end subroutine

    ! Construct normalised correlation functions of operators from eigenvectors
    subroutine construct_correlators(&
        corr_matrix, &
        corr_matrix_avg, &
        eigenvectors, &
        eigenvectors_avg, &
        cfn, &
        cfn_avg, &
        cfn_error&
        )
        implicit none
        complex(real64), intent(in) :: corr_matrix(:,:,:,:), corr_matrix_avg(:,:,:), &
        eigenvectors(:,:,:), eigenvectors_avg(:,:)
        real(real64), allocatable, intent(out) :: cfn(:,:,:), cfn_avg(:,:), cfn_error(:,:)

        complex(real64) :: scalar_product
        integer :: state, dt, bin

        ! Check dimensions
        if (any(shape(corr_matrix) /= [NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1, NUM_BINS])) then
            write(*, '(a, a)') "[Error][construct_correlators]    corr_matrix must have shape", &
            " [NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1, NUM_BINS]"
            error stop
        endif

        if (any(shape(corr_matrix_avg) /= [NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1])) then
            write(*, '(a, a)') "[Error][construct_correlators]    corr_matrix_avg must have shape", &
            " [NUM_OPERATORS, NUM_OPERATORS, MAX_DELTA_T+1]"
            error stop
        endif

        if (any(shape(eigenvectors) /= [NUM_OPERATORS, NUM_STATES, NUM_BINS])) &
        error stop &
        "[Error][construct_correlators]    eigenvectors must have shape [NUM_OPERATORS, NUM_STATES, NUM_BINS]"

        if (any(shape(eigenvectors_avg) /= [NUM_OPERATORS, NUM_STATES])) &
        error stop &
        "[Error][construct_correlators]    eigenvectors_avg must have shape [NUM_OPERATORS, NUM_STATES]"

        ! Allocate correlation function and average correlation funcion arrays
        allocate(cfn(MAX_DELTA_T+1, NUM_BINS, NUM_STATES), cfn_avg(MAX_DELTA_T+1, NUM_STATES), &
        cfn_error(MAX_DELTA_T+1, NUM_STATES))

        ! Construct correlation functions of states by computing the scalar product v^dagger*C(t)*v
        do state = 1, NUM_STATES
            do dt = 1, MAX_DELTA_T+1
                ! Compute scalar product
                scalar_product = dot_product(eigenvectors_avg(:, state), &
                matmul(corr_matrix_avg(:, :, dt), eigenvectors_avg(:, state)))

                ! Scalar product is real, so the real part is the correlation function entry
                cfn_avg(dt, state) = scalar_product%re
            enddo
        enddo

        do state = 1, NUM_STATES
            do bin = 1, NUM_BINS
                do dt = 1, MAX_DELTA_T+1
                    ! Compute scalar product
                    scalar_product = dot_product(eigenvectors(:, state, bin), &
                    matmul(corr_matrix(:, :, dt, bin), eigenvectors(:, state, bin)))

                    ! Scalar product is real, so the real part is the correlation function entry
                    cfn(dt, bin, state) = scalar_product%re
                enddo
            enddo
        enddo

        ! Normalise correlation functions so that cfn(0) = 1 for all states
        do state = 1, NUM_STATES
            cfn_avg(:, state) = cfn_avg(:, state) / cfn_avg(1, state)
            do bin = 1, NUM_BINS
                cfn(:, bin, state) = cfn(:, bin, state) / cfn(1, bin, state)
            enddo
        enddo

        ! Calculate errors on correlation functions
        do concurrent (dt = 1:MAX_DELTA_T+1, state = 1:NUM_STATES)
            cfn_error(dt, state) = jacknife_error(cfn(dt, :, state), cfn_avg(dt, state))
        enddo
    end subroutine

    ! Calculate effective mass exactly from 3 neighbouring correlation function data points
    pure function get_effective_mass_exact(cfn) result(m_eff)
        implicit none
        real(real64), intent(in) :: cfn(-1:1)
        real(real64) :: m_eff, x

        ! Calculate argument of arcosh function
        x = (cfn(1) + cfn(-1))/(2*cfn(0))

        ! Determine if arcosh(x) exists. If it does not, assign m_eff = 0.0
        if (x < 1) then
            m_eff = 0.0
        else
            m_eff = acosh(x)
        endif
    end function

    ! Calculate effective mass numerically using ratio of 2 neighbouring correlation function data points
    pure function get_effective_mass_fit(cfn, t, rel_tol, abs_tol, max_iter) result(m_eff)
        implicit none
        integer, intent(in) :: t
        real(real64), intent(in) :: cfn(t-1:t)
        real(real64), intent(in), optional :: rel_tol, abs_tol
        integer, intent(in), optional :: max_iter
        real(real64) :: m_eff

        real(real64) :: dt, ratio, rtol, atol, x, x_trial, width, low, high, F, dF
        integer :: max_iterations, iter

        ! Check t is valid
        if (t < 1 .or. t > MAX_DELTA_T) then
            error stop "[Error]    t invalid - must be in range [1, N_t/2]"
        endif

        ! Calculate dt = L_t/2 - t
        dt = real(MAX_DELTA_T) - real(t)

        ! Compute correlation function ratio
        ratio = cfn(t-1) / cfn(t)

        ! Check correlation function is falling
        if (ratio < 1) then
            m_eff = 0.0
            return
        endif

        ! Set default parameters
        if (present(rel_tol)) then
            rtol = rel_tol
        else
            rtol = 1e-13
        endif
        if (present(abs_tol)) then
            atol = abs_tol
        else
            atol = 1e-14
        endif
        if (present(max_iter)) then
            max_iterations = max_iter
        else
            max_iterations = 100
        endif

        ! Set initial bracket boundaries
        low = log(ratio)
        high = acosh(ratio)

        ! Set initial estimate as midpoint of bracket
        x = (low + high) / 2

        ! Conduct safeguarded Newton-Raphson iteration
        do iter = 1, max_iterations
            ! Compute F(x)
            F = x + log(1.0 + exp(-2.0 * (dt + 1) * x)) - log(1.0 + exp(-2.0 * dt * x)) - log(ratio)

            ! Update bracket
            if (F < 0) then
                low = x
            elseif (F > 0) then
                high = x
            else
                m_eff = x
                return
            endif

            ! Compute bracket width
            width = high - low

            ! Check for convergence
            if (width <= 2.0 * (atol + rtol * (low + high) / 2.0)) then
                m_eff = (low + high) / 2
                return
            endif

            ! Compute F'(x)
            dF = (dt + 1) * tanh((dt + 1) * x) - dt * tanh(dt * x)

            ! Produce trial update to x using Newton's method
            x_trial = x - F / dF

            ! Accept trial update if it is within the bracket. If not, use bisection to update x.
            if (x_trial > low .and. x_trial < high) then
                x = x_trial
            else
                x = (low + high) / 2
            endif
        enddo

        ! Report error if process did not converge
        error stop "[Error]    Numerical solver for effective mass did not converge"
    end function

    ! Calculate effective masses and errors from normalised correlation functions
    subroutine get_effective_masses(cfn, cfn_avg, effective_mass, effective_mass_avg, effective_mass_error, fit_mode)
        implicit none
        real(real64), intent(in) :: cfn(:,:), cfn_avg(:)
        real(real64), intent(out) :: effective_mass(:,:), effective_mass_avg(:), effective_mass_error(:)
        logical, intent(in), optional :: fit_mode

        integer :: dt, bin

        ! Check dimensions
        if (any(shape(cfn) /= [MAX_DELTA_T+1, NUM_BINS])) then
            write(*, '(a, a)') "[Error][get_effective_masses]    cfn must have shape", &
            " [MAX_DELTA_T+1, NUM_BINS]"
            error stop
        endif

        if (any(shape(cfn_avg) /= [MAX_DELTA_T+1])) then
            write(*, '(a, a)') "[Error][get_effective_masses]    cfn_avg must have shape", &
            " [MAX_DELTA_T+1]"
            error stop
        endif

        if (any(shape(effective_mass) /= [MAX_DELTA_T, NUM_BINS])) then
            write(*, '(a, a)') "[Error][get_effective_masses]    effective_mass must have shape", &
            " [MAX_DELTA_T, NUM_BINS]"
            error stop
        endif

        if (any(shape(effective_mass_avg) /= [MAX_DELTA_T])) then
            write(*, '(a, a)') "[Error][get_effective_masses]    effective_mass_avg must have shape", &
            " [MAX_DELTA_T]"
            error stop
        endif

        if (any(shape(effective_mass_error) /= [MAX_DELTA_T])) then
            write(*, '(a, a)') "[Error][get_effective_masses]    effective_mass_error must have shape", &
            " [MAX_DELTA_T]"
            error stop
        endif

        ! Calculate effective masses for all time steps and states
        ! Use effective mass mode requested - default to cosh fit
        if (present(fit_mode) .and. .not.fit_mode) then
            do concurrent (dt = 1:MAX_DELTA_T-1)
                effective_mass_avg(dt) = get_effective_mass_exact(cfn_avg(dt:dt+2))
            enddo

            do concurrent (dt = 1:MAX_DELTA_T-1, bin = 1:NUM_BINS)
                effective_mass(dt, bin) = get_effective_mass_exact(cfn(dt:dt+2, bin))
            enddo

            effective_mass_avg(MAX_DELTA_T) = get_effective_mass_exact(&
            [cfn_avg(MAX_DELTA_T-1), cfn_avg(MAX_DELTA_T), cfn_avg(MAX_DELTA_T-1)])

            do concurrent (bin = 1:NUM_BINS)
                effective_mass(MAX_DELTA_T, bin) = get_effective_mass_exact(&
                [cfn(MAX_DELTA_T-1, bin), cfn(MAX_DELTA_T, bin), cfn(MAX_DELTA_T-1, bin)])
            enddo
        else
            do concurrent (dt = 1:MAX_DELTA_T)
                effective_mass_avg(dt) = get_effective_mass_fit(cfn_avg(dt:dt+1), dt)
            enddo

            do concurrent (dt = 1:MAX_DELTA_T, bin = 1:NUM_BINS)
                effective_mass(dt, bin) = get_effective_mass_fit(cfn(dt:dt+1, bin), dt)
            enddo
        endif

        ! Calculate errors on effective masses
        do concurrent (dt = 1:MAX_DELTA_T)
            effective_mass_error(dt) = jacknife_error(effective_mass(dt, :), effective_mass_avg(dt))
        enddo
    end subroutine

    ! Get effective masses for all states
    subroutine get_effective_masses_all_states(cfn, cfn_avg, &
        effective_mass, effective_mass_avg, effective_mass_error, fit_mode)
        implicit none
        real(real64), intent(in) :: cfn(:,:,:), cfn_avg(:,:)
        real(real64), allocatable, intent(out) :: effective_mass(:,:,:), effective_mass_avg(:,:), &
        effective_mass_error(:,:)
        logical, intent(in), optional :: fit_mode

        integer :: i

        ! Check dimensions
        if (any(shape(cfn) /= [MAX_DELTA_T+1, NUM_BINS, NUM_STATES])) then
            write(*, '(a, a)') "[Error][get_effective_masses]    cfn must have shape", &
            " [MAX_DELTA_T+1, NUM_BINS, NUM_STATES]"
            error stop
        endif

        if (any(shape(cfn_avg) /= [MAX_DELTA_T+1, NUM_STATES])) then
            write(*, '(a, a)') "[Error][get_effective_masses]    cfn_avg must have shape", &
            " [MAX_DELTA_T+1, NUM_STATES]"
            error stop
        endif

        ! Allocate effecive mass arrays
        allocate(effective_mass(MAX_DELTA_T, NUM_BINS, NUM_STATES), &
        effective_mass_avg(MAX_DELTA_T, NUM_STATES), effective_mass_error(MAX_DELTA_T, NUM_STATES))

        ! Calculate effective masses
        do i = 1, NUM_STATES
            if (present(fit_mode)) then
                call get_effective_masses(cfn(:,:,i), cfn_avg(:,i), &
                effective_mass(:,:,i), effective_mass_avg(:,i), effective_mass_error(:,i), fit_mode)
            else
                call get_effective_masses(cfn(:,:,i), cfn_avg(:,i), &
                effective_mass(:,:,i), effective_mass_avg(:,i), effective_mass_error(:,i))
            endif
        enddo
    end subroutine

    ! Output effective masses from a given correlation function
    subroutine output_effective_masses(cfn, cfn_avg, fit_mode)
        implicit none
        real(real64), intent(in) :: cfn(:,:), cfn_avg(:)
        logical, intent(in), optional :: fit_mode

        real(real64), allocatable :: effective_mass(:,:), effective_mass_avg(:), effective_mass_errors(:), &
        cfn_norm(:,:), cfn_avg_norm(:), cfn_error(:)
        integer :: i, b, delta_t

        ! Allocate temporary arrays
        allocate(&
            cfn_norm(size(cfn, dim=1), size(cfn, dim=2)), &
            cfn_avg_norm(size(cfn_avg)), &
            cfn_error(size(cfn_avg)), &
            effective_mass(size(cfn, dim=1)-1, size(cfn, dim=2)), &
            effective_mass_avg(size(cfn_avg)-1), &
            effective_mass_errors(size(cfn_avg)-1)&
        )

        ! Calculate effective masses and errors
        call get_effective_masses(cfn, cfn_avg, &
        effective_mass, effective_mass_avg, effective_mass_errors, fit_mode)

        ! Normalise cfn bins
        cfn_avg_norm = cfn_avg / cfn_avg(1)
        do b = 1, size(cfn, dim=2)
            cfn_norm(:, b) = cfn(:, b) / cfn(1, b)
        enddo

        ! Calculate errors on cfn function
        do delta_t = 1, size(cfn_avg)
            cfn_error(delta_t) = jacknife_error(cfn_norm(delta_t, :), cfn_avg_norm(delta_t))
        enddo

        ! Output effective masses and errors
        write(6, '(a, i0, a, f10.8, a, f10.8)') "delta t = ", 0, "  cfn = ",&
        cfn_avg_norm(1), "  error = ", cfn_error(1)
        do i = 1, 7
            write(6, '(a, i0, 4(a, f10.8))') "delta t = ", i, "  cfn = ",&
            cfn_avg_norm(i+1), "  error = ", cfn_error(i+1), "  m_eff = ",&
            effective_mass_avg(i), "  error = ", effective_mass_errors(i)
        enddo
        do i = 1, 7
            write(6, '(a, i0, a, f10.8, a, f10.8, a)') &
            "(", i, ",", effective_mass_avg(i), ") +- (0,", effective_mass_errors(i), ")"
        enddo
    end subroutine

    ! Output correlation functions and effective masses with errors
    subroutine output_results(&
        cfn_avg, &
        cfn_error, &
        effective_mass_avg, &
        effective_mass_error, &
        mass_bound, &
        mass_bound_avg, &
        max_dt&
        )
        real(real64), intent(in) :: cfn_avg(:,:), cfn_error(:,:), &
        effective_mass_avg(:,:), effective_mass_error(:,:)
        real(real64), intent(in) :: mass_bound(:,:), mass_bound_avg(:)
        integer, intent(in), optional :: max_dt

        real(real64) :: mass_bound_error
        integer :: i, state, dt, maximum_seperation

        ! Set default max_dt to 7
        if (present(max_dt)) then
            maximum_seperation = max_dt
        else
            maximum_seperation = 7
        endif

        ! Check dimensions
        if (any(shape(mass_bound) /= [NUM_STATES, NUM_BINS])) then
            write(*, '(a)') "[Error][output_results]    mass_bound must have shape [NUM_STATES, NUM_BINS]"
            error stop
        endif

        if (size(mass_bound_avg) /= NUM_STATES) then
            write(*, '(a)') "[Error][output_results]    mass_bound_avg must have size NUM_STATES"
            error stop
        endif

        if (any(shape(cfn_avg) /= [MAX_DELTA_T+1, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_results]    cfn_avg must have shape", &
            " [MAX_DELTA_T+1, k]"
            error stop
        endif

        if (any(shape(cfn_error) /= [MAX_DELTA_T+1, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_results]    cfn_error must have shape", &
            " [MAX_DELTA_T+1, k]"
            error stop
        endif

        if (any(shape(effective_mass_avg) /= [MAX_DELTA_T, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_results]    effective_mass_avg must have shape", &
            " [MAX_DELTA_T, k]"
            error stop
        endif

        if (any(shape(effective_mass_error) /= [MAX_DELTA_T, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_results]    effective_mass_error must have shape", &
            " [MAX_DELTA_T, k]"
            error stop
        endif

        ! Output correlation functions and effective masses fo each state in turn. Iterate through arrays in reverse order, as the lightest state is the last in each array
        state = 0
        do i = NUM_STATES, 1, -1
            ! Output state identifier
            print *, ""
            write(*, '(a)') "--------------------------------------------------"
            if (state == 0) then
                write(*, '(a)') "Ground state"
            else
                write(*, '(a, i0)') "Excited state ", state
            endif

            ! Output mass upper bound and error
            mass_bound_error = jacknife_error(mass_bound(i, :), mass_bound_avg(i))
            write(*, '(2(a, f6.4))') "Mass upper bound:    ", mass_bound_avg(i), " +- ", mass_bound_error
            write(*, '(a)') "--------------------------------------------------"

            ! Output table header row
            write(*, '(a)') "dt    cfn         error       m_eff       error   "
            write(*, '(a)') "--------------------------------------------------"

            ! Output correlation function at 0 seperation with errors
            write(*, '(i2, 2(a, f8.6), a)') 0, "    ", cfn_avg(1, i), "    ", cfn_error(1, i), &
            "    ########    ########"

            ! Output correlation functions and effective masses with errors upto supplied maximum seperation
            do dt = 1, maximum_seperation
                write(*, '(i2, 4(a, f8.6))') dt, "    ", cfn_avg(dt+1, i), "    ", cfn_error(dt+1, i), &
                "    ", effective_mass_avg(dt, i), "    ", effective_mass_error(dt, i)
            enddo

            ! Increment state counter
            state = state + 1
        enddo
    end subroutine


    ! ---------------------------------- Correlated cosh fitting functions ---------------------------------- !

    ! Cosh function correlation functions should be fitted to
    pure function cosh_fit(t, m)
        implicit none

        integer, intent(in) :: t
        real(real64), intent(in) :: m
        real(real64) :: cosh_fit

        cosh_fit = exp(-m * real(t, kind=real64)) + exp(-m * (real(LT - t, kind=real64)))
    end function

    ! Derivate of cosh function wrt m
    pure function dcosh_fit(t, m)
        implicit none

        integer, intent(in) :: t
        real(real64), intent(in) :: m
        real(real64) :: dcosh_fit

        dcosh_fit = -(real(t, kind=real64) * exp(-m * real(t, kind=real64)) &
        + real(LT - t, kind=real64) * exp(-m * (real(LT - t, kind=real64))))
    end function

    ! Second derivate of cosh function wrt m
    pure function d2cosh_fit(t, m)
        implicit none

        integer, intent(in) :: t
        real(real64), intent(in) :: m
        real(real64) :: d2cosh_fit

        d2cosh_fit = (real(t, kind=real64)**2) * exp(-m * real(t, kind=real64)) &
        + (real(LT - t, kind=real64)**2) * exp(-m * (real(LT - t, kind=real64)))
    end function

    ! Construct covariance matrix from normalised correlation functions and Jackknife bins
    subroutine get_covariance_matrix(jackknife_bins, data, covariance_matrix)
        implicit none
        real(real64), intent(in) :: jackknife_bins(:,:), data(:)
        real(real64), intent(out) :: covariance_matrix(:,:)

        integer :: t1, t2, ndata

        ! Get number of data points
        ndata = size(data)

        ! Check sizes of arrays
        if (any(shape(jackknife_bins) /= [ndata, NUM_BINS])) then
            write(*, '(a, a)') "[Error][get_covariance_matrix]    ", &
            "jackknife_bins must have shape [ndata, NUM_BINS]"
            stop
        endif

        if (any(shape(covariance_matrix) /= [ndata, ndata])) then
            write(*, '(a, a)') "[Error][get_covariance_matrix]    ", &
            "covariance_matrix must have shape [ndata, ndata]"
        endif

        ! Construct covariance matrix from jackknife samples
        covariance_matrix = 0.0d0
        do concurrent (t1 = 1:ndata, t2 = 1:ndata)
            covariance_matrix(t1, t2) &
            = sum((jackknife_bins(t1, :) - data(t1)) * (jackknife_bins(t2, :) - data(t2)))
        enddo
        covariance_matrix = covariance_matrix * real(NUM_BINS - 1, kind=real64) / real(NUM_BINS, kind=real64)
    end subroutine

    ! Diagonalise a window of the covariance matrix
    subroutine diagonalise_covariance_matrix(covariance_matrix, t_min, t_max, eigenvalues, eigenvectors, base)
        implicit none
        real(real64), intent(in) :: covariance_matrix(:,:)
        integer, intent(in) :: t_min, t_max
        integer, intent(in), optional :: base
        real(real64), intent(out) :: eigenvectors(:,:), eigenvalues(:)

        integer :: window_size, ndata, t_min_, t_max_

        ! Get size of window from [t_min, t_max]
        window_size = t_max - t_min + 1
        if (window_size <= 0) then
            write(*, '(a, a)') "[Error][diagonalise_covariance_matrix]    ", &
            "window cannot have size <= 0"
        endif

        ! Modify t_min and t_max if covariance_matrix is not one-based
        if (present(base)) then
            t_min_ = t_min - base + 1
            t_max_ = t_max - base + 1
        else
            t_min_ = t_min
            t_max_ = t_max
        endif

        ! Check sizes of other arrays
        ndata = size(covariance_matrix, dim=1)
        if (any(shape(covariance_matrix) /= [ndata, ndata])) then
            write(*, '(a, a)') "[Error][diagonalise_covariance_matrix]    ", &
            "covariance_matrix must have shape [ndata, ndata]"
        endif

        if (any(shape(eigenvectors) /= [window_size, window_size])) then
            write(*, '(a, a)') "[Error][diagonalise_covariance_matrix]    ", &
            "eigenvectors must have shape [window size, window_size]"
        endif

        if (size(eigenvalues) /= window_size) then
            write(*, '(a, a)') "[Error][diagonalise_covariance_matrix]    ", &
            "eigenvalues must have shape [window size]"
        endif

        ! Diagnoalise covariance matrix
        call eigenpairs(covariance_matrix(t_min_:t_max_, t_min_:t_max_), eigenvalues, eigenvectors)

        ! Check eigenvalues are well-conditioned
        if (any(.not. ieee_is_finite(eigenvalues))) then
            write(*, '(a, 4x, a)') "[Error][diagnonalise_covariance_matrix]", &
            "Non-finite covariance eigenvalue"
            error stop
        endif
        if (any(eigenvalues <= 0.0_real64)) then
            write(*, '(a, 4x, a)') "[Error][diagnoalise_covariance_matrix]", &
            "Covariance not positive definite"
            error stop
        endif
        if (minval(eigenvalues) < epsilon(1.0_real64) * maxval(eigenvalues)) then
            write(*, '(a, 4x, a)') "[Warning][diagonalise_covariance_matrix]", &
            "Condition number of covariance matrix of order machine precision"
        endif
    end subroutine

    ! Vector representing (derivative of) cosh function in given t-window in eigenbasis given
    function transformed_cosh_vector(t_min, t_max, m, eigenvectors, cosh_derivative)
        implicit none

        interface
            pure function cosh_derivative(time, mass)
                use iso_fortran_env, only: real64
                implicit none
                integer, intent(in) :: time
                real(real64), intent(in) :: mass
                real(real64) :: cosh_derivative
            end function
        end interface

        integer, intent(in) :: t_min, t_max
        real(real64), intent(in) :: m, eigenvectors(t_min:t_max,t_min:t_max)
        real(real64) :: transformed_cosh_vector(t_min:t_max)

        real(real64) :: cosh_derivative_vector(t_min:t_max)
        integer :: t

        ! Fill vector with (derivative of) cosh function evaluated at relevant t-values
        do concurrent (t = t_min:t_max)
            cosh_derivative_vector(t) = cosh_derivative(t, m)
        enddo

        ! Transform vector into eigenbasis: L^{1/2} u(m) = U^T g(m)
        transformed_cosh_vector = matmul(transpose(eigenvectors), cosh_derivative_vector)
    end function

    ! Vector representing correlation function in eigenbasis given
    function transformed_cfn(t_min, t_max, eigenvectors, cfn)
        implicit none

        integer, intent(in) :: t_min, t_max
        real(real64), intent(in) :: cfn(0:MAX_DELTA_T), eigenvectors(t_min:t_max,t_min:t_max)
        real(real64) :: transformed_cfn(t_min:t_max)

        ! Transform t-window of correlation function into eigenbasis: L^{1/2} y = U^T C
        transformed_cfn = matmul(transpose(eigenvectors), cfn(t_min:t_max))
    end function

    ! Compute the function F(m) = |u(m)| (y \cdot \hat{u}(m)) and its derivative. F(m) is the function whose roots correspond to minima of the correlated chi-squared (at the optimum cosh amplitude) for a given t-window.
    subroutine get_F(t_min, t_max, m, eigenvalues, eigenvectors, transformed_data, F, dF, F_scale, dF_scale)
        implicit none

        integer, intent(in) :: t_min, t_max
        real(real64), intent(in) :: m, eigenvalues(t_min:t_max), eigenvectors(t_min:t_max,t_min:t_max), &
        transformed_data(t_min:t_max)
        real(real64), intent(out) :: F
        real(real64), intent(out), optional :: dF, F_scale, dF_scale

        real(real64) :: transformed_model(t_min:t_max), dtransformed_model(t_min:t_max), &
        d2transformed_model(t_min:t_max), U, dU, d2U, Y, dY, d2Y, F_fraction_term, dF_fraction_term
        integer :: t

        ! Get model vector and derivatives in eigenbasis
        transformed_model = transformed_cosh_vector(t_min, t_max, m, eigenvectors, cosh_fit)
        dtransformed_model = transformed_cosh_vector(t_min, t_max, m, eigenvectors, dcosh_fit)

        ! Second derivatives only need to be calculated if F'(m) is required
        if (present(dF) .or. present(dF_scale)) then
            d2transformed_model = transformed_cosh_vector(t_min, t_max, m, eigenvectors, d2cosh_fit)
        endif

        ! Get variables U, U', U'', Y, Y', Y'' in which we express F(m) and F'(m)
        U = 0.0
        dU = 0.0
        d2U = 0.0
        Y = 0.0
        dY = 0.0
        d2Y = 0.0
        do t = t_min, t_max
            ! U = u(m) * u(m)
            U = U + transformed_model(t) ** 2 / eigenvalues(t)

            ! Y = y * u(m)
            Y = Y + transformed_data(t) * transformed_model(t) / eigenvalues(t)

            ! U' = 2 (u'(m) * u(m))
            dU = dU + 2 * dtransformed_model(t) * transformed_model(t) / eigenvalues(t)

            ! Y' = y * u'(m)
            dY = dY + transformed_data(t) * dtransformed_model(t) / eigenvalues(t)

            ! Second derivatives only need to be calculated if F'(m) is required
            if (present(dF) .or. present(dF_scale)) then
                ! U'' = 2 (u''(m) * u(m) + u'(m) * u'(m))
                d2U = d2U + 2 * (d2transformed_model(t) * transformed_model(t) + dtransformed_model(t) ** 2) &
                / eigenvalues(t)

                ! Y'' = y * u''(m)
                d2Y = d2Y + transformed_data(t) * d2transformed_model(t) / eigenvalues(t)
            endif
        enddo

        ! Calculate F(m)
        F_fraction_term = (dU * Y) / (2 * U)
        F = dY - F_fraction_term

        ! Calculate F'(m) if required
        if (present(dF)) then
            dF_fraction_term = (U * d2U * Y + U * dU * dY - dU**2 * Y) / (2 * U**2)
            dF = d2Y - dF_fraction_term
        endif

        ! Calculate scale of F(m)
        if (present(F_scale)) then
            F_scale = abs(dY) + abs(F_fraction_term)
        endif

        ! Calculate scale of F'(m)
        if (present(dF_scale)) then
            if (.not. present(dF)) then
                dF_fraction_term = (U * d2U * Y + U * dU * dY - dU**2 * Y) / (2 * U**2)
            endif
            dF_scale = abs(d2Y) + abs(dF_fraction_term)
        endif
    end subroutine

    ! Compute the correlated chi-squared of a given model state mass at the optimal cosh amplitude
    function get_chi_squared(t_min, t_max, m, eigenvalues, eigenvectors, transformed_data) &
        result(chi_squared)
        implicit none

        integer, intent(in) :: t_min, t_max
        real(real64), intent(in) :: m, eigenvalues(t_min:t_max), eigenvectors(t_min:t_max,t_min:t_max), &
        transformed_data(t_min:t_max)
        real(real64) :: chi_squared

        real(real64) :: transformed_model(t_min:t_max), U, Y, A
        integer :: t

        ! Get model vector in eigenbasis
        transformed_model = transformed_cosh_vector(t_min, t_max, m, eigenvectors, cosh_fit)

        ! Get variables U, Y, A in which we express chi-squared
        U = 0.0
        Y = 0.0
        do t = t_min, t_max
            ! U = u(m) * u(m)
            U = U + transformed_model(t) ** 2 / eigenvalues(t)

            ! Y = y * u(m)
            Y = Y + transformed_data(t) * transformed_model(t) / eigenvalues(t)
        enddo

        ! Calculate chi-squared in a numerically stable way
        A = Y / U
        chi_squared = sum( &
            (transformed_data - A * transformed_model)**2 / eigenvalues &
        )
    end function

    ! Find the mass value that minimises the correlated chi-squared over a given mass range by using a Newton-bisection algorithm to find a zero of F(m) within the given range
    subroutine minimise_chi_squared(t_min, t_max, eigenvalues, eigenvectors, transformed_data, mass_bracket, &
        mass, chi_squared, rel_tol, abs_tol, max_iter, info)
        implicit none

        integer, intent(in) :: t_min, t_max
        real(real64), intent(in) :: eigenvalues(t_min:t_max), eigenvectors(t_min:t_max, t_min:t_max), &
        transformed_data(t_min:t_max), mass_bracket(2)
        real(real64), intent(out) :: mass, chi_squared
        real(real64), intent(in), optional :: rel_tol, abs_tol
        integer, intent(in), optional :: max_iter
        integer, intent(out), optional :: info

        real(real64) :: rtol, atol, low, high, x, x_newton, x_bisection, width, F, dF, F_low, F_high
        integer :: max_iterations, iter
        logical :: converged

        ! Set default parameters
        if (present(rel_tol)) then
            rtol = rel_tol
        else
            rtol = 1e-13
        endif
        if (present(abs_tol)) then
            atol = abs_tol
        else
            atol = 1e-14
        endif
        if (present(max_iter)) then
            max_iterations = max_iter
        else
            max_iterations = 100
        endif

        ! Set initial bracket boundaries
        low = mass_bracket(1)
        high = mass_bracket(2)

        ! Set initial estimate as midpoint of bracket
        x = (low + high) / 2

        ! Determine if F is rising or falling in the given interval
        call get_F(t_min, t_max, low, eigenvalues, eigenvectors, transformed_data, F_low)
        call get_F(t_min, t_max, high, eigenvalues, eigenvectors, transformed_data, F_high)
        if (F_low * F_high > 0.0_real64) then
            write(*, '(a, 4x, a)') "[Error][minimise_chi_squared]", &
            "No root exists in mass bracket given"
            error stop
        endif

        ! Conduct safeguarded Newton-Raphson iteration
        converged = .false.
        do iter = 1, max_iterations
            ! Compute F(m) and F'(m)
            call get_F(t_min, t_max, x, eigenvalues, eigenvectors, transformed_data, F, dF)

            ! Update bracket
            if (sgn(F) == sgn(F_low)) then
                low = x
            elseif (sgn(F) == sgn(F_high)) then
                high = x
            else
                mass = x
                converged = .true.
                exit
            endif

            ! Compute bracket width
            width = high - low

            ! Check for convergence
            if (width <= 2.0 * (atol + rtol * (low + high) / 2.0)) then
                mass = (low + high) / 2
                converged = .true.
                exit
            endif

            ! Update x using either Newton's method or bisection
            ! Safeguard x by checking size of derivative and update to x via Newton's method. If Newton's update will give a NaN value, use bisection.
            x_bisection = (low + high) / 2.0_real64
            if (abs(dF) > epsilon(1.0_real64)) then
                ! Produce trial update to x using Newton's method
                x_newton = x - F / dF

                ! Accept trial update if it is within the bracket. If not, use bisection to update x.
                if (ieee_is_finite(x_newton)) then
                    if (x_newton > low + 0.05 * width .and. x_newton < high - 0.05 * width) then
                        x = x_newton
                    else
                        x = x_bisection
                    endif
                else
                    x = x_bisection
                endif
            else
                x = x_bisection
            endif
        enddo

        ! Report error if process did not converge, and output x-value found at last itertaion
        if (.not.converged) then
            write(*, '(a, 4x, a, f6.4, a, f6.4)') "[Warning][minimise_chi_squared]", &
            "Minimum of correlated chi squared could not be found inside the bracket: [", &
            mass_bracket(1), ", ", mass_bracket(2)
            mass = x
        endif

        ! Calculate correlated chi-squared and report results
        chi_squared = get_chi_squared(t_min, t_max, mass, eigenvalues, eigenvectors, transformed_data)

        ! Output info status if requested
        if (present(info)) then
            if (converged) then
                info = 0
            else
                info = 1
            endif
        endif
    end subroutine

    ! Fit a given correlation function over a given t-window to a cosh function by finding the global minimum of the correlated chi-squared function over a mass range between m=0 and a supplied mass upper bound, which should be as a result of the variational calculation
    subroutine fit_cfn(t_min, t_max, cfn, covariance_matrix, mass_upper_bound, &
        mass, chi_squared, course_scan_size)
        implicit none

        integer, intent(in) :: t_min, t_max
        real(real64), intent(in) :: cfn(0:MAX_DELTA_T), covariance_matrix(0:MAX_DELTA_T, 0:MAX_DELTA_T), &
        mass_upper_bound
        real(real64), intent(out) :: mass, chi_squared
        integer, intent(in), optional :: course_scan_size

        real(real64) :: eigenvalues(t_min:t_max), eigenvectors(t_min:t_max, t_min:t_max), &
        transformed_data(t_min:t_max)
        real(real64), allocatable :: mass_scan(:), F_scan(:,:), mass_brackets(:,:), &
        mass_values(:), chi_squared_values(:)
        integer, allocatable :: bracket_indices(:), bracket_steps(:), error_codes(:)
        integer :: course_scan_size_, t_min_, t_max_, num_minima, i, k, mass_loc, step

        ! Set default course scan size
        if (present(course_scan_size)) then
            course_scan_size_ = course_scan_size
        else
            course_scan_size_ = 200
        endif

        ! Validate input parameters
        ! Set minimum course scan size
        if (course_scan_size_ < 20) then
            course_scan_size_ = 20
        endif
        ! Check t_min >= 0
        t_min_ = t_min
        if (t_min_ < 0) then
            t_min_ = 0
        endif
        ! Check t_max <= MAX_DELTA_T
        t_max_ = t_max
        if (t_max_ > MAX_DELTA_T) then
            t_max_ = MAX_DELTA_T
        endif
        ! Check t_min < t_max, and that there are at least 3 data points in the fitting window. If not, throw and error.
        if (t_min_ + 2 > t_max_) then
            write(*, '(a, 4x, a)') "[Error][fit_cfn]", &
            "Must be at least 3 data points in fitting window"
            error stop
        endif
        ! Check mass upper bound is finite and strictly positive
        if (ieee_is_finite(mass_upper_bound)) then
            if (mass_upper_bound <= 0.0_real64) then
                write(*, '(a, 4x, a)') "[Error][fit_cfn]", &
                "mass_upper_bound must be positive"
                error stop
            endif
        else
            write(*, '(a, 4x, a)') "[Error][fit_cfn]", &
            "mass_upper_bound must be finite"
            error stop
        endif

        ! Allocate arrays for course scan
        allocate(mass_scan(course_scan_size_), F_scan(2, course_scan_size_))

        ! Get eigenvalues and eigenvectors of covariance matrix
        call diagonalise_covariance_matrix(covariance_matrix, t_min_, t_max_, eigenvalues, eigenvectors, base=0)

        ! Transform correlation function window into eigenbasis of the covariance matrix
        transformed_data = transformed_cfn(t_min_, t_max_, eigenvectors, cfn)

        ! Generate an equally-spaced course grid of mass values in the range [0, m_max]
        mass_scan = linspace(0.0_real64, mass_upper_bound, course_scan_size_)

        ! Evaluate F over all masses in course grid
        do i = 1, course_scan_size_
            call get_F(t_min_, t_max_, mass_scan(i), eigenvalues, eigenvectors, transformed_data, &
            F_scan(1, i), F_scale=F_scan(2, i))
        enddo


        !! Find mass brackets by finding pairs of mass values over which F(m) changes sign
        ! Find indices of mass values i where there is a minimum of chi-squared in the range [m(i), m(i+1)]
        allocate(bracket_indices(2*course_scan_size_), bracket_steps(2*course_scan_size_))
        bracket_indices = -1
        bracket_steps = -1
        k = 0
        do i = 1, course_scan_size_ - 1
            ! Check if a course grid point has almost exactly found a zero of F
            if (abs(F_scan(1, i)) <  1.0e-10_real64 * F_scan(2, i) .and. i /= 1) then
                ! If signs of F(m_i-1) and F(m_i+1) differ, add this as a bracket
                if ((F_scan(1, i-1) < 0.0_real64 .and. F_scan(1, i+1) > 0.0_real64) .or. &
                    (F_scan(1, i-1) > 0.0_real64 .and. F_scan(1, i+1) < 0.0_real64)) then
                    k = k + 1
                    bracket_indices(k) = i-1
                    bracket_steps(k) = 2
                endif
            endif
            ! Check if interval [m(i), m(i+1)] contians a root of F
            if ((F_scan(1, i) < 0.0_real64 .and. F_scan(1, i+1) > 0.0_real64) .or. &
                (F_scan(1, i) > 0.0_real64 .and. F_scan(1, i+1) < 0.0_real64)) then
                k = k + 1
                bracket_indices(k) = i
                bracket_steps(k) = 1
            endif
        enddo

        ! Check the algorithm has found at least one minimum
        num_minima = count(bracket_indices /= -1)
        if (num_minima /= 0) then
            ! Evaluate mass brackets that contain chi-squared minima
            allocate(mass_brackets(2, num_minima))
            do k = 1, num_minima
                i = bracket_indices(k)
                step = bracket_steps(k)
                mass_brackets(1, k) = mass_scan(i)
                mass_brackets(2, k) = mass_scan(i+step)
            enddo
        endif


        !! Run a Newton-bisection algorithm on each of these brackets to identify a root of F(m), and hence a minimim of chi-squared
        ! Save mass and chi-squared values of end-points of search space
        allocate(mass_values(0:num_minima+1), chi_squared_values(0:num_minima+1), error_codes(0:num_minima+1))
        ! Starting mass
        mass_values(0) = 0.0_real64
        chi_squared_values(0) &
        = get_chi_squared(t_min_, t_max_, 0.0_real64, eigenvalues, eigenvectors, transformed_data)
        error_codes(0) = 0
        ! Stopping mass
        mass_values(num_minima+1) = mass_upper_bound
        chi_squared_values(num_minima+1) &
        = get_chi_squared(t_min_, t_max_, mass_upper_bound, eigenvalues, eigenvectors, transformed_data)
        error_codes(num_minima+1) = 0

        ! Save mass and chi-squared values of minima of chi-squared by using a Newton-bisection algorithm to solve for roots of F(m) in the intervals determined above. Discard points that did not converge by setting chi-squared value to be very large.
        do k = 1, num_minima
            call minimise_chi_squared(t_min_, t_max_, eigenvalues, eigenvectors, transformed_data, &
            mass_brackets(:,k), mass_values(k), chi_squared_values(k), info=error_codes(k))
            if (error_codes(k) /= 0) then
                chi_squared_values(k) = huge(1.0_real64)
            endif
        enddo


        !! Output the best-fit value of the mass (for this t-window) by selecting the minimum with the minimal chi-squared. Output a warning if this is found to be one of the end-points of the search space.
        ! Find location of minimal chi-squared in list of values
        mass_loc = minloc(chi_squared_values, 1) - 1

        ! Output warning if this is an end-point of the search space
        if (mass_loc == 0 .or. mass_loc == num_minima+1) then
            write(*, '(a, 4x, a)') "[Warning][fit_cfn]", &
            "Minimum chi-squared value found at boundary of input mass range"
        endif

        ! Output mass and chi-squared values at this minimum
        mass = mass_values(mass_loc)
        chi_squared = chi_squared_values(mass_loc)

        ! Output a warning if mass value with minimum chi-squared did not converge
        if (error_codes(mass_loc) /= 0) then
            write(*, '(a, 4x, a)') "[Warning][fit_cfn]", &
            "Mass value found by fit_cfn did not converge"
        endif
    end subroutine

    ! Fit data (and jackknife bins) with eigendecomposition of covariance matrix to a linear function
    subroutine constant_fit(input_data, intercept, intercept_error, &
        chi_squared, jackknife_bins, eigenvalues, eigenvectors)
        implicit none

        real(real64), intent(in) :: input_data(:)
        real(real64), intent(in), optional :: jackknife_bins(:,:), eigenvalues(:), eigenvectors(:,:)
        real(real64), intent(out) :: intercept, intercept_error
        real(real64), intent(out), optional :: chi_squared

        integer :: ndata, nbins, bin
        real(real64), allocatable :: data_transformed(:), one_transformed(:), &
        bins_transformed(:,:), one(:), T_bins(:), intercept_bins(:)
        real(real64) :: S, T_data

        ! Get size of data field and number of jackknife bins, if supplied
        ndata = size(input_data)
        if (present(jackknife_bins)) nbins = size(jackknife_bins, dim=2)

        ! Validation checks
        if (ndata < 2) then
            write(*, '(a, 4x, a)') "[Error][constant_fit]", &
            "At least two x-values must be supplied"
            error stop
        endif
        if (present(jackknife_bins)) then
            if (nbins < 2) then
                write(*, '(a, 4x, a)') "[Error][constant_fit]", &
                "At least 2 jackknife bins must be supplied"
                error stop
            endif
        endif
        if (present(jackknife_bins)) then
            if (any(shape(jackknife_bins) /= [ndata, nbins])) then
                write(*, '(a, 4x, a)') "[Error][constant_fit]", &
                "jackknife_bins must have shape [ndata, nbins]"
                error stop
            endif
        endif
        if (present(eigenvalues)) then
            if (any(shape(eigenvalues) /= [ndata])) then
                write(*, '(a, 4x, a)') "[Error][constant_fit]", &
                "eigenvalues must have shape [ndata]"
                error stop
            endif
        endif
        if (present(eigenvectors)) then
            if (any(shape(eigenvectors) /= [ndata, ndata])) then
                write(*, '(a, 4x, a)') "[Error][constant_fit]", &
                "eigenvectors must have shape [ndata, ndata]"
                error stop
            endif
        endif
        if (.not.all(ieee_is_finite(input_data))) then
            write(*, '(a, 4x, a)') "[Error][constant_fit]", &
            "input_data must only contain finite values"
            error stop
        endif
        if (present(jackknife_bins)) then
            if (.not.all(ieee_is_finite(jackknife_bins))) then
                write(*, '(a, 4x, a)') "[Error][constant_fit]", &
                "jackknife_bins must only contain finite values"
                error stop
            endif
        endif
        if (present(eigenvalues)) then
            if (.not.all(ieee_is_finite(eigenvalues))) then
                write(*, '(a, 4x, a)') "[Error][constant_fit]", &
                "eigenvalues must only contain finite values"
                error stop
            endif
        endif
        if (present(eigenvectors)) then
            if (.not.all(ieee_is_finite(eigenvectors))) then
                write(*, '(a, 4x, a)') "[Error][constant_fit]", &
                "eigenvectors must only contain finite values"
                error stop
            endif
        endif

        ! Transform 1-vector, x and y into eigen-basis, if supplied
        allocate(one(ndata), one_transformed(ndata), data_transformed(ndata))
        if (present(jackknife_bins)) allocate(bins_transformed(ndata, nbins))
        one = 1.0_real64
        if (present(eigenvectors)) then
            one_transformed = matmul(transpose(eigenvectors), one)
            data_transformed = matmul(transpose(eigenvectors), input_data)
            if (present(jackknife_bins)) then
                do bin = 1, nbins
                    bins_transformed(:, bin) = matmul(transpose(eigenvectors), jackknife_bins(:, bin))
                enddo
            endif
        else
            one_transformed = one
            data_transformed = input_data
            if (present(jackknife_bins)) bins_transformed = jackknife_bins
        endif

        ! Compute S, T and D coefficients for full data and jackknife samples, if supplied
        if (present(jackknife_bins)) allocate(T_bins(nbins))
        if (present(eigenvalues)) then
            S = sum(one_transformed ** 2 / eigenvalues)
            T_data = sum(one_transformed * data_transformed / eigenvalues)
            if (present(jackknife_bins)) then
                do bin = 1, nbins
                    T_bins(bin) = sum(one_transformed * bins_transformed(:, bin) / eigenvalues)
                enddo
            endif
        else
            S = dot_product(one_transformed, one_transformed)
            T_data = dot_product(one_transformed, data_transformed)
            if (present(jackknife_bins)) then
                do bin = 1, nbins
                    T_bins(bin) = dot_product(one_transformed, bins_transformed(:,bin))
                enddo
            endif
        endif

        ! Compute intercept and slope estimates for full data and jackknife samples, if supplied
        intercept = T_data / S
        if (present(jackknife_bins)) then
            allocate(intercept_bins(nbins))
            do bin = 1, nbins
                intercept_bins(bin) = T_bins(bin) / S
            enddo
        endif

        ! Compute error on intercept and slope estimates, either from jackknife samples or covariance matrix
        if (present(jackknife_bins)) then
            intercept_error = jacknife_error(intercept_bins, intercept)
        else
            intercept_error = 1.0_real64 / sqrt(S)
        endif

        ! Compute chi-squared of fit if requested
        if (present(chi_squared)) then
            if (present(eigenvalues)) then
                chi_squared = sum((data_transformed - intercept * one_transformed)**2 / eigenvalues)
            else
                chi_squared = sum((data_transformed - intercept * one_transformed)**2)
            endif
        endif
    end subroutine

    ! Fit data (and jackknife bins) with eigendecomposition of covariance matrix to a linear function
    subroutine linear_fit(x_range, input_data, intercept, intercept_error, slope, slope_error, &
        chi_squared, jackknife_bins, eigenvalues, eigenvectors)
        implicit none

        real(real64), intent(in) :: x_range(:), input_data(:)
        real(real64), intent(in), optional :: jackknife_bins(:,:), eigenvalues(:), eigenvectors(:,:)
        real(real64), intent(out) :: intercept, intercept_error, slope, slope_error
        real(real64), intent(out), optional :: chi_squared

        integer :: ndata, nbins, bin
        real(real64), allocatable :: x_shifted(:), x_transformed(:), data_transformed(:), one_transformed(:), &
        bins_transformed(:,:), one(:), T_bins(:,:), intercept_bins(:), slope_bins(:)
        real(real64) :: x_avg, S(0:2), T_data(0:1), D

        ! Get size of data field and number of jackknife bins, if supplied
        ndata = size(x_range)
        if (present(jackknife_bins)) nbins = size(jackknife_bins, dim=2)

        ! Validation checks
        if (ndata < 2) then
            write(*, '(a, 4x, a)') "[Error][linear_fit]", &
            "At least two x-values must be supplied"
            error stop
        endif
        if (present(jackknife_bins)) then
            if (nbins < 2) then
                write(*, '(a, 4x, a)') "[Error][linear_fit]", &
                "At least 2 jackknife bins must be supplied"
                error stop
            endif
        endif
        if (any(shape(input_data) /= [ndata])) then
            write(*, '(a, 4x, a)') "[Error][linear_fit]", &
            "input_data must have shape [ndata]"
            error stop
        endif
        if (present(jackknife_bins)) then
            if (any(shape(jackknife_bins) /= [ndata, nbins])) then
                write(*, '(a, 4x, a)') "[Error][linear_fit]", &
                "jackknife_bins must have shape [ndata, nbins]"
                error stop
            endif
        endif
        if (present(eigenvalues)) then
            if (any(shape(eigenvalues) /= [ndata])) then
                write(*, '(a, 4x, a)') "[Error][linear_fit]", &
                "eigenvalues must have shape [ndata]"
                error stop
            endif
        endif
        if (present(eigenvectors)) then
            if (any(shape(eigenvectors) /= [ndata, ndata])) then
                write(*, '(a, 4x, a)') "[Error][linear_fit]", &
                "eigenvectors must have shape [ndata, ndata]"
                error stop
            endif
        endif
        if (.not.all(ieee_is_finite(x_range))) then
            write(*, '(a, 4x, a)') "[Error][linear_fit]", &
            "x_range must only contain finite values"
            error stop
        endif
        if (.not.all(ieee_is_finite(input_data))) then
            write(*, '(a, 4x, a)') "[Error][linear_fit]", &
            "input_data must only contain finite values"
            error stop
        endif
        if (present(jackknife_bins)) then
            if (.not.all(ieee_is_finite(jackknife_bins))) then
                write(*, '(a, 4x, a)') "[Error][linear_fit]", &
                "jackknife_bins must only contain finite values"
                error stop
            endif
        endif
        if (present(eigenvalues)) then
            if (.not.all(ieee_is_finite(eigenvalues))) then
                write(*, '(a, 4x, a)') "[Error][linear_fit]", &
                "eigenvalues must only contain finite values"
                error stop
            endif
        endif
        if (present(eigenvectors)) then
            if (.not.all(ieee_is_finite(eigenvectors))) then
                write(*, '(a, 4x, a)') "[Error][linear_fit]", &
                "eigenvectors must only contain finite values"
                error stop
            endif
        endif

        ! Shift x range to be centred at the average x value to improve numerical stability
        x_avg = (minval(x_range) + maxval(x_range)) / 2.0_real64
        allocate(x_shifted(ndata))
        x_shifted = x_range - x_avg

        ! Transform 1-vector, x and y into eigen-basis, if supplied
        allocate(one(ndata), one_transformed(ndata), x_transformed(ndata), data_transformed(ndata))
        if (present(jackknife_bins)) allocate(bins_transformed(ndata, nbins))
        one = 1.0_real64
        if (present(eigenvectors)) then
            one_transformed = matmul(transpose(eigenvectors), one)
            x_transformed = matmul(transpose(eigenvectors), x_shifted)
            data_transformed = matmul(transpose(eigenvectors), input_data)
            if (present(jackknife_bins)) then
                do bin = 1, nbins
                    bins_transformed(:, bin) = matmul(transpose(eigenvectors), jackknife_bins(:, bin))
                enddo
            endif
        else
            one_transformed = one
            x_transformed = x_shifted
            data_transformed = input_data
            if (present(jackknife_bins)) bins_transformed = jackknife_bins
        endif

        ! Compute S, T and D coefficients for full data and jackknife samples, if supplied
        if (present(jackknife_bins)) allocate(T_bins(0:1, nbins))
        if (present(eigenvalues)) then
            S(0) = sum(one_transformed ** 2 / eigenvalues)
            S(1) = sum(one_transformed * x_transformed / eigenvalues)
            S(2) = sum(x_transformed ** 2 / eigenvalues)
            T_data(0) = sum(one_transformed * data_transformed / eigenvalues)
            T_data(1) = sum(x_transformed * data_transformed / eigenvalues)
            if (present(jackknife_bins)) then
                do bin = 1, nbins
                    T_bins(0, bin) = sum(one_transformed * bins_transformed(:, bin) / eigenvalues)
                    T_bins(1, bin) = sum(x_transformed * bins_transformed(:, bin) / eigenvalues)
                enddo
            endif
        else
            S(0) = dot_product(one_transformed, one_transformed)
            S(1) = dot_product(one_transformed, x_transformed)
            S(2) = dot_product(x_transformed, x_transformed)
            T_data(0) = dot_product(one_transformed, data_transformed)
            T_data(1) = dot_product(x_transformed, data_transformed)
            if (present(jackknife_bins)) then
                do bin = 1, nbins
                    T_bins(0, bin) = dot_product(one_transformed, bins_transformed(:,bin))
                    T_bins(1, bin) = dot_product(x_transformed, bins_transformed(:,bin))
                enddo
            endif
        endif
        D = S(0) * S(2) - S(1) ** 2
        if (.not.ieee_is_finite(D) .or. abs(D) < epsilon(1.0_real64)) then
            write(*, '(a, 4x, a)') "[Error][linear_fit]", &
            "Covariance matrix is singular"
            error stop
        endif

        ! Compute intercept and slope estimates for full data and jackknife samples, if supplied
        slope = (S(0) * T_data(1) - S(1) * T_data(0)) / D
        intercept = (S(2) * T_data(0) - S(1) * T_data(1)) / D - slope * x_avg
        if (present(jackknife_bins)) then
            allocate(intercept_bins(nbins), slope_bins(nbins))
            do bin = 1, nbins
                slope_bins(bin) = (S(0) * T_bins(1, bin) - S(1) * T_bins(0, bin)) / D
                intercept_bins(bin) = (S(2) * T_bins(0, bin) - S(1) * T_bins(1, bin)) / D &
                - slope_bins(bin) * x_avg
            enddo
        endif

        ! Compute error on intercept and slope estimates, either from jackknife samples or covariance matrix
        if (present(jackknife_bins)) then
            slope_error = jacknife_error(slope_bins, slope)
            intercept_error = jacknife_error(intercept_bins, intercept)
        else
            slope_error = sqrt(S(0) / D)
            intercept_error = sqrt((S(2) + 2.0_real64*x_avg*S(1) + x_avg**2*S(0)) / D)
        endif

        ! Compute chi-squared of fit if requested
        if (present(chi_squared)) then
            if (present(eigenvalues)) then
                chi_squared = sum(&
                (data_transformed - (intercept + slope * x_avg) * one_transformed - slope * x_transformed)**2 &
                / eigenvalues&
                )
            else
                chi_squared = sum(&
                (data_transformed - (intercept + slope * x_avg) * one_transformed - slope * x_transformed)**2)
            endif
        endif
    end subroutine

    ! Find the earliest and latest possible window times for fitting a cosh curve to the data
    ! The earliest time, t_start, is estimated by finding the earliest set of 3 consectutive effective masses that can be reliably approximated as lying on a plateau
    ! The latest time, t_stop, is estimated as the time at which the correlatio function becomes dominated by noise
    subroutine find_window_limits(cfn, cfn_avg, effective_mass, effective_mass_avg, &
        t_start, t_end, reduced_chi_squared_cutoff, slope_error_cutoff, cfn_error_cutoff, info)
        implicit none

        real(real64), intent(in) :: cfn(0:,:), cfn_avg(0:), effective_mass(:,:), effective_mass_avg(:)
        integer, intent(out) :: t_start, t_end
        real(real64), intent(in), optional :: reduced_chi_squared_cutoff, slope_error_cutoff, cfn_error_cutoff
        integer, intent(out) :: info

        real(real64) :: reduced_chi_squared_cutoff_, slope_error_cutoff_, cfn_error_cutoff_, &
        eigenvalues(3), eigenvectors(3,3), cfn_error, &
        chi2_const, slope, slope_error, intercept, intercept_error, t_range(3)
        real(real64), allocatable :: covariance_matrix(:,:)
        integer :: t, t_noise, t_plateau
        logical :: cfn_noise_dominated

        ! Validation checks
        if (any(shape(cfn) /= [MAX_DELTA_T+1, NUM_BINS])) then
            write(*, '(a, 4x, a)') "[Error][find_window_limits]", &
            "cfn must have shape [MAX_DELTA_T+1, NUM_BINS]"
            error stop
        endif
        if (any(shape(cfn_avg) /= [MAX_DELTA_T+1])) then
            write(*, '(a, 4x, a)') "[Error][find_window_limits]", &
            "cfn_avg must have shape [MAX_DELTA_T+1]"
            error stop
        endif
        if (any(shape(effective_mass) /= [MAX_DELTA_T, NUM_BINS])) then
            write(*, '(a, 4x, a)') "[Error][find_window_limits]", &
            "effective_mass must have shape [MAX_DELTA_T, NUM_BINS]"
            error stop
        endif
        if (any(shape(effective_mass_avg) /= [MAX_DELTA_T])) then
            write(*, '(a, 4x, a)') "[Error][find_window_limits]", &
            "effective_mass_avg must have shape [MAX_DELTA_T]"
            error stop
        endif

        ! Set default cutoff values
        if (present(reduced_chi_squared_cutoff)) then
            reduced_chi_squared_cutoff_ = reduced_chi_squared_cutoff
        else
            reduced_chi_squared_cutoff_ = 5.0_real64
        endif
        if (present(slope_error_cutoff)) then
            slope_error_cutoff_ = slope_error_cutoff
        else
            slope_error_cutoff_ = 3.0_real64
        endif
        if (present(cfn_error_cutoff)) then
            cfn_error_cutoff_ = cfn_error_cutoff
        else
            cfn_error_cutoff_ = 1.0_real64
        endif

        !! Find t_end as the time at which the correlator becomes noise-dominated
        ! We define t_noise as the first time at which the correlator errors become dominated by noise (for at least 2 time seperations, so that cfn(t_noise) and cfn(t_noise+1) are noise dominated)
        ! We then accept windows up to and including t_noise+1, so t_end = t_noise+1
        t_noise = MAX_DELTA_T
        cfn_noise_dominated = .false.
        do t = 0, MAX_DELTA_T
            ! Calculate error in correlation function at this time
            cfn_error = jacknife_error(cfn(t,:), cfn_avg(t))

            ! Check cfn_error is finite
            if (.not.ieee_is_finite(cfn_error)) then
                write(*, '(a, 4x, a)') "[Error][find_window_limits]", &
                "cfn_error is not finite"
                error stop
            endif

            ! Check cfn_error is not zero
            if (abs(cfn_error) < epsilon(1.0_real64)) cycle

            ! Save time if cfn(t-1)=0 and cfn(t)=0 are statistically significant
            if (abs(cfn_avg(t)) / cfn_error < cfn_error_cutoff_) then
                if (cfn_noise_dominated) then
                    t_noise = t-1
                    exit
                else
                    cfn_noise_dominated = .true.
                endif
            else
                ! Remove noise dominated flag if present and cfn(t) is not noise dominated
                if (cfn_noise_dominated) cfn_noise_dominated = .false.
            endif
        enddo
        t_end = min(t_noise+1, MAX_DELTA_T)

        ! Check a valid end time has been found
        if (t_end < 3) then
            info = 1
            t_start = -1
            return
        endif

        !! Find t_start as the earliest window where effective masses (t_start+1, t_start+2, t_start+3) are well approximated by a plateau
        ! Get effective mass covariance matrix
        allocate(covariance_matrix(MAX_DELTA_T, MAX_DELTA_T))
        call get_covariance_matrix(effective_mass, effective_mass_avg, covariance_matrix)

        ! Initialise t_plateau as earliest time corresponding to an invalid window
        t_plateau = t_end - 1

        ! Loop over valid window start times to find earliest possible t_plateau
        do t = 1, t_end - 2
            ! Get eigendecomposition of 3x3 block of covariance matrix
            call diagonalise_covariance_matrix(covariance_matrix, t, t+2, eigenvalues, eigenvectors, base=1)

            ! Fit effective masses in range [t, t+2] to linear function and extract slope
            t_range = real([t, t+1, t+2], kind=real64)
            call linear_fit(&
                t_range, &
                effective_mass_avg(t:t+2), &
                intercept, intercept_error, &
                slope, slope_error, &
                jackknife_bins=effective_mass(t:t+2, :), &
                eigenvalues=eigenvalues, &
                eigenvectors=eigenvectors&
            )

            ! Fit effective masses in range [t, t+2] to constant function and extract value
            call constant_fit(&
                effective_mass_avg(t:t+2), &
                intercept, &
                intercept_error, &
                chi_squared=chi2_const, &
                jackknife_bins=effective_mass(t:t+2, :), &
                eigenvalues=eigenvalues, &
                eigenvectors=eigenvectors&
            )

            ! Save time if reduced chi squared of constant fit and slope of linear fit meet requirements
            if (chi2_const / 2.0_real64 < reduced_chi_squared_cutoff_ &
                .and. abs(slope) / slope_error < slope_error_cutoff_) then
                t_plateau = t
                exit
            endif
        enddo

        ! Set t_start as 2 time steps before plateau onset if a plateau has been found
        if (t_plateau < t_end - 1) then
            t_start = max(1, t_plateau - 2)
        else
            t_start = t_plateau
        endif

        !! Check that a valid start time was found and raise an error if not
        if (t_start < t_end - 1) then
            info = 0
        else
            info = 1
        endif
    end subroutine

    ! Output fitted masses for all states in windows found
    subroutine output_fitted_masses(cfn, cfn_avg, effective_mass, effective_mass_avg, &
        mass_bound, mass_bound_avg)
        implicit none

        real(real64), intent(in) :: cfn(0:,:,:), cfn_avg(0:,:), &
        effective_mass(:,:,:), effective_mass_avg(:,:), &
        mass_bound(:,:), mass_bound_avg(:)

        real(real64) :: covariance_matrix(0:MAX_DELTA_T, 0:MAX_DELTA_T)
        real(real64), allocatable :: fitted_masses(:,:), fitted_mass_errors(:,:), chi2_fit(:,:), &
        fitted_mass_bins(:), chi2_fit_bins(:), chi2_fit_errors(:,:)
        integer :: state, i, t_start, t_end, error_code, t_min, t_max, bin, window_size, dof

        ! Check dimensions
        if (any(shape(mass_bound) /= [NUM_STATES, NUM_BINS])) then
            write(*, '(a)') "[Error][output_fitted_masses]    mass_bound must have shape [NUM_STATES, NUM_BINS]"
            error stop
        endif

        if (size(mass_bound_avg) /= NUM_STATES) then
            write(*, '(a)') "[Error][output_fitted_masses]    mass_bound_avg must have size NUM_STATES"
            error stop
        endif

        if (any(shape(cfn) /= [MAX_DELTA_T+1, NUM_BINS, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_fitted_masses]    cfn must have shape", &
            " [MAX_DELTA_T+1, NUM_BINS, NUM_STATES]"
            error stop
        endif

        if (any(shape(cfn_avg) /= [MAX_DELTA_T+1, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_fitted_masses]    cfn_avg must have shape", &
            " [MAX_DELTA_T+1, NUM_STATES]"
            error stop
        endif

        if (any(shape(effective_mass_avg) /= [MAX_DELTA_T, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_fitted_masses]    effective_mass_avg must have shape", &
            " [MAX_DELTA_T, NUM_STATES]"
            error stop
        endif

        if (any(shape(effective_mass) /= [MAX_DELTA_T, NUM_BINS, NUM_STATES])) then
            write(*, '(a, a)') "[Error][output_fitted_masses]    effective_mass must have shape", &
            " [MAX_DELTA_T, NUM_BINS, NUM_STATES]"
            error stop
        endif

        ! Allocate conatiner for fitted mass and chi-squared bins
        allocate(fitted_mass_bins(NUM_BINS), chi2_fit_bins(NUM_BINS))

        ! Repeat analysis for all states
        state = 0
        do i = NUM_STATES, 1, -1
            ! Get limits on candidate windows
            call find_window_limits(&
                cfn(:,:,i), &
                cfn_avg(:,i), &
                effective_mass(:,:,i), &
                effective_mass_avg(:,i), &
                t_start, &
                t_end, &
                reduced_chi_squared_cutoff=5.0_real64, &
                slope_error_cutoff=3.0_real64, &
                cfn_error_cutoff=1.0_real64, &
                info=error_code&
            )

            ! Test if at least one suitable candidate window was found
            if (error_code == 1) then
                write(*, '(a, i0, a)') "State ", state, ": no candidate windows found"
                cycle
            endif

            ! Allocate all fit parameter arrays
            allocate(fitted_masses(t_start:t_end-2, t_start+2:t_end), &
            fitted_mass_errors(t_start:t_end-2, t_start+2:t_end), &
            chi2_fit(t_start:t_end-2, t_start+2:t_end), &
            chi2_fit_errors(t_start:t_end-2, t_start+2:t_end))

            ! Get covariance matrix for this state
            call get_covariance_matrix(cfn(:,:,i), cfn_avg(:,i), covariance_matrix)

            ! Iterate over all allowed windows
            do t_max = t_start + 2, t_end
                do t_min = t_start, t_end - 2
                    ! Get window size and skip if window is too small
                    window_size = t_max - t_min + 1
                    if (window_size < 3) cycle

                    ! Fit full dataset to cosh function over this window
                    call fit_cfn(&
                        t_min, &
                        t_max, &
                        cfn_avg(:,i), &
                        covariance_matrix, &
                        maxval([mass_bound_avg(i), 2.0_real64*effective_mass_avg(t_min:t_max, i)]), &
                        fitted_masses(t_min, t_max), &
                        chi2_fit(t_min, t_max), &
                        course_scan_size=500&
                    )

                    ! Fit all jackknife bins to cosh function over this window
                    do bin = 1, NUM_BINS
                        call fit_cfn(&
                            t_min, &
                            t_max, &
                            cfn(:,bin,i), &
                            covariance_matrix, &
                            maxval([mass_bound(i, bin), 2.0_real64*effective_mass(t_min:t_max, bin, i)]), &
                            fitted_mass_bins(bin), &
                            chi2_fit_bins(bin), &
                            course_scan_size=500&
                        )
                    enddo

                    ! Get chi-squared / dof
                    dof = window_size - 2
                    chi2_fit(t_min, t_max) = chi2_fit(t_min, t_max) / real(dof, kind=real64)
                    chi2_fit_bins = chi2_fit_bins / real(dof, kind=real64)

                    ! Estimate errors on fitted masses and reduced chi-squared from jackknife fits
                    fitted_mass_errors(t_min, t_max) &
                    = jacknife_error(fitted_mass_bins, fitted_masses(t_min, t_max))
                    chi2_fit_errors(t_min, t_max) &
                    = jacknife_error(chi2_fit_bins, chi2_fit(t_min, t_max))
                enddo
            enddo

            ! Output fitted masses and chi-squared values to screen as a table of values
            print *, ""
            write(*, '(a)') "------------------------------------------------------------------"
            if (state == 0) then
                write(*, '(a)') "Ground state"
            else
                write(*, '(a, i0)') "Excited state ", state
            endif
            print *, ""
            write(*, '(a)') "Fitted masses using correlation function in range [t_min, t_max]"
            write(*, '(a)') "Table columns:    t_min"
            write(*, '(a)') "Table rows:       t_max"
            print *, ""
            write(*, '(a)') "Table contents:"
            write(*, '(a)') "(Fitted mass) +- (error)"
            write(*, '(a)') "(Chi-squared / dof)"
            write(*, '(a)') "------------------------------------------------------------------"
            write(*, '(a)') repeat("_", 18 + 21 * (t_end - t_start - 1))
            write(*, '(a, 4x, a)', advance='no') "t_max \ t_min", "|"
            do t_min = t_start, t_end - 2
                write(*, '(9x, i2, 9x, a)', advance='no') t_min, "|"
            enddo
            print *, ""
            write(*, '(a, a)', advance='no') repeat("_", 17), "|"
            do t_min = t_start, t_end - 2
                write(*, '(a, a)', advance='no') repeat("_", 20), "|"
            enddo
            print *, ""
            do t_max = t_start + 2, t_end
                write(*, '(2x, i2, 13x, a)', advance='no') t_max, "|"
                do t_min = t_start, t_end - 2
                    window_size = t_max - t_min + 1
                    if (window_size < 3) then
                        write(*, '(2x, a, 4x, a, 2x, a)', advance='no') "######", "######", "|"
                    else
                        write(*, '(2x, f6.4, x, a, x, f6.4, 2x, a)', advance='no') &
                        fitted_masses(t_min, t_max), "+-", fitted_mass_errors(t_min, t_max), "|"
                    endif
                enddo
                print *, ""
                write(*, '(17x, a)', advance='no') "|"
                do t_min = t_start, t_end - 2
                    window_size = t_max - t_min + 1
                    if (window_size < 3) then
                        write(*, '(7x, a, 7x, a)', advance='no') "######", "|"
                    else
                        write(*, '(7x, f6.4, 7x, a)', advance='no') chi2_fit(t_min, t_max), "|"
                    endif
                enddo
                print *, ""
                write(*, '(a, a)', advance='no') repeat("_", 17), "|"
                do t_min = t_start, t_end - 2
                    write(*, '(a, a)', advance='no') repeat("_", 20), "|"
                enddo
                print *, ""
            enddo
            print *, ""

            ! Deallocate fit parameter arrays
            deallocate(fitted_masses, fitted_mass_errors, chi2_fit, chi2_fit_errors)

            ! Increment state counter
            state = state + 1
        enddo
    end subroutine
end module


program analyse_lines
    use analysis
    implicit none

    ! ------------------------------------------ Declare variables ------------------------------------------ !

    ! Command line input variables
    character(len=31) :: input_state, arg
    integer :: nargs

    ! File access variables
    character(len=7) :: file_spin, file_q, file_p, file_r, file_c
    character(len=255) :: vevs_file_name, corr_matrix_file_name, directory
    logical :: file_exists

    ! Options variables
    integer :: max_dt, SPIN, PP, PR, MOMENTUM, CHARGE, RUNS
    logical :: max_dt_passed, lines_passed, lines_filtered_passed, mode_passed, use_fit_mode, &
    num_states_passed, spin_passed, PP_passed, PR_passed, momentum_passed, runs_passed, directory_passed, &
    glueball_passed, torelon_passed, charge_passed

    ! Analysis variables
    complex(real64), allocatable :: vevs(:,:), corr_matrix(:,:,:,:), vevs_avg(:), corr_matrix_avg(:,:,:), &
    eigenvectors(:,:,:), eigenvectors_avg(:,:)
    real(real64), allocatable :: mass_upper_bound(:,:), mass_upper_bound_avg(:), &
    cfn(:,:,:), cfn_avg(:,:), cfn_error(:,:), m_eff(:,:,:), m_eff_avg(:,:), m_eff_error(:,:)

    ! Loop variables
    integer :: i


    ! ------------------------------------------- Set up analysis ------------------------------------------- !

    ! Get number of states to use and state to analyse from command line
    glueball_passed = .false.
    torelon_passed = .false.
    spin_passed = .false.
    PP_passed = .false.
    PR_passed = .false.
    momentum_passed = .false.
    charge_passed = .false.
    max_dt_passed = .false.
    lines_passed = .false.
    lines_filtered_passed = .false.
    mode_passed = .false.
    use_fit_mode = .true.
    num_states_passed = .false.
    runs_passed = .false.
    directory_passed = .false.
    nargs = command_argument_count()
    i = 1
    do while (i <= nargs)
        call get_command_argument(i, arg)

        select case (trim(arg))
        case("-h", "--help")
            call options_help()
            stop
        case("-g", "--glueball")
            glueball_passed = .true.
        case("-t", "--torelon")
            torelon_passed = .true.
        case("-C")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) CHARGE
            charge_passed = .true.
        case("-J")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) SPIN
            spin_passed = .true.
        case("-q")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) MOMENTUM
            momentum_passed = .true.
        case("-P")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) PP
            PP_passed = .true.
        case("-R")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) PR
            PR_passed = .true.
        case("-n")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) NUM_STATES
            num_states_passed = .true.
        case("--runs")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) RUNS
            runs_passed = .true.
        case("--max-dt")
            i = i + 1
            call get_command_argument(i, arg)
            read(arg, *) max_dt
            max_dt_passed = .true.
        case("--lines")
            lines_passed = .true.
        case("--lines-filtered")
            lines_filtered_passed = .true.
        case("--fit")
            if (mode_passed) then
                write(*, '(a)') "[Warning]    Effective mass mode ambiguous. Defaulting to numerical fitting."
                mode_passed = .false.
            else
                use_fit_mode = .true.
                mode_passed = .true.
            endif
        case("--exact")
            if (mode_passed) then
                write(*, '(a)') "[Warning]    Effective mass mode ambiguous. Defaulting to numerical fitting."
                mode_passed = .false.
            else
                use_fit_mode = .false.
                mode_passed = .true.
            endif
        case ("-d", "--directory")
            i = i + 1
            call get_command_argument(i, directory)
            directory_passed = .true.
        case default
            write(*, '(a, a)') "[Error]    Unknown option:    ", trim(arg)
        end select

        i = i + 1
    enddo

    !! Ensure input state exactly determines and valid state
    ! Check input selects either a glueball or torelon state
    if ((.not. glueball_passed) .and. (.not. torelon_passed)) then
        write(*, '(a, 4x, a)') "[Error]", &
        "Must select glueball or torelon state from options"
        call options_help()
        stop
    endif
    if (glueball_passed .and. torelon_passed) then
        write(*, '(a, 4x, a)') "[Error]", &
        "Must select glueball or torelon state from optionas"
        call options_help()
        stop
    endif

    ! Check charge conjugation has been passed and is a suitable value
    if (.not. charge_passed) then
        write(*, '(a, 4x, a)') "[Error]", &
        "Charge conjugation must be defined for any state"
        call options_help()
        stop
    endif
    select case (CHARGE)
    case(1)
        file_c = 'P'
    case(-1)
        file_c = 'M'
    case default
        write(*, '(a, 4x, a)') "[Error]", &
        "Charge conjugation must be C=+-1"
        stop
    end select

    ! Validate glueball or torelon state
    if (glueball_passed) then
        if (spin_passed) then
            write(file_spin, '(i0)') SPIN

            if (PP_passed) then
                select case (PP)
                case(1)
                    file_p = 'P'
                case(-1)
                    file_p = 'M'
                case default
                    write(*, '(a, 4x, a)') "[Error]", &
                    "Parity must be P=+-1"
                    stop
                end select

                input_state = 'glueball_q0JPC' // trim(file_spin) // trim(file_p) // trim(file_c)
            else
                write(*, '(a, 4x, a)') "[Error]", &
                "Parity must be passed to define a glueball state"
                stop
            endif

            if (momentum_passed) then
                write(*, '(a, 4x, a)') "[Warning]", &
                "Nonzero-momentum glueball states are not yet supported. Showing results for q=0 state."
            endif

            if (PR_passed) then
                write(*, '(a, 4x, a)') "[Warning]", &
                "Glueballs have no intrinsic parity"
            endif
        else
            write(*, '(a, 4x, a)') "[Error]", &
            "Spin value must be passed to define a glueball state"
            stop
        endif
    elseif (torelon_passed) then
        if (momentum_passed) then
            write(file_q, '(i0)') MOMENTUM

            select case (MOMENTUM)
            case(0)
                if (PP_passed .and. PR_passed) then
                    select case(PP)
                    case(1)
                        file_p = 'P'
                    case(-1)
                        file_p = 'M'
                    case default
                        write(*, '(a)') "[Error]    Transverse parity must be P=+-1"
                        stop
                    end select

                    select case(PR)
                    case(1)
                        file_r = 'P'
                    case(-1)
                        file_r = 'M'
                    case default
                        write(*, '(a)') "[Error]    Intrinsic parity must be R=+-1"
                        stop
                    end select

                    input_state = 'torelon_q0PRC' // trim(file_p) // trim(file_r) // trim(file_c)
                else
                    write(*, '(a, 4x, a)') "[Error]", &
                    "Both transverse and intrinsic parity must be defined for q=0 torelon states"
                    stop
                endif
            case(1, 2)
                if (PP_passed) then
                    select case(PP)
                    case(1)
                        file_p = 'P'
                    case(-1)
                        file_p = 'M'
                    case default
                        write(*, '(a)') "[Error]    Transverse parity must be P=+-1"
                        stop
                    end select

                    input_state = 'torelon_q' // trim(file_q) // 'PRC' // trim(file_p) // 'P' // trim(file_c)
                else
                    write(*, '(a)') &
                    "[Error]    Transverse parity must be defined for q/=0 torelon states"
                    stop
                endif

                if (PR_passed) then
                    if (PR /= 1) then
                        write(*, '(a)') "[Warning]    Only R=+ state exists for q/=0 torelon states"
                    endif
                endif
            case default
                write(*, '(a, 4x, a)') "[Error]", "Momentum can only take values q=0,1,2."
                stop
            end select

            if (spin_passed) then
                write(*, '(a, 4x, a)') "[Warning]", &
                "Spin cannot be defined for torelon states in 2+1 dimensions"
            endif
        else
            write(*, '(a, 4x, a)') "[Error]", &
            "Momentum value must be passed to define a torelon state"
            stop
        endif
    else
        write(*, '(a, 4x, a)') "[Error]", &
        "Must select glueball or torelon state from options"
        call options_help()
        stop
    endif

    ! Set default effective mass mode to use numerical fit
    if (.not.mode_passed) use_fit_mode = .true.

    ! Set default number of states (This is changed later to the full spectrum if there are insufficient states that pass through the filters imposed)
    if (.not. num_states_passed) NUM_STATES = 3

    ! Set default number of runs (default to 10)
    if (.not. runs_passed) RUNS = 10

    ! Set default directory if not passed
    if (.not. directory_passed) directory = ''

    ! Check vev and correlation matrix files exist
    vevs_file_name = trim(input_state) // "_vevs.dat"
    inquire(file=trim(directory) // 'run1/' // trim(vevs_file_name), exist=file_exists)
    if (.not. file_exists) then
        write(*, '(3(a))') "[Error]    File ", trim(directory) // 'run1/' // trim(vevs_file_name), &
        " could not be found"
        error stop
    endif
    corr_matrix_file_name = trim(input_state) // "_corr_matrix.dat"
    inquire(file=trim(directory) // 'run1/' // trim(corr_matrix_file_name), exist=file_exists)
    if (.not. file_exists) then
        write(*, '(3(a))') "[Error]    File ", trim(directory) // 'run1/' // trim(corr_matrix_file_name), &
        " could not be found"
        error stop
    endif


    ! -------------------------------------- Prepare data for analysis -------------------------------------- !

    ! Read data from files and remove duplicate operators
    call read_clean_data(vevs_file_name, corr_matrix_file_name, vevs, corr_matrix, &
    RUNS, directory, lines_passed)

    ! Set default max_dt
    if (.not. max_dt_passed) max_dt = 7
    if (max_dt < 0 .or. max_dt > MAX_DELTA_T) max_dt = 7

    ! Update N_CONFIG to NCONFIG * RUNS
    NMEASURE = NMEASURE * RUNS

    ! Arrange data into jackkife samples
    call jackknife(vevs, corr_matrix, vevs_avg, corr_matrix_avg)

    ! Form connected correlation matrix
    call subtract_vevs(vevs, corr_matrix, vevs_avg, corr_matrix_avg)

    ! Output diagonal correlators after filtering of operators if requested
    print *, ""
    if (lines_filtered_passed) then
        write(*, '(a)') " *"
        write(*, '(a)') " *******************************************************"
        write(*, '(a)') " *"
        print *, ""
        do i = 1, NUM_OPERATORS
            write(*, '(a, i0)') "Operator ", i
            call output_effective_masses(corr_matrix(i, i, :, :)%re, corr_matrix_avg(i, i, :)%re, use_fit_mode)
            print *, ""
        enddo
        write(*, '(a)') " *"
        write(*, '(a)') " *******************************************************"
        write(*, '(a)') " *"
    endif


    ! ----------------------------- Run analysis and output results to console ----------------------------- !

    ! Run GEVP on correlation matrix to find approximate wavefunctionals for states
    call GEVP(corr_matrix, corr_matrix_avg, mass_upper_bound, mass_upper_bound_avg, &
    eigenvectors, eigenvectors_avg)

    ! Construct correlation functions for states
    call construct_correlators(corr_matrix, corr_matrix_avg, eigenvectors, eigenvectors_avg, &
    cfn, cfn_avg, cfn_error)

    ! Calculate effective masses for states
    call get_effective_masses_all_states(cfn, cfn_avg, m_eff, m_eff_avg, m_eff_error, use_fit_mode)

    ! Output correlation functions and effective masses with errors to console
    call output_results(cfn_avg, cfn_error, m_eff_avg, m_eff_error, &
    mass_upper_bound, mass_upper_bound_avg, max_dt=max_dt)

    ! Output fitted masses to console
    call output_fitted_masses(cfn, cfn_avg, m_eff, m_eff_avg, mass_upper_bound, mass_upper_bound_avg)
end program