module D4_states
    use mpi_procedures
    use linalg, only: check_integer_LI
    use matrix_glueball_3d_parameters
    use elementary_functions, only: exp_phase
    use D4_loops, only: loop_length, all_loops

    implicit none

    ! Class containing variables and methods common to all states
    ! Group element indices:
    !  * g=1 -> id
    !  * g=2 -> R
    !  * g=3 -> R2
    !  * g=4 -> R3
    !  * g=5 -> P
    !  * g=6 -> PR
    !  * g=7 -> PR2
    !  * g=8 -> PR3
    type D4_state
        private

        ! Decriptor variables
        character(len=255) :: identifier ! String identifying the state, used when outputting vev and correlation matrix results
        integer(int32) :: number_of_distinct_loops = 0 ! Number of sets of distinct loops in given loop_length members given to state
        integer(int32) :: number_of_operators = 0 ! Number of operators projecting onto this state in the calculation

        ! MPI variables
        type(mpi_status) ::  send_status
        type(mpi_request) :: send_request
        type(mpi_status), allocatable :: recv_status(:)
        type(mpi_request), allocatable :: recv_request(:)
        logical :: all_measurements_complete

        ! Measurement variables
        integer(int32) :: operator_index ! Index of operator being calculated during measurement stage
        complex(real64), allocatable :: operators(:,:,:) ! Operators contributing to the state from the current field configuration
        complex(real64), allocatable :: vevs(:,:,:) ! Vevs of operators contributing to the state
        complex(real64), allocatable :: corr_matrix(:,:,:,:,:) ! Correlation matrix of operators contributing to the state

        contains
            ! Get number of distinct loops from all loops used in calculation
            procedure :: set_number_of_distinct_loops

            ! Allocate variables used in calculation
            procedure :: allocate_measurement_arrays

            ! Reset operators to zero ready for measurement on next gauge field
            procedure :: reset_operators

            ! Reset operator_index to zero ready for measurement on next time slice
            procedure :: reset_operator_index

            ! Send operators from worker to master rank
            procedure :: send_operators

            ! Wait for sending of all operators to complete
            procedure :: wait_send_operators

            ! Recieve operators on master rank from all worker ranks
            procedure :: recv_operators

            ! Test if all operators for this state have been recieved
            procedure :: test_recv_operators

            ! Get flag for whether all operators have been recieved for this state
            procedure :: get_all_measurements_complete

            ! Wait for all operators to be recieved
            procedure :: wait_recv_operators

            ! Add operator measurement to vevs
            procedure :: update_vevs

            ! Add operator measurement to correlation matrix
            procedure :: update_corr_matrix

            ! Check output files are available
            procedure :: check_output_files

            ! Output vevs and correlation matrix at end of calculation
            procedure :: output_results

            ! Get number of operators used by state
            procedure :: get_number_of_operators
    end type

    ! Sub-class of D4_state for states where a single operator can be constructed from a set of symmetry transformations of a given loop
    type, extends(D4_state) :: single_operator_state
        private

        ! Decriptor variables
        integer(int32) :: symmetry_coefficients(8) ! Coefficients multiplying loops that determinine the quantum numbers of each operator

        ! Loops that contribute to the state and their info
        integer(int32), allocatable :: loop_coefficients(:,:) ! Symmetry coefficients for each loop, taking into account the intraloop degeneracies. Array has shape (8, <number of distinct loops>)
        logical, allocatable :: loop_contributes(:,:) ! Flags for whether a given loop should be added to operators for this state. Array has shape (8, <number of distinct loops>)
        logical, allocatable :: operator_contributes(:) ! Flags for whether a given set of loops can form an operator that projects onto this state. Array has shape (<number of distinct loops>)

        contains
            ! Factorise an operator based on the symmetry coefficients and equivalent indices of the operator. This returns a list of integers, that represent the coefficients of the loop symmetry transformations that should be added to construct the operator.
            procedure :: factorise_operator=>factorise_single_operator
    end type

    ! Sub-class of D4_state for states where two operators can be constructed from a set of symmetry transformations of a given loop
    type, extends(D4_state) :: double_operator_state
        private

        ! Decriptor variables
        integer(int32) :: symmetry_coefficients(8, 2) ! Coefficients multiplying loops that determinine the quantum numbers of each operator

        ! Loops that contribute to the state and their info
        integer(int32), allocatable :: loop_coefficients(:,:,:) ! Symmetry coefficients for each loop, taking into account the intraloop degeneracies. The second index accounts for each possible operator one can form from the loop. Array has shape (8, 2, <number of distinct loops>)
        logical, allocatable :: loop_contributes(:,:,:) ! Flags for whether a given loop should be added to operators for this state. The second index accounts for each possible operator one can form from the loop. Array has shape (8, 2, <number of distinct loops>)
        logical, allocatable :: operator_contributes(:,:) ! Flags for whether a given set of loops can form an operator that projects onto this state. The first index accounts for each possible operator one can form from the loop. Array has shape (2, <number of distinct loops>)

        contains
            ! Factorise an operator based on the symmetry coefficients and equivalent indices of the operator. This returns a list of integers, that represent the coefficients of the loop symmetry transformations that should be added to construct the operator.
            procedure :: factorise_operator=>factorise_double_operator
    end type

    ! Class containing variables and methods unique to q=0 J=0,2 glueballs
    type, extends(single_operator_state) :: glueball_state_1d_irrep
        private

        ! Descriptor variables
        integer(int32) :: spin ! Spin quantum number
        integer(int32) :: parity ! Parity quantum number

        contains
            ! Get symmetry coefficients for state, given spin and parity
            procedure :: get_sym_coeff=>get_D4_glueball_1d_irrep_sym_coeff

            ! Get symmetry coefficients for every operator one can construct from all provided distinct loops
            procedure :: get_loop_coeff=>get_D4_glueball_1d_irrep_loop_coeff

            ! Measure single operator that can be constructed from a single loop and its symmetry transformations that projects onto the given state
            procedure :: get_operator=>get_D4_glueball_1d_irrep_operator

            ! Initialise glueball state with given spin and parity
            procedure :: init=>init_D4_glueball_1d_irrep_state
    end type

    ! Class containing variables and methods unique to q=0 J=1 glueballs
    type, extends(double_operator_state) :: glueball_state_2d_irrep
        private

        ! Descriptor variables
        integer(int32) :: parity ! Parity quantum number

        contains
            ! Get symmetry coefficients for state, given J=1 and parity
            procedure :: get_sym_coeff=>get_D4_glueball_2d_irrep_sym_coeff

            ! Get symmetry coefficients for every operator one can construct from all provided distinct loops
            procedure :: get_loop_coeff=>get_D4_glueball_2d_irrep_loop_coeff

            ! Measure single pair of operators that can be constructed from a single loop and its symmetry transformations that project onto the given state
            procedure :: get_operator=>get_D4_glueball_2d_irrep_operator

            ! Initialise glueball state with given J=1 and parity
            procedure :: init=>init_D4_glueball_2d_irrep_state
    end type

    ! Class containing variables and methods unique to q=0 torelons
    type, extends(double_operator_state) :: torelon_state
        private

        ! Descriptor variables
        integer(int32) :: parity_longitudinal ! Longitudinal parity quantum number
        integer(int32) :: parity_transverse ! Transverse parity quantum number

        contains
            ! Get symmetry coefficients for state, given longitudinal and transverse parity
            procedure :: get_sym_coeff=>get_torelon_sym_coeff

            ! Get symmetry coefficients for every operator one can construct from all provided distinct loops
            procedure :: get_loop_coeff=>get_torelon_loop_coeff

            ! Measure single pair of operators that can be constructed from a single loop and its symmetry transformations that project onto the given state
            procedure :: get_operator=>get_torelon_operator

            ! Initialise torelon state with given longitudinal and transverse parity
            procedure :: init=>init_torelon_state
    end type

    ! Class containing variables and methods unique to q/=0 torelons
    type, extends(double_operator_state) :: torelon_momentum_state
        private

        ! Descriptor variables
        integer(int32) :: parity ! Transverse parity quantum number
        integer(int32) :: momentum ! Longitudinal lattice momentum quantum number

        contains
            ! Get symmetry coefficients for state, given longitudinal momentum and transverse parity
            procedure :: get_sym_coeff=>get_torelon_momentum_sym_coeff

            ! Get symmetry coefficients for every operator one can construct from all provided distinct loops
            procedure :: get_loop_coeff=>get_torelon_momentum_loop_coeff

            ! Measure single pair of operators that can be constructed from a single loop and its symmetry transformations that project onto the given state
            procedure :: get_operator=>get_torelon_momentum_operator

            ! Initialise torelon state with given longitudinal momentum and transverse parity
            procedure :: init=>init_torelon_momentum_state
    end type

    interface time_slice_average
        module procedure time_slice_average_single
        module procedure time_slice_average_double
        module procedure time_slice_average_double_complex
    end interface

    contains

    ! Compute average of quantity phi defined on each time slice
    pure function time_slice_average_single(phi, t) result(time_slice_avg)
        implicit none

        integer, intent(in) :: t
        real(8), intent(in) :: phi(LT)
        real(8) :: time_slice_avg

        integer :: s, t_plus_s

        time_slice_avg = 0.0
        t_plus_s = t
        do s = 1, LT
            t_plus_s = mod(t_plus_s, LT) + 1
            time_slice_avg = time_slice_avg + phi(t_plus_s)*phi(s)
        enddo
    end function

    ! Compute average of quantity phi defined on each time slice
    pure function time_slice_average_double(phi_1, phi_2, t) result(time_slice_avg)
        implicit none

        integer, intent(in) :: t
        real(8), intent(in) :: phi_1(LT), phi_2(LT)
        real(8) :: time_slice_avg

        integer :: s, t_plus_s

        time_slice_avg = 0.0
        t_plus_s = t
        do s = 1, LT
            t_plus_s = mod(t_plus_s, LT) + 1
            time_slice_avg = time_slice_avg + 0.5d0 * (phi_1(s)*phi_2(t_plus_s) + phi_1(t_plus_s)*phi_2(s))
        enddo
    end function

    ! Compute average of complex quantity phi defined on each time slice
    pure function time_slice_average_double_complex(phi_1, phi_2, t) result(time_slice_avg)
        implicit none

        integer, intent(in) :: t
        complex(8), intent(in) :: phi_1(LT), phi_2(LT)
        complex(8) :: time_slice_avg

        integer :: s, t_plus_s

        time_slice_avg = cmplx(0.0,0.0)
        t_plus_s = t
        do s = 1, LT
            t_plus_s = mod(t_plus_s, LT) + 1
            time_slice_avg = time_slice_avg + 0.5d0 * ( &
                phi_1(s) * conjg(phi_2(t_plus_s)) &
                + phi_1(t_plus_s) * conjg(phi_2(s)) &
            )
        enddo
    end function


    ! ---------------------------------------- D4_state procedures ----------------------------------------- !

    ! Check loop classes used in calculation are valid and get number of distinct loops
    subroutine set_number_of_distinct_loops(state)
        implicit none
        class(D4_state), intent(inout) :: state

        integer(int32) :: number_of_loop_types, loop_type
        integer(int32), allocatable :: number_of_distinct_loops(:)

        ! Get number of loop types
        number_of_loop_types = size(all_loops)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) = all_loops(loop_type)%get_number_of_distinct_loops()
        enddo

        ! Get total number of distinct loops across all loop types
        state%number_of_distinct_loops = sum(number_of_distinct_loops)
    end subroutine

    ! Allocate arrays storing operators, vevs and correlation matrix
    subroutine allocate_measurement_arrays(state)
        implicit none
        class(D4_state), intent(inout) :: state

        ! Allocate all measurement arrays
        if (my_rank == 0) then
            ! Measurement storage arrays
            allocate(state%operators(2, state%number_of_operators, LT), &
            state%vevs(2, state%number_of_operators, NUM_BINS), &
            state%corr_matrix(2, state%number_of_operators, state%number_of_operators, &
            0:MAX_DELTA_T, NUM_BINS))
            state%operators = cmplx(0.0_real64, 0.0_real64, kind=real64)
            state%vevs = cmplx(0.0_real64, 0.0_real64, kind=real64)
            state%corr_matrix = cmplx(0.0_real64, 0.0_real64, kind=real64)

            ! MPI communication arrays
            allocate(state%recv_status(num_workers), state%recv_request(num_workers))
            state%recv_request = mpi_request_null
        else
            ! Measurement storage arrays
            allocate(state%operators(2, state%number_of_operators, my_t_start:my_t_stop))
            state%operators = cmplx(0.0_real64, 0.0_real64, kind=real64)

            ! MPI communication arrays
            state%send_request = mpi_request_null
        endif
    end subroutine

    ! Reset operators to zero, ready for measurements on next gauge field to take place
    subroutine reset_operators(state)
        implicit none
        class(D4_state), intent(inout) :: state

        ! Reset operators to zero
        state%operators = cmplx(0.0_real64, 0.0_real64, kind=real64)
    end subroutine

    ! Reset operator_index, ready for measurment on next time slice to take place
    subroutine reset_operator_index(state)
        implicit none
        class(D4_state), intent(inout) :: state

        ! Check operator_index has not gone out of bounds on the previous measurement
        if (state%operator_index > state%number_of_operators) then
            write(*, '(a, 4x, a)') "[Error][reset_operator_index]", &
            "operator_index out of bounds, making previous measurment void"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Reset operator_index
        state%operator_index = 0
    end subroutine

    ! Send operators from worker rank to master rank
    subroutine send_operators(state, number_of_time_slices)
        implicit none
        class(D4_state), intent(inout), asynchronous :: state
        integer(int32), intent(in) :: number_of_time_slices

        ! Check send request is called on worker rank
        if (my_rank == 0) then
            write(*, '(a, 4x, a)') "[Error][send_operators]", &
            "Cannot send operators on master rank"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Check all operators have been calculated
        if (state%operator_index /= state%number_of_operators) then
            write(*, '(a, 4x, a)') "[Error][send_operators]", &
            "Not all operators have been calculated"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Send operators to master rank (with tag 0)
        if (state%number_of_operators /= 0) then
            call mpi_isend(&
                state%operators, &
                2 * state%number_of_operators * number_of_time_slices, &
                mpi_complex16, &
                0, &
                0, &
                mpi_comm_world, &
                state%send_request, &
                mpierr &
            )
        else
            state%send_request = mpi_request_null
        endif
    end subroutine

    ! Wait for all operators to finish sending to master rank
    subroutine wait_send_operators(state)
        implicit none
        class(D4_state), intent(inout), asynchronous :: state

        ! Check this is being call on a worker rank
        ! Check send request is called on worker rank
        if (my_rank == 0) then
            write(*, '(a, 4x, a)') "[Error][wait_send_operators]", &
            "Cannot send operators on master rank"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Wait for all send requests to clear
        call mpi_wait(state%send_request, state%send_status, mpierr)
    end subroutine

    ! Recieve operators on master rank from worker rank
    subroutine recv_operators(state)
        implicit none
        class(D4_state), intent(inout), asynchronous :: state

        integer(int32) :: t, rank

        ! Check recieve request is called on master rank
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Error][recv_operators]", &
            "Cannot recieve operators on worker rank"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Recieve operators from all ranks
        if (state%number_of_operators /= 0) then
            t = 1
            do rank = 1, num_workers
                ! Recieve operators from current rank (with tag 0)
                call mpi_irecv(&
                    state%operators(1, 1, t), &
                    2 * state%number_of_operators * rank_LT(rank), &
                    mpi_complex16, &
                    rank, &
                    0, &
                    mpi_comm_world, &
                    state%recv_request(rank), &
                    mpierr &
                )
                t = t + rank_LT(rank)
            enddo
        else
            state%recv_request = mpi_request_null
        endif
    end subroutine

    ! Test whether all operators have been recieved yet
    subroutine test_recv_operators(state)
        implicit none
        class(D4_state), intent(inout), asynchronous :: state

        ! Check this is the master rank
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Error][test_recv_operators]", &
            "Cannot recieve operators on worker rank"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Test if all operator recieves have completed
        call mpi_testall(&
            num_workers, &
            state%recv_request, &
            state%all_measurements_complete, &
            state%recv_status, &
            mpierr&
        )
    end subroutine

    ! Get all_measurements_complete flag for this state
    function get_all_measurements_complete(state)
        implicit none
        class(D4_state), intent(inout) :: state
        logical :: get_all_measurements_complete

        get_all_measurements_complete = state%all_measurements_complete
    end function

    ! Wait for all operators to be recieved
    subroutine wait_recv_operators(state)
        implicit none
        class(D4_state), intent(inout), asynchronous :: state

        ! Check this is the master rank
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Error][wait_recv_operators]", &
            "Cannot recieve operators on worker rank"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Wait for all operators to be recieved
        call mpi_waitall(num_workers, state%recv_request, state%recv_status, mpierr)
    end subroutine

    ! Update vevs with most recent operator measurement
    subroutine update_vevs(state, bin_index)
        implicit none
        class(D4_state), intent(inout) :: state
        integer(int32), intent(in) :: bin_index

        ! Check function is being called on image with all operators
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Error][update_vevs]", &
            "Must be called on image with t_start = 1 and t_stop = LT"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Check bin_index is valid
        if (bin_index < 1 .or. bin_index > NUM_BINS) then
            write(*, '(a, 4x, a)') "[Error][update_vevs]", &
            "Invalid bin index passed"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Update vevs by summing over all time slices
        state%vevs(:, :, bin_index) = state%vevs(:, :, bin_index) + sum(state%operators, dim=3)
    end subroutine

    ! Update correlation matrix with most recent operator measurement
    subroutine update_corr_matrix(state, bin_index)
        implicit none
        class(D4_state), intent(inout) :: state
        integer(int32), intent(in) :: bin_index

        integer(int32) :: operator_index1, operator_index2, delta_t, component

        ! Check function is being called on image with all operators
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Error][update_vevs]", &
            "Must be called on image with t_start = 1 and t_stop = LT"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Check bin_index is valid
        if (bin_index < 1 .or. bin_index > NUM_BINS) then
            write(*, '(a, 4x, a)') "[Error][update_vevs]", &
            "Invalid bin index passed"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Update correlation matrix by summing over time slices
        do concurrent (&
            operator_index1 = 1:state%number_of_operators, &
            operator_index2 = 1:state%number_of_operators, &
            delta_t = 0:MAX_DELTA_T, &
            component = 1:2&
            )
            state%corr_matrix(component, operator_index1, operator_index2, delta_t, bin_index) &
            = state%corr_matrix(component, operator_index1, operator_index2, delta_t, bin_index) &
            + time_slice_average(&
                state%operators(component, operator_index1, :), &
                state%operators(component, operator_index2, :), &
                delta_t&
            )
        enddo
    end subroutine

    ! Check output vev and corr matrix files are available
    subroutine check_output_files(state)
        implicit none
        class(D4_state), intent(inout) :: state

        integer(int32) :: charge_conjugation
        character(len=255) :: file_header
        logical :: file_exists

        ! Check this function is being called on the master rank
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Warning][check_output_files]", &
            "Results must be outputted from the master rank"
            return
        endif

        ! Output C=+ and C=- states seperately
        do charge_conjugation = 1, 2
            ! Define file header (with output directory) for this charge conjugation
            select case (charge_conjugation)
            case (1)
                file_header = trim(OUTPUT) // trim(state%identifier) // 'P'
            case (2)
                file_header = trim(OUTPUT) // trim(state%identifier) // 'M'
            case default
                write(*, '(a, 4x, a)') "[Error][check_output_files]", &
                "Invalid charge conjugation given"
                call mpi_abort(mpi_comm_world, 1, mpierr)
            end select

            ! Look for vevs file
            inquire(file=trim(file_header) // '_vevs.dat', exist=file_exists)
            
            ! If file ealready exists, abort program
            if (file_exists) then
                write(*, '(a, 4x, a)') "[Error][check_output_files]", &
                "Vev file already exists. Aborting..."
                call mpi_abort(mpi_comm_world, 1, mpierr)
            endif

            ! Look for correlation matrix file
            inquire(file=trim(file_header) // '_corr_matrix.dat', exist=file_exists)

            ! If file ealready exists, abort program
            if (file_exists) then
                write(*, '(a, 4x, a)') "[Error][check_output_files]", &
                "Correlation matrix file already exists. Aborting..."
                call mpi_abort(mpi_comm_world, 1, mpierr)
            endif
        enddo
    end subroutine

    ! Output vevs and correlation matrix at end of calculation
    subroutine output_results(state)
        implicit none
        class(D4_state), intent(inout) :: state

        integer(int32) :: charge_conjugation
        character(len=255) :: file_header

        ! Check this function is being called on the master rank
        if (my_rank /= 0) then
            write(*, '(a, 4x, a)') "[Warning][output_results]", &
            "Results must be outputted from the master rank"
            return
        endif

        ! Output C=+ and C=- states seperately
        do charge_conjugation = 1, 2
            ! Define file header (with output directory) for this charge conjugation
            select case (charge_conjugation)
            case (1)
                file_header = trim(OUTPUT) // trim(state%identifier) // 'P'
            case (2)
                file_header = trim(OUTPUT) // trim(state%identifier) // 'M'
            case default
                write(*, '(a, 4x, a)') "[Error][output_results]", &
                "Invalid charge conjugation given"
                call mpi_abort(mpi_comm_world, 1, mpierr)
            end select

            ! Open new vevs file
            open(&
                10, &
                file=trim(file_header) // '_vevs.dat', &
                form='unformatted', &
                access='stream', &
                status='new', &
                action='write'&
            )

            ! Write number of measurements to file
            write(10) NMEASURE

            ! Write dimensions to file (number of operators, number of bins)
            write(10) size(state%vevs, dim=2)
            write(10) size(state%vevs, dim=3)

            ! Write vevs to file
            write(10) state%vevs(charge_conjugation, :, :)

            ! Close vevs file
            close(10)

            ! Open new correlation matrix file
            open(&
                10, &
                file=trim(file_header) // '_corr_matrix.dat', &
                form='unformatted', &
                access='stream', &
                status='new', &
                action='write'&
            )

            ! Write number of measurements to file
            write(10) NMEASURE

            ! Write dimensions to file (number of operators x2, number of time slices, number of bins)
            write(10) size(state%corr_matrix, dim=2)
            write(10) size(state%corr_matrix, dim=3)
            write(10) size(state%corr_matrix, dim=4)
            write(10) size(state%corr_matrix, dim=5)

            ! Write correlation matrix to file
            write(10) state%corr_matrix(charge_conjugation, :, :, :, :)

            ! Close correlation matrix file
            close(10)
        enddo
    end subroutine

    ! Get number of operators used by state
    function get_number_of_operators(state) result(res)
        implicit none
        class(D4_state), intent(inout) :: state
        integer(int32) :: res

        res = state%number_of_operators
    end function


    ! ---------------------------------- single_operator_state procedures ---------------------------------- !

    ! Factorise an operator based on symmetry coefficients and equivalent indices
    function factorise_single_operator(state, equivalent_index) result(factorise_operator)
        implicit none
        class(single_operator_state), intent(inout) :: state
        integer(int32), intent(in) :: equivalent_index(8)
        integer(int32) :: factorise_operator(8)

        integer(int32) :: g

        ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
        factorise_operator = 0
        do g = 1, 8
            ! If the transformation is distinct, then this is the first time this loop has been encouterred in the factorisation. If not, the element of equivalent_index gives what transformation it is equivalent to, and hence how this loop factorises.
            if (equivalent_index(g) == 0) then
                factorise_operator(g) = state%symmetry_coefficients(g)
            else
                factorise_operator(equivalent_index(g)) = factorise_operator(equivalent_index(g)) &
                + state%symmetry_coefficients(g)
            endif
        enddo
    end function


    ! ---------------------------------- double_operator_state procedures ---------------------------------- !

    ! Factorise the two operators one can obtain from a single loop based on symmetry coefficients and equivalent indices
    function factorise_double_operator(state, equivalent_index) result(factorise_operator)
        implicit none
        class(double_operator_state), intent(inout) :: state
        integer(int32), intent(in) :: equivalent_index(8)
        integer(int32) :: factorise_operator(8, 2)

        integer(int32) :: g

        ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
        factorise_operator = 0
        do g = 1, 8
            ! If the transformation is distinct, then this is the first time this loop has been encouterred in the factorisation. If not, the element of equivalent_index gives what transformation it is equivalent to, and hence how this loop factorises.
            if (equivalent_index(g) == 0) then
                factorise_operator(g, :) = state%symmetry_coefficients(g, :)
            else
                factorise_operator(equivalent_index(g), :) = factorise_operator(equivalent_index(g), :) &
                + state%symmetry_coefficients(g, :)
            endif
        enddo
    end function


    ! --------------------------------- glueball_state_1d_irrep procedures --------------------------------- !

    ! Define symmetry coefficients for glueball states based on spin and parity quantum numbers
    ! J is always in [0, 2]
    ! P is always in [-1, 1]
    subroutine get_D4_glueball_1d_irrep_sym_coeff(glueball)
        implicit none
        class(glueball_state_1d_irrep), intent(inout) :: glueball

        ! Define P=+ symmetry coefficients for each allowed spin
        select case (glueball%spin)
        case(0)
            select case (glueball%parity)
            case(1)
                glueball%symmetry_coefficients = [1, 1, 1, 1, 1, 1, 1, 1]
            case(-1)
                glueball%symmetry_coefficients = [1, 1, 1, 1, -1, -1, -1, -1]
            case default
                write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_1d_irrep_sym_coeff]", &
                "Invalid parity:", glueball%parity
                call mpi_abort(mpi_comm_world, 1, mpierr)
            end select
        case(2)
            select case (glueball%parity)
            case(1)
                glueball%symmetry_coefficients = [1, -1, 1, -1, 1, -1, 1, -1]
            case(-1)
                glueball%symmetry_coefficients = [1, -1, 1, -1, -1, 1, -1, 1]
            case default
                write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_1d_irrep_sym_coeff]", &
                "Invalid parity:", glueball%parity
                call mpi_abort(mpi_comm_world, 1, mpierr)
            end select
        case default
            write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_1d_irrep_sym_coeff]", &
            "Invalid spin:", glueball%spin
            call mpi_abort(mpi_comm_world, 1, mpierr)
        end select
    end subroutine

    ! Find symmetry coefficients for all distinct loops, taking into account their intraloop degeneracies
    subroutine get_D4_glueball_1d_irrep_loop_coeff(glueball)
        implicit none
        class(glueball_state_1d_irrep), intent(inout) :: glueball

        integer(int32) :: loop_index, overall_distinct_loop_index, number_of_loop_types, loop_type
        integer(int32), allocatable :: number_of_distinct_loops(:), equivalent_index(:,:)

        ! Get number of loop types
        number_of_loop_types = size(all_loops)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) &
            = all_loops(loop_type)%get_number_of_distinct_loops()
        enddo

        ! Set number of distinct loops
        call glueball%set_number_of_distinct_loops()

        ! Allocate loop coefficient array
        if (allocated(glueball%loop_coefficients)) deallocate(glueball%loop_coefficients)
        allocate(glueball%loop_coefficients(8, glueball%number_of_distinct_loops))
        glueball%loop_coefficients = 0

        ! Find loop coefficients for every distinct loop for this state
        overall_distinct_loop_index = 0
        do loop_type = 1, number_of_loop_types
            ! Get indices of distinct loops and equivalent indices in this loop type
            allocate(equivalent_index(8, number_of_distinct_loops(loop_type)))
            equivalent_index = all_loops(loop_type)%get_equivalent_index()

            ! Iterate over distinct loops in this loop type
            ! loop_index refers to the index of the loop within the loop_length member, so includes degenerate loops. Therefore max(loop_index) >= number_of_distinct_loops(loop_type).
            do loop_index = 1, number_of_distinct_loops(loop_type)
                ! Update operator_index and check it has not gone out of bounds
                overall_distinct_loop_index = overall_distinct_loop_index + 1
                if (overall_distinct_loop_index > glueball%number_of_distinct_loops) then
                    write(*, '(a, 4x, a)') "[Error][get_single_operator_state_loop_coeff]", &
                    "operator_index has gone out of bounds"
                    call mpi_abort(mpi_comm_world, 1, mpierr)
                endif

                ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
                glueball%loop_coefficients(:, overall_distinct_loop_index) &
                = glueball%factorise_operator(equivalent_index(:, loop_index))
            enddo

            ! Deallocate arrays specific to this loop type
            deallocate(equivalent_index)
        enddo

        ! Verify all distinct loops contributing to glueball have been calculated
        if (overall_distinct_loop_index /= glueball%number_of_distinct_loops) then
            write(*, '(a, 4x, a)') "[Error][get_single_operator_state_loop_coeff]", &
            "Not all distinct loops contributing to glueball were calculated"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif
    end subroutine

    ! Calculate the single operator that can be constructed from a given set of loops, projecting onto
    ! this state
    ! 
    ! Inputs:
    !  * glueball: state object containing data on loops, used to sum loop transformations correctly. Also
    !    contains index of which element of operators array result should be saved to (operator_index)
    !  * phi(8): loops calculated from get_glueball_loops in D4_loops module for every symmetry transformation
    !  * distinct_loop_index: overall index of distinct loop set, phi, being passed into function
    !
    ! Outputs:
    !  * glueball%operators: array is updated with newly calculated operator at the given index with both
    !    Re and Im parts in index 1
    !  * glueball%operator_index: updated and returned ready for the next operator to be calculated

    subroutine get_D4_glueball_1d_irrep_operator(glueball, phi, distinct_loop_index, time_slice)
        implicit none
        class(glueball_state_1d_irrep), intent(inout) :: glueball
        complex(real64), intent(in) :: phi(2, 8)
        integer(int32) :: distinct_loop_index, time_slice

        integer(int32) :: g

        ! Look up whether operator should be calculated
        if (glueball%operator_contributes(distinct_loop_index)) then
            ! Update operator_index
            glueball%operator_index = glueball%operator_index + 1

            ! Compute operator contribution if loop contributes to operator
            do g = 1, 8
                if (glueball%loop_contributes(g, distinct_loop_index)) then
                    ! Add loop contribution to operator with appropriate weighting
                    glueball%operators(:, glueball%operator_index, time_slice) &
                    = glueball%operators(:, glueball%operator_index, time_slice) &
                    + cmplx(glueball%loop_coefficients(g, distinct_loop_index), &
                    0.0_real64, kind=real64) * phi(:, g)
                endif
            enddo
        endif
    end subroutine

    ! Initialise glueball state
    subroutine init_D4_glueball_1d_irrep_state(glueball, J, P)
        implicit none
        class(glueball_state_1d_irrep), intent(inout) :: glueball
        integer(int32), intent(in) :: J, P

        character(len=15) :: file_spin, file_parity

        ! Check given spin and parity are valid
        if (J /= 0 .and. J /= 2) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_1d_irrep_state]", &
            "Glueball spin for 1d irrep state must be J = 0, 2"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif
        if (P /= 1 .and. P /= -1) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_1d_irrep_state]", &
            "Glueball parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Set number of distinct loops
        call glueball%set_number_of_distinct_loops()
        
        ! Assign spin and parity to glueball state
        glueball%spin = J
        glueball%parity = P

        ! Construct string identifying state
        write(file_spin, '(i0)') J
        select case (P)
        case(1)
            file_parity = 'P'
        case(-1)
            file_parity = 'M'
        case default
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_1d_irrep_state]", &
            "Glueball parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        end select
        glueball%identifier = 'glueball_q0JPC' // trim(file_spin) // trim(file_parity)

        ! Get symmetry coefficients for state
        call glueball%get_sym_coeff()

        ! Allocate and assign loop_coefficients
        call glueball%get_loop_coeff()

        ! Allocate and assign loop_contributes array
        ! An element of loop_contributes is TRUE only if the loop contributes to the state, which is determined by if its coefficient is non-zero
        allocate(glueball%loop_contributes(8, glueball%number_of_distinct_loops))
        glueball%loop_contributes = (glueball%loop_coefficients /= 0)

        ! Allocate and assign operator_contributes array
        ! An element of operator_contributes is TRUE only if any of the symmetry transformations of the given loop contribute to the state
        allocate(glueball%operator_contributes(glueball%number_of_distinct_loops))
        glueball%operator_contributes = any(glueball%loop_contributes, dim=1)

        ! Find how many operators contribute to this state by counting the number of TRUE values in the operator_contributes array
        glueball%number_of_operators = count(glueball%operator_contributes)

        ! Allocate all storage variables
        call glueball%allocate_measurement_arrays()

        ! Reset operator_index ready for first measurement
        glueball%operator_index = 0
        call glueball%reset_operators()
    end subroutine


    ! --------------------------------- glueball_state_2d_irrep procedures --------------------------------- !

    ! Define symmetry coefficients for glueball states based on parity quantum number (spin = 1)
    ! P is always in [-1, 1]
    subroutine get_D4_glueball_2d_irrep_sym_coeff(glueball)
        implicit none
        class(glueball_state_2d_irrep), intent(inout) :: glueball

        ! Define symmetry coefficients for each allowed parity
        select case (glueball%parity)
        case(1)
            glueball%symmetry_coefficients(:, 1) = [1, 0, -1, 0, 1, 0, -1, 0]
            glueball%symmetry_coefficients(:, 2) = [0, 1, 0, -1, 0, 1, 0, -1]
        case(-1)
            glueball%symmetry_coefficients(:, 1) = [1, 0, -1, 0, -1, 0, 1, 0]
            glueball%symmetry_coefficients(:, 2) = [0, 1, 0, -1, 0, -1, 0, 1]
        case default
            write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_2d_irrep_sym_coeff]", &
            "Invalid parity:", glueball%parity
            call mpi_abort(mpi_comm_world, 1, mpierr)
        end select
    end subroutine

    ! Find symmetry coefficients for all distinct loops, taking into account their intraloop degeneracies
    subroutine get_D4_glueball_2d_irrep_loop_coeff(glueball)
        implicit none
        class(glueball_state_2d_irrep), intent(inout) :: glueball

        integer(int32) :: loop_index, overall_distinct_loop_index, number_of_loop_types, loop_type
        integer(int32), allocatable :: number_of_distinct_loops(:), equivalent_index(:,:)

        ! Get number of loop types
        number_of_loop_types = size(all_loops)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) &
            = all_loops(loop_type)%get_number_of_distinct_loops()
        enddo

        ! Set number of distinct loops
        call glueball%set_number_of_distinct_loops()

        ! Allocate loop coefficient array
        if (allocated(glueball%loop_coefficients)) deallocate(glueball%loop_coefficients)
        allocate(glueball%loop_coefficients(8, 2, glueball%number_of_distinct_loops))
        glueball%loop_coefficients = 0

        ! Find loop coefficients for every distinct loop for this state
        overall_distinct_loop_index = 0
        do loop_type = 1, number_of_loop_types
            ! Get indices of distinct loops and equivalent indices in this loop type
            allocate(equivalent_index(8, number_of_distinct_loops(loop_type)))
            equivalent_index = all_loops(loop_type)%get_equivalent_index()

            ! Iterate over distinct loops in this loop type
            ! loop_index refers to the index of the loop within the loop_length member, so includes degenerate loops. Therefore max(loop_index) >= number_of_distinct_loops(loop_type).
            do loop_index = 1, number_of_distinct_loops(loop_type)
                ! Update overall_distinct_loop_index and check it has not gone out of bounds
                overall_distinct_loop_index = overall_distinct_loop_index + 1
                if (overall_distinct_loop_index > glueball%number_of_distinct_loops) then
                    write(*, '(a, 4x, a)') "[Error][get_double_operator_state_loop_coeff]", &
                    "operator_index has gone out of bounds"
                    call mpi_abort(mpi_comm_world, 1, mpierr)
                endif

                ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
                ! NOTE: these defintions swap the 1+ and 1- defintions wrt to the old code, but this is not an issue as these states should be degenerate on the lattice.
                glueball%loop_coefficients(:, :, overall_distinct_loop_index) &
                = glueball%factorise_operator(equivalent_index(:, loop_index))

                ! Check if either factorised operator is zero. If one is, it is automatically rejected in the calculation. If neither are zero, we must check for linear-dependence between them
                if (any(glueball%loop_coefficients(:, 1, overall_distinct_loop_index) /= 0) &
                .and. any(glueball%loop_coefficients(:, 2, overall_distinct_loop_index) /= 0)) then
                    ! If the vectors are not linearly-independent, take only the first operator by artifically setting the second operator to 0
                    if (.not. check_integer_LI(&
                        glueball%loop_coefficients(:, 1, overall_distinct_loop_index), &
                        glueball%loop_coefficients(:, 2, overall_distinct_loop_index)&
                    )) then
                        glueball%loop_coefficients(:, 2, overall_distinct_loop_index) = 0
                    endif
                endif
            enddo

            ! Deallocate arrays specific to this loop type
            deallocate(equivalent_index)
        enddo

        ! Verify all distinct loops contributing to glueball have been calculated
        if (overall_distinct_loop_index /= glueball%number_of_distinct_loops) then
            write(*, '(a, 4x, a)') "[Error][get_double_operator_state_loop_coeff]", &
            "Not all distinct loops contributing to glueball were calculated"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif
    end subroutine

    ! Calculate the pair of operators that can be constructed from a given set of loops, projecting onto
    ! this state
    !
    ! Inputs:
    !  * glueball: state object containing data on loops, used to sum loop transformations correctly. Also
    !    contains index of which element of operators array result should be saved to (operator_index)
    !  * phi(8): loops calculated from get_glueball_loops in D4_loops module for every symmetry transformation
    !  * distinct_loop_index: overall index of distinct loop set, phi, being passed into function
    !
    ! Outputs:
    !  * glueball%operators: array is updated with newly calculated operator at the given index with both
    !    Re and Im parts in index 1
    !  * glueball%operator_index: updated and returned ready for the next operator to be calculated

    subroutine get_D4_glueball_2d_irrep_operator(glueball, phi, distinct_loop_index, time_slice)
        implicit none
        class(glueball_state_2d_irrep), intent(inout) :: glueball
        complex(real64), intent(in) :: phi(2, 8)
        integer(int32) :: distinct_loop_index, time_slice

        integer(int32) :: g, i

        ! Repeat for both operators that can be constructed from this loop set
        do i = 1, 2
            ! Look up whether operator should be calculated
            if (glueball%operator_contributes(i, distinct_loop_index)) then
                ! Update operator_index
                glueball%operator_index = glueball%operator_index + 1

                ! Compute operator contribution if loop contributes to operator
                do g = 1, 8
                    if (glueball%loop_contributes(g, i, distinct_loop_index)) then
                        ! Add loop contribution to operator with appropriate weighting
                        glueball%operators(:, glueball%operator_index, time_slice) &
                        = glueball%operators(:, glueball%operator_index, time_slice) &
                        + cmplx(glueball%loop_coefficients(g, i, distinct_loop_index), &
                        0.0_real64, kind=real64) * phi(:, g)
                    endif
                enddo
            endif
        enddo
    end subroutine

    ! Initialise glueball state
    subroutine init_D4_glueball_2d_irrep_state(glueball, P)
        implicit none
        class(glueball_state_2d_irrep), intent(inout) :: glueball
        integer(int32), intent(in) :: P
        character(len=15) :: file_parity

        ! Check given parity is valid
        if (P /= 1 .and. P /= -1) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_2d_irrep_state]", &
            "Glueball parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Set number of distinct loops
        call glueball%set_number_of_distinct_loops()
        
        ! Assign parity to glueball state
        glueball%parity = P

        ! Construct string identifying state
        select case (P)
        case(1)
            file_parity = 'P'
        case(-1)
            file_parity = 'M'
        case default
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_2d_irrep_state]", &
            "Glueball parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        end select
        glueball%identifier = 'glueball_q0JPC1' // trim(file_parity)

        ! Get symmetry coefficients for state
        call glueball%get_sym_coeff()

        ! Allocate and assign loop_coefficients
        call glueball%get_loop_coeff()

        ! Allocate and assign loop_contributes array
        ! An element of loop_contributes is TRUE only if the loop contributes to the state, which is determined by if its coefficient is non-zero
        allocate(glueball%loop_contributes(8, 2, glueball%number_of_distinct_loops))
        glueball%loop_contributes = (glueball%loop_coefficients /= 0)

        ! Allocate and assign operator_contributes array
        ! An element of operator_contributes is TRUE only if any of the symmetry transformations of the given loop contribute to the state
        allocate(glueball%operator_contributes(2, glueball%number_of_distinct_loops))
        glueball%operator_contributes = any(glueball%loop_contributes, dim=1)

        ! Find how many operators contribute to this state by counting the number of TRUE values in the operator_contributes array
        glueball%number_of_operators = count(glueball%operator_contributes)

        ! Allocate all measurement arrays
        call glueball%allocate_measurement_arrays()

        ! Reset operator_index ready for first measurement
        glueball%operator_index = 0
        call glueball%reset_operators()
    end subroutine


    ! -------------------------------------- torelon_state procedures -------------------------------------- !

    ! Define symmetry coefficients for torelon states based on longitudinal and transverse parity quantum numbers
    subroutine get_torelon_sym_coeff(torelon)
        implicit none
        class(torelon_state), intent(inout) :: torelon

        integer(int32) :: PL, PT, PLPT

        ! Check longitudinal and transverse parity are in {-1, 1}
        if (torelon%parity_longitudinal /= 1 .and. torelon%parity_longitudinal /= -1) then
            write(*, '(a, 4x, a)') "[Error][get_torelon_sym_coeff]", &
            "Longitudinal parity must be +1 or -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif
        if (torelon%parity_transverse /= 1 .and. torelon%parity_transverse /= -1) then
            write(*, '(a, 4x, a)') "[Error][get_torelon_sym_coeff]", &
            "Transverse parity must be +1 or -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Assign symmetry coefficients of both possible operators that can be constructed from the symmetry transformations of a single loop
        PL = torelon%parity_longitudinal
        PT = torelon%parity_transverse
        PLPT = PL * PT
        torelon%symmetry_coefficients(:, 1) = [1, 0, PLPT, 0, PL, 0, PT, 0]
        torelon%symmetry_coefficients(:, 2) = [0, 1, 0, PLPT, 0, PL, 0, PT]
    end subroutine

    ! Find symmetry coefficients for all distinct loops, taking into account their intraloop degeneracies
    subroutine get_torelon_loop_coeff(torelon)
        implicit none
        class(torelon_state), intent(inout) :: torelon

        integer(int32) :: loop_index, overall_distinct_loop_index, number_of_loop_types, loop_type
        integer(int32), allocatable :: number_of_distinct_loops(:), equivalent_index(:,:)

        ! Get number of loop types
        number_of_loop_types = size(all_loops)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) &
            = all_loops(loop_type)%get_number_of_distinct_loops()
        enddo

        ! Set number of distinct loops
        call torelon%set_number_of_distinct_loops()

        ! Allocate loop coefficient array
        if (allocated(torelon%loop_coefficients)) deallocate(torelon%loop_coefficients)
        allocate(torelon%loop_coefficients(8, 2, torelon%number_of_distinct_loops))
        torelon%loop_coefficients = 0

        ! Find loop coefficients for every distinct loop for this state
        overall_distinct_loop_index = 0
        do loop_type = 1, number_of_loop_types
            ! Get indices of distinct loops and equivalent indices in this loop type
            allocate(equivalent_index(8, number_of_distinct_loops(loop_type)))
            equivalent_index = all_loops(loop_type)%get_equivalent_index()

            ! Iterate over distinct loops in this loop type
            ! loop_index refers to the index of the loop within the loop_length member, so includes degenerate loops. Therefore max(loop_index) >= number_of_distinct_loops(loop_type).
            do loop_index = 1, number_of_distinct_loops(loop_type)
                ! Update overall_distinct_loop_index and check it has not gone out of bounds
                overall_distinct_loop_index = overall_distinct_loop_index + 1
                if (overall_distinct_loop_index > torelon%number_of_distinct_loops) then
                    write(*, '(a, 4x, a)') "[Error][get_double_operator_state_loop_coeff]", &
                    "operator_index has gone out of bounds"
                    call mpi_abort(mpi_comm_world, 1, mpierr)
                endif

                ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
                ! NOTE: these defintions swap the 1+ and 1- defintions wrt to the old code, but this is not an issue as these states should be degenerate on the lattice.
                torelon%loop_coefficients(:, :, overall_distinct_loop_index) &
                = torelon%factorise_operator(equivalent_index(:, loop_index))

                ! Check if either factorised operator is zero. If one is, it is automatically rejected in the calculation. If neither are zero, we must check for linear-dependence between them
                if (any(torelon%loop_coefficients(:, 1, overall_distinct_loop_index) /= 0) &
                .and. any(torelon%loop_coefficients(:, 2, overall_distinct_loop_index) /= 0)) then
                    ! If the vectors are not linearly-independent, take only the first operator by artifically setting the second operator to 0
                    if (.not. check_integer_LI(&
                        torelon%loop_coefficients(:, 1, overall_distinct_loop_index), &
                        torelon%loop_coefficients(:, 2, overall_distinct_loop_index)&
                    )) then
                        torelon%loop_coefficients(:, 2, overall_distinct_loop_index) = 0
                    endif
                endif
            enddo

            ! Deallocate arrays specific to this loop type
            deallocate(equivalent_index)
        enddo

        ! Verify all distinct loops contributing to glueball have been calculated
        if (overall_distinct_loop_index /= torelon%number_of_distinct_loops) then
            write(*, '(a, 4x, a)') "[Error][get_double_operator_state_loop_coeff]", &
            "Not all distinct loops contributing to glueball were calculated"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif
    end subroutine

    ! Calculate the pair of operators that can be constructed from a given set of loops, projecting onto
    ! this state
    !
    ! Inputs:
    !  * torelon: state object containing data on loops, used to sum loop transformations correctly. Also
    !    contains index of which element of operators array result should be saved to (operator_index)
    !  * phi(8): loops calculated from get_glueball_loops in D4_loops module for every symmetry transformation
    !  * distinct_loop_index: overall index of distinct loop set, phi, being passed into function
    !
    ! Outputs:
    !  * torelon%operators: array is updated with newly calculated operator at the given index with both
    !    Re and Im parts in index 1
    !  * torelon%operator_index: updated and returned ready for the next operator to be calculated

    subroutine get_torelon_operator(torelon, phi, distinct_loop_index, time_slice)
        implicit none
        class(torelon_state), intent(inout) :: torelon
        complex(real64), intent(in) :: phi(2, 8)
        integer(int32) :: distinct_loop_index, time_slice

        integer(int32) :: g, i

        ! Repeat for both operators that can be constructed from this loop set
        do i = 1, 2
            ! Look up whether operator should be calculated
            if (torelon%operator_contributes(i, distinct_loop_index)) then
                ! Update operator_index
                torelon%operator_index = torelon%operator_index + 1

                ! Compute operator contribution if loop contributes to operator
                do g = 1, 8
                    if (torelon%loop_contributes(g, i, distinct_loop_index)) then
                        ! Add loop contribution to operator with appropriate weighting
                        torelon%operators(:, torelon%operator_index, time_slice) &
                        = torelon%operators(:, torelon%operator_index, time_slice) &
                        + cmplx(torelon%loop_coefficients(g, i, distinct_loop_index), &
                        0.0_real64, kind=real64) * phi(:, g)
                    endif
                enddo
            endif
        enddo
    end subroutine

    ! Initialise torelon state
    subroutine init_torelon_state(torelon, PL, PT)
        implicit none
        class(torelon_state), intent(inout) :: torelon
        integer(int32), intent(in) :: PL, PT
        character(len=15) :: file_PL, file_PT

        ! Check given parities are valid
        if ((PL /= 1 .and. PL /= -1) .or. (PT /= 1 .and. PT /= -1)) then
            write(*, '(a, 4x, a)') "[Error][init_torelon_state]", &
            "Torelon parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Set number of distinct loops
        call torelon%set_number_of_distinct_loops()
        
        ! Assign parity to glueball state
        torelon%parity_longitudinal = PL
        torelon%parity_transverse = PT

        ! Construct string identifying state
        select case (PL)
        case(1)
            file_PL = 'P'
        case(-1)
            file_PL = 'M'
        case default
            write(*, '(a, 4x, a)') "[Error][init_torelon_state]", &
            "Torelon longitudinal parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        end select
        select case (PT)
        case(1)
            file_PT = 'P'
        case(-1)
            file_PT = 'M'
        case default
            write(*, '(a, 4x, a)') "[Error][init_torelon_state]", &
            "Torelon transverse parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        end select
        torelon%identifier = 'torelon_q0PRC' // trim(file_PT) // trim(file_PL)

        ! Get symmetry coefficients for state
        call torelon%get_sym_coeff()

        ! Allocate and assign loop_coefficients
        call torelon%get_loop_coeff()

        ! Allocate and assign loop_contributes array
        ! An element of loop_contributes is TRUE only if the loop contributes to the state, which is determined by if its coefficient is non-zero
        allocate(torelon%loop_contributes(8, 2, torelon%number_of_distinct_loops))
        torelon%loop_contributes = (torelon%loop_coefficients /= 0)

        ! Allocate and assign operator_contributes array
        ! An element of operator_contributes is TRUE only if any of the symmetry transformations of the given loop contribute to the state
        allocate(torelon%operator_contributes(2, torelon%number_of_distinct_loops))
        torelon%operator_contributes = any(torelon%loop_contributes, dim=1)

        ! Find how many operators contribute to this state by counting the number of TRUE values in the operator_contributes array
        torelon%number_of_operators = count(torelon%operator_contributes)

        ! Allocate all measurement arrays
        call torelon%allocate_measurement_arrays()

        ! Reset operator_index ready for first measurement
        torelon%operator_index = 0
        call torelon%reset_operators()
    end subroutine


    ! ---------------------------------- torelon_momentum_state procedures ---------------------------------- !

    ! Define symmetry coefficients for torelon states based on longitudinal momentum and transverse parity quantum numbers
    subroutine get_torelon_momentum_sym_coeff(torelon)
        implicit none
        class(torelon_momentum_state), intent(inout) :: torelon

        ! Check parity is valid
        if (torelon%parity /= 1 .and. torelon%parity /= -1) then
            write(*, '(a, 4x, a)') "[Error][get_torelon_momentum_sym_coeff]", &
            "Torelon parity must be +1 or -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Assign symmetry coefficients for both torelon operators that can be constructed from a single loop and its symmetry transformations
        torelon%symmetry_coefficients(:, 1) = [1, 0, 0, 0, 0, 0, torelon%parity, 0]
        torelon%symmetry_coefficients(:, 2) = [0, 1, 0, 0, 0, 0, 0, torelon%parity]
    end subroutine

    ! Find symmetry coefficients for all distinct loops, taking into account their intraloop degeneracies
    subroutine get_torelon_momentum_loop_coeff(torelon)
        implicit none
        class(torelon_momentum_state), intent(inout) :: torelon

        integer(int32) :: loop_index, overall_distinct_loop_index, number_of_loop_types, loop_type
        integer(int32), allocatable :: number_of_distinct_loops(:), equivalent_index(:,:)

        ! Get number of loop types
        number_of_loop_types = size(all_loops)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) &
            = all_loops(loop_type)%get_number_of_distinct_loops()
        enddo

        ! Set number of distinct loops
        call torelon%set_number_of_distinct_loops()

        ! Allocate loop coefficient array
        if (allocated(torelon%loop_coefficients)) deallocate(torelon%loop_coefficients)
        allocate(torelon%loop_coefficients(8, 2, torelon%number_of_distinct_loops))
        torelon%loop_coefficients = 0

        ! Find loop coefficients for every distinct loop for this state
        overall_distinct_loop_index = 0
        do loop_type = 1, number_of_loop_types
            ! Get indices of distinct loops and equivalent indices in this loop type
            allocate(equivalent_index(8, number_of_distinct_loops(loop_type)))
            equivalent_index = all_loops(loop_type)%get_equivalent_index()

            ! Iterate over distinct loops in this loop type
            ! loop_index refers to the index of the loop within the loop_length member, so includes degenerate loops. Therefore max(loop_index) >= number_of_distinct_loops(loop_type).
            do loop_index = 1, number_of_distinct_loops(loop_type)
                ! Update overall_distinct_loop_index and check it has not gone out of bounds
                overall_distinct_loop_index = overall_distinct_loop_index + 1
                if (overall_distinct_loop_index > torelon%number_of_distinct_loops) then
                    write(*, '(a, 4x, a)') "[Error][get_double_operator_state_loop_coeff]", &
                    "operator_index has gone out of bounds"
                    call mpi_abort(mpi_comm_world, 1, mpierr)
                endif

                ! Save symmetry coefficients for each without taking into account equivalent indices, as these do not contain translation information
                torelon%loop_coefficients(:, :, overall_distinct_loop_index) = torelon%symmetry_coefficients
            enddo

            ! Deallocate arrays specific to this loop type
            deallocate(equivalent_index)
        enddo

        ! Verify all distinct loops contributing to glueball have been calculated
        if (overall_distinct_loop_index /= torelon%number_of_distinct_loops) then
            write(*, '(a, 4x, a)') "[Error][get_double_operator_state_loop_coeff]", &
            "Not all distinct loops contributing to glueball were calculated"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif
    end subroutine

    ! Calculate the pair of operators that can be constructed from a given set of loops, projecting onto
    ! this state
    !
    ! Inputs:
    !  * torelon: state object containing data on loops, used to sum loop transformations correctly. Also
    !    contains index of which element of operators array result should be saved to (operator_index)
    !  * phi(8): loops calculated from get_glueball_loops in D4_loops module for every symmetry transformation
    !  * distinct_loop_index: overall index of distinct loop set, phi, being passed into function
    !
    ! Outputs:
    !  * torelon%operators: array is updated with newly calculated operator at the given index with both
    !    Re and Im parts in index 1
    !  * torelon%operator_index: updated and returned ready for the next operator to be calculated

    subroutine get_torelon_momentum_operator(torelon, phi, distinct_loop_index, time_slice)
        implicit none
        class(torelon_momentum_state), intent(inout) :: torelon
        complex(real64), intent(in) :: phi(2, 8)
        integer(int32) :: distinct_loop_index, time_slice

        integer(int32) :: g, i

        ! Repeat for both operators that can be constructed from this loop set
        do i = 1, 2
            ! Look up whether operator should be calculated
            if (torelon%operator_contributes(i, distinct_loop_index)) then
                ! Update operator_index
                torelon%operator_index = torelon%operator_index + 1

                ! Compute operator contribution if loop contributes to operator
                do g = 1, 8
                    if (torelon%loop_contributes(g, i, distinct_loop_index)) then
                        ! Add loop contribution to operator with appropriate weighting
                        torelon%operators(:, torelon%operator_index, time_slice) &
                        = torelon%operators(:, torelon%operator_index, time_slice) &
                        + cmplx(torelon%loop_coefficients(g, i, distinct_loop_index), &
                        0.0_real64, kind=real64) * phi(:, g)
                    endif
                enddo
            endif
        enddo
    end subroutine

    ! Initialise glueball state
    subroutine init_torelon_momentum_state(torelon, P, q)
        implicit none
        class(torelon_momentum_state), intent(inout) :: torelon
        integer(int32), intent(in) :: P, q
        character(len=15) :: file_parity, file_momentum

        ! Check given parity is valid
        if (P /= 1 .and. P /= -1) then
            write(*, '(a, 4x, a)') "[Error][init_torelon_momentum_state]", &
            "Torelon parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Check given momentum is valid
        if (q < -(LS/2 - 1) .or. q > LS/2) then
            write(*, '(a, 4x, a, i0, a, i0, a)') "[Error][init_torelon_momentum_state]", &
            "Torelon momentum must be in the range [", -(LS/2 - 1), ",", LS/2, "]"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        endif

        ! Set number of distinct loops
        call torelon%set_number_of_distinct_loops()
        
        ! Assign parity to glueball state
        torelon%parity = P
        torelon%momentum = q

        ! Construct string identifying state
        select case (P)
        case(1)
            file_parity = 'P'
        case(-1)
            file_parity = 'M'
        case default
            write(*, '(a, 4x, a)') "[Error][init_torelon_momentum_state]", &
            "Torelon parity must be P = +1, -1"
            call mpi_abort(mpi_comm_world, 1, mpierr)
        end select
        write(file_momentum, '(i0)') q
        torelon%identifier = 'torelon_q' // trim(file_momentum) // 'PRC' // trim(file_parity) // 'P'

        ! Get symmetry coefficients for state
        call torelon%get_sym_coeff()

        ! Allocate and assign loop_coefficients
        call torelon%get_loop_coeff()

        ! Allocate and assign loop_contributes array
        ! An element of loop_contributes is TRUE only if the loop contributes to the state, which is determined by if its coefficient is non-zero
        allocate(torelon%loop_contributes(8, 2, torelon%number_of_distinct_loops))
        torelon%loop_contributes = (torelon%loop_coefficients /= 0)

        ! Allocate and assign operator_contributes array
        ! An element of operator_contributes is TRUE only if any of the symmetry transformations of the given loop contribute to the state
        allocate(torelon%operator_contributes(2, torelon%number_of_distinct_loops))
        torelon%operator_contributes = any(torelon%loop_contributes, dim=1)

        ! Find how many operators contribute to this state by counting the number of TRUE values in the operator_contributes array
        torelon%number_of_operators = count(torelon%operator_contributes)

        ! Allocate all measurement arrays
        call torelon%allocate_measurement_arrays()

        ! Reset operator_index ready for first measurement
        torelon%operator_index = 0
        call torelon%reset_operators()
    end subroutine
end module