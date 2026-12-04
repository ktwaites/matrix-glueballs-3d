module D4_states
    use matrix_glueball_3d_parameters
    use elementary_functions, only: exp_phase
    use D4_loops, only: loop_length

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
        type(loop_length), allocatable :: loop_members(:) ! Loop classes belonging to state
        integer(int32) :: number_of_distinct_loops ! Number of sets of distinct loops in given loop_length members given to state
        integer(int32) :: number_of_operators ! Number of operators projecting onto this state in the calculation
        integer(int32) :: winding(2) ! Winding coefficient of state
        complex(real64), allocatable :: winding_phase_factor(:,:) ! Winding phase factors of state. Shape: (0:NCOL-1, 0:NCOL-1)

        ! Measurement variables
        integer(int32) :: operator_index ! Index of operator being calculated during measurement stage
        complex(real64), allocatable :: operators(:,:) ! Operators contributing to the state from the current field configuration
        complex(real64), allocatable :: vevs(:,:,:) ! Vevs of operators contributing to the state
        complex(real64), allocatable :: corr_matrix(:,:,:,:,:) ! Correlation matrix of operators contributing to the state

        contains
            ! Check loop classes provided are valid and get number of distinct loops
            procedure :: validate_loops

            ! Calculate winding phase factors of state
            procedure :: get_winding_phase_factors

            ! Allocate variables used in calculation
            procedure :: allocate_measurement_arrays

            ! Reset measurement variables ready for next measurement
            procedure :: reset_operators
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
        logical, allocatable :: operator_contributes(:,:) ! Flags for whether a given set of loops can form an operator that projects onto this state. The first index accounts for each possible operator one can form from the loop. Array has shape (2 <number of distinct loops>)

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
            !! Setup functions
            ! Get symmetry coefficients for state, given spin and parity
            procedure :: get_sym_coeff=>get_D4_glueball_1d_irrep_sym_coeff

            ! Get symmetry coefficients for every operator one can construct from all provided distinct loops
            procedure :: get_loop_coeff=>get_D4_glueball_1d_irrep_loop_coeff

            ! Initialise glueball state with given spin and parity
            procedure :: init=>init_D4_glueball_1d_irrep_state

            !! Measurement functions
            procedure :: get_operator=>get_D4_glueball_1d_irrep_operator

            !! Output functions
    end type

    ! Class containing variables and methods unique to q=0 J=1 glueballs
    type, extends(double_operator_state) :: glueball_state_2d_irrep
        private

        ! Descriptor variables
        integer(int32) :: parity ! Parity quantum number

        contains
            !! Setup functions
            ! Get symmetry coefficients for state, given J=1 and parity
            procedure :: get_sym_coeff=>get_D4_glueball_2d_irrep_sym_coeff

            ! Get symmetry coefficients for every operator one can construct from all provided distinct loops
            procedure :: get_loop_coeff=>get_D4_glueball_2d_irrep_loop_coeff

            ! Initialise glueball state with given J=1 and parity
            procedure :: init=>init_D4_glueball_2d_irrep_state

            !! Measurement functions

            !! Output functions
    end type

    ! Class containing variables and methods unique to q=0 torelons
    type, extends(double_operator_state) :: torelon_state
    end type

    ! Class containing variables and methods unique to q/=0 torelons
    type, extends(double_operator_state) :: torelon_momentum_state
    end type

    contains


    ! ---------------------------------------- D4_state procedures ----------------------------------------- !

    ! Check loop classes used in calculation are valid and get number of distinct loops
    subroutine validate_loops(state)
        implicit none
        class(D4_state), intent(inout) :: state

        integer(int32) :: number_of_loop_types, loop_type, i, j
        integer(int32), allocatable :: number_of_distinct_loops(:), number_of_vertices(:)
        logical :: equal_vertex_count

        ! Get number of loop types
        number_of_loop_types = size(state%loop_members)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types), &
        number_of_vertices(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) = state%loop_members(loop_type)%get_number_of_distinct_loops()
            number_of_vertices(loop_type) = state%loop_members(loop_type)%get_number_of_vertices()
        enddo

        ! Check if any loop members have the same number of vertices and reject if they do
        equal_vertex_count = .false.
        do i = 1, number_of_loop_types
            do j = i+1, number_of_loop_types
                if (number_of_vertices(i) == number_of_vertices(j)) then
                    equal_vertex_count = .true.
                    exit
                endif
            enddo
            if (equal_vertex_count) exit
        enddo
        if (equal_vertex_count) then
            write(*, '(a, 4x, a)') "[Error][validate_loops]", &
            "Two instances of loop_length cannot have the same number of vertices"
            error stop
        endif

        ! Get total number of distinct loops across all loop types
        state%number_of_distinct_loops = sum(number_of_distinct_loops)
    end subroutine

    ! Allocate and calculate winding phase factors for state
    subroutine get_winding_phase_factors(state)
        implicit none
        class(D4_state), intent(inout) :: state

        integer(int32) :: n_x, n_y

        ! Allocate winding phase factor storage array
        if (allocated(state%winding_phase_factor)) deallocate(state%winding_phase_factor)
        allocate(state%winding_phase_factor(0:NCOL-1, 0:NCOL-1))

        ! Calculate winding phase factors
        if (all(state%winding == [0, 0])) then
            state%winding_phase_factor = cmplx(1.0_real64, 0.0_real64, kind=real64)
        else
            do n_y = 0, NCOL-1
                do n_x = 0, NCOL-1
                    state%winding_phase_factor(n_x, n_y) = exp_phase(&
                        -2.0_real64 * PI * real(state%winding(1) * n_x + state%winding(2) * n_y, kind=real64) &
                        / real(NCOL, kind=real64) &
                    )
                enddo
            enddo
        endif
    end subroutine

    ! Allocate arrays storing operators, vevs and correlation matrix
    subroutine allocate_measurement_arrays(state, my_rank)
        implicit none
        class(D4_state), intent(inout) :: state
        integer(int32), intent(in), optional :: my_rank

        logical :: allocate_operators, allocate_measurments

        ! By default, assume this is a non-MPI program, and so allocate all arrays
        if (present(my_rank)) then
            allocate_operators = (my_rank /= 0)
            allocate_measurments = (my_rank == 0)
        else
            allocate_operators = .true.
            allocate_measurments = .true.
        endif

        ! Allocate all storage variables
        if (allocate_operators) then
            allocate(state%operators(2, state%number_of_operators))
        endif
        if (allocate_measurments) then
            allocate(state%vevs(2, state%number_of_operators, NUM_BINS), &
            state%corr_matrix(2, state%number_of_operators, state%number_of_operators, &
            0:MAX_DELTA_T, NUM_BINS))
        endif
    end subroutine

    ! Reset measurement variables operator_index and operators, ready for the next measurement to take place
    subroutine reset_operators(state)
        implicit none
        class(D4_state), intent(inout) :: state

        ! Check operator_index has not gone out of bounds on the previous measurement
        if (state%operator_index > state%number_of_operators + 1) then
            write(*, '(a, 4x, a)') "[Error][reset_operators]", &
            "operator_index out of bounds, making previous measurment void"
            error stop
        endif

        ! Reset operator_index and operators
        state%operator_index = 1
        state%operators = 0.0_real64
    end subroutine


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
                error stop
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
                error stop
            end select
        case default
            write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_1d_irrep_sym_coeff]", &
            "Invalid spin:", glueball%spin
            error stop
        end select
    end subroutine

    ! Find symmetry coefficients for all distinct loops, taking into account their intraloop degeneracies
    subroutine get_D4_glueball_1d_irrep_loop_coeff(glueball)
        implicit none
        class(glueball_state_1d_irrep), intent(inout) :: glueball

        integer(int32) :: loop_index, overall_distinct_loop_index, number_of_loop_types, loop_type
        integer(int32), allocatable :: number_of_distinct_loops(:), number_of_loops(:), &
        distinct_loop_index(:), equivalent_index(:,:)
        logical, allocatable :: distinct_loops(:)

        ! Get number of loop types
        number_of_loop_types = size(glueball%loop_members)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types), number_of_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) &
            = glueball%loop_members(loop_type)%get_number_of_distinct_loops()
            number_of_loops(loop_type) = glueball%loop_members(loop_type)%get_number_of_loops()
        enddo

        ! Check loop_members have been validated
        if (glueball%number_of_distinct_loops /= sum(number_of_distinct_loops)) then
            write(*, '(a, 4x, a)') "[Warning][get_D4_glueball_1d_irrep_loop_coeff]", &
            "Loop classes have not been validated"
            call glueball%validate_loops()
        endif

        ! Allocate loop coefficient array
        if (allocated(glueball%loop_coefficients)) deallocate(glueball%loop_coefficients)
        allocate(glueball%loop_coefficients(8, glueball%number_of_distinct_loops))
        glueball%loop_coefficients = 0

        ! Find loop coefficients for every distinct loop for this state
        overall_distinct_loop_index = 0
        do loop_type = 1, number_of_loop_types
            ! Get indices of distinct loops and equivalent indices in this loop type
            allocate(distinct_loop_index(number_of_loops(loop_type)), &
            distinct_loops(number_of_loops(loop_type)), &
            equivalent_index(8, number_of_distinct_loops(loop_type)))
            distinct_loop_index = glueball%loop_members(loop_type)%get_distinct_loop_index()
            distinct_loops = glueball%loop_members(loop_type)%get_distinct_loops()
            equivalent_index = glueball%loop_members(loop_index)%get_equivalent_index()

            ! Iterate over distinct loops in this loop type
            ! loop_index refers to the index of the loop within the loop_length member, so includes degenerate loops. Therefore max(loop_index) >= number_of_distinct_loops(loop_type).
            do loop_index = 1, number_of_loops(loop_type)
                ! If this is a distinct loop, compute its loop coefficients
                if (distinct_loops(loop_index)) then
                    ! Update operator_index and check it has not gone out of bounds
                    overall_distinct_loop_index = overall_distinct_loop_index + 1
                    if (overall_distinct_loop_index > glueball%number_of_distinct_loops) then
                        write(*, '(a, 4x, a)') "[Error][get_D4_glueball_1d_irrep_loop_coeff]", &
                        "operator_index has gone out of bounds"
                    endif

                    ! Check the distinct loop index is valid
                    if (&
                        distinct_loop_index(loop_index) < 1 &
                        .or. distinct_loop_index(loop_index) > number_of_distinct_loops(loop_type)&
                        ) then
                        write(*, '(a, 4x, a)') "[Error][get_D4_glueball_1d_irrep_loop_coeff]", &
                        "distinct loop index must be in the range [1, <number of distinct loops>]"
                        error stop
                    endif

                    ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
                    glueball%loop_coefficients(:, overall_distinct_loop_index) &
                    = glueball%factorise_operator(&
                        equivalent_index(:, distinct_loop_index(loop_index)) &
                    )
                endif
            enddo

            ! Deallocate arrays specific to this loop type
            deallocate(distinct_loop_index, distinct_loops, equivalent_index)
        enddo
    end subroutine

    ! Initialise glueball state
    subroutine init_D4_glueball_1d_irrep_state(glueball, J, P, loop_members, my_rank)
        implicit none
        class(glueball_state_1d_irrep), intent(inout) :: glueball
        integer(int32), intent(in) :: J, P
        class(loop_length), intent(in) :: loop_members(:)
        integer(int32), intent(in), optional :: my_rank

        character(len=15) :: file_spin, file_parity

        ! Check given spin and parity are valid
        if (J /= 0 .and. J /= 2) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_1d_irrep_state]", &
            "Glueball spin for 1d irrep state must be J = 0, 2"
            error stop
        endif
        if (P /= 1 .and. P /= -1) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_1d_irrep_state]", &
            "Glueball parity must be P = +1, -1"
            error stop
        endif

        ! Check if any loop members have the same number of vertices and reject if they do
        allocate(glueball%loop_members(size(loop_members)))
        glueball%loop_members = loop_members
        call glueball%validate_loops()
        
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
            error stop
        end select
        glueball%identifier = 'glueball_J' // trim(file_spin) // trim(file_parity) // 'q0'

        ! Get symmetry coefficients for state
        call glueball%get_sym_coeff()

        ! Allocate and assign loop_coefficients
        call glueball%get_loop_coeff()

        ! Allocate and assign loop_contributes array
        ! An element of loop_contributes is TRUE only if the loop contributes to the state, which is determined by if its coefficient is non-zero
        allocate(glueball%loop_contributes(8, glueball%number_of_distinct_loops))
        glueball%loop_contributes = (glueball%loop_coefficients == 0)

        ! Allocate and assign operator_contributes array
        ! An element of operator_contributes is TRUE only if any of the symmetry transformations of the given loop contribute to the state
        allocate(glueball%operator_contributes(glueball%number_of_distinct_loops))
        glueball%operator_contributes = any(glueball%loop_contributes, dim=1)

        ! Find how many operators contribute to this state by counting the number of TRUE values in the operator_contributes array
        glueball%number_of_operators = count(glueball%operator_contributes)

        ! Define glueball winding as (0,0) and get phase factors
        glueball%winding = [0, 0]
        call glueball%get_winding_phase_factors()

        ! Reset operator_index ready for first measurement
        glueball%operator_index = 1
        call glueball%reset_operators()

        ! Allocate all storage variables
        call glueball%allocate_measurement_arrays(my_rank)
    end subroutine

    ! Calculate the glueball (w=(0,0)) operator given from a given set of loops
    ! 
    ! Inputs:
    !  * glueball: state object containing data on loops, used to sum loop transformations correctly. Also
    !    contains index of which element of operators array result should be saved to (operator_index)
    !  * phi(0:NCOL-1, 0:NCOL-1, LS, LS, 8): loops calculated from loop_twisted_propagator in loop_length
    !    class, for every twisted configuration (indices 1 & 2), at every lattice site (indices 3 & 4) and
    !    for every symmetry transformation (index 5)
    !  * loop_index: overall index of distinct loop set, phi, being passed into function
    !
    ! Outputs:
    !  * glueball%operators: array is updated with newly calculated operator at the given index with both
    !    Re and Im parts in index 1
    !  * glueball%operator_index: updated and returned ready for the next operator to be calculated

    subroutine get_D4_glueball_1d_irrep_operator(glueball, phi, loop_index)
        implicit none
        class(glueball_state_1d_irrep), intent(inout) :: glueball
        complex(real64), intent(in) :: phi(0:NCOL-1, 0:NCOL-1, LS, LS, 8)
        integer(int32) :: loop_index

        complex(real64) :: winding_sum(LS, LS)
        real(real64) :: lattice_sum(2)
        integer(int32) :: n_x, n_y, x, y, g

        ! Look up whether operator should be calculated
        if (glueball%operator_contributes(loop_index)) then
            ! Compute operator contribution if loop contributes to operator
            do g = 1, 8
                if (glueball%loop_contributes(g, loop_index)) then
                    ! Calculate winding sum
                    winding_sum = cmplx(0.0_real64, 0.0_real64, kind=real64)
                    do concurrent (n_x = 0:NCOL-1, n_y = 0:NCOL-1)
                        winding_sum = winding_sum + phi(n_x, n_y, :, :, g)
                    enddo

                    ! Calculate sum over lattice
                    lattice_sum = 0.0_real64
                    do concurrent (x = 1:LS, y = 1:LS)
                        lattice_sum(1) = lattice_sum(1) + winding_sum(x, y)%re
                        lattice_sum(2) = lattice_sum(2) + winding_sum(x, y)%im
                    enddo

                    ! Add loop contribution to operator with appropriate weighting
                    glueball%operators(:, glueball%operator_index) &
                    = glueball%operators(:, glueball%operator_index) &
                    + cmplx(&
                        real(glueball%loop_coefficients(g, loop_index), kind=real64) * lattice_sum, &
                        0.0_real64, &
                        kind=real64&
                    )
                endif
            enddo
            ! Update operator_index
            glueball%operator_index = glueball%operator_index + 1
        endif
    end subroutine


    ! --------------------------------- glueball_state_2d_irrep procedures --------------------------------- !

    ! Define symmetry coefficients for glueball states based on parity quantum number (spin = 1)
    ! P is always in [-1, 1]
    subroutine get_D4_glueball_2d_irrep_sym_coeff(glueball)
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
            error stop
        end select
    end subroutine

    ! Find symmetry coefficients for all distinct loops, taking into account their intraloop degeneracies
    subroutine get_D4_glueball_2d_irrep_loop_coeff(glueball)
        implicit none
        class(glueball_state_2d_irrep), intent(inout) :: glueball

        integer(int32) :: loop_index, overall_distinct_loop_index, number_of_loop_types, loop_type
        integer(int32), allocatable :: number_of_distinct_loops(:), number_of_loops(:), &
        distinct_loop_index(:), equivalent_index(:,:)
        logical, allocatable :: distinct_loops(:)

        ! Get number of loop types
        number_of_loop_types = size(glueball%loop_members)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types), &
        number_of_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) &
            = glueball%loop_members(loop_type)%get_number_of_distinct_loops()
            number_of_loops(loop_type) = glueball%loop_members(loop_type)%get_number_of_loops()
        enddo

        ! Check loop_members have been validated
        if (glueball%number_of_distinct_loops /= sum(number_of_distinct_loops)) then
            write(*, '(a, 4x, a)') "[Warning][get_D4_glueball_2d_irrep_loop_coeff]", &
            "Loop classes have not been validated"
            call glueball%validate_loops()
        endif

        ! Allocate loop coefficient array
        if (allocated(glueball%loop_coefficients)) deallocate(glueball%loop_coefficients)
        allocate(glueball%loop_coefficients(8, 2, glueball%number_of_distinct_loops))
        glueball%loop_coefficients = 0

        ! Find loop coefficients for every distinct loop for this state
        overall_distinct_loop_index = 0
        do loop_type = 1, number_of_loop_types
            ! Get indices of distinct loops and equivalent indices in this loop type
            allocate(distinct_loop_index(number_of_loops(loop_type)), &
            distinct_loops(number_of_loops(loop_type)), &
            equivalent_index(8, number_of_distinct_loops(loop_type)))
            distinct_loop_index = glueball%loop_members(loop_type)%get_distinct_loop_index()
            distinct_loops = glueball%loop_members(loop_type)%get_distinct_loops()
            equivalent_index = glueball%loop_members(loop_index)%get_equivalent_index()

            ! Iterate over distinct loops in this loop type
            ! loop_index refers to the index of the loop within the loop_length member, so includes degenerate loops. Therefore max(loop_index) >= number_of_distinct_loops(loop_type).
            do loop_index = 1, number_of_loops(loop_type)
                ! If this is a distinct loop, compute its loop coefficients
                if (distinct_loops(loop_index)) then
                    ! Update overall_distinct_loop_index and check it has not gone out of bounds
                    overall_distinct_loop_index = overall_distinct_loop_index + 1
                    if (overall_distinct_loop_index > glueball%number_of_distinct_loops) then
                        write(*, '(a, 4x, a)') "[Error][get_D4_glueball_2d_irrep_loop_coeff]", &
                        "operator_index has gone out of bounds"
                    endif

                    ! Check the distinct loop index is valid
                    if (&
                        distinct_loop_index(loop_index) < 1 &
                        .or. distinct_loop_index(loop_index) > number_of_distinct_loops(loop_type)&
                        ) then
                        write(*, '(a, 4x, a)') "[Error][get_D4_glueball_2d_irrep_loop_coeff]", &
                        "distinct loop index must be in the range [1, <number of distinct loops>]"
                        error stop
                    endif

                    ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
                    glueball%loop_coefficients(:, :, overall_distinct_loop_index) &
                    = glueball%factorise_operator(&
                        equivalent_index(:, distinct_loop_index(loop_index)) &
                    )
                endif
            enddo

            ! Deallocate arrays specific to this loop type
            deallocate(distinct_loop_index, distinct_loops, equivalent_index)
        enddo
    end subroutine

    ! Initialise glueball state
    subroutine init_D4_glueball_2d_irrep_state(glueball, P, loop_members, my_rank)
        implicit none
        class(glueball_state_2d_irrep), intent(inout) :: glueball
        integer(int32), intent(in) :: P
        class(loop_length), intent(in) :: loop_members(:)
        integer(int32), intent(in), optional :: my_rank
        character(len=15) :: file_parity

        ! Check given parity is valid
        if (P /= 1 .and. P /= -1) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_2d_irrep_state]", &
            "Glueball parity must be P = +1, -1"
            error stop
        endif

        ! Check if any loop members have the same number of vertices and reject if they do
        allocate(glueball%loop_members(size(loop_members)))
        glueball%loop_members = loop_members
        call glueball%validate_loops()
        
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
            error stop
        end select
        glueball%identifier = 'glueball_J1' // trim(file_parity) // 'q0'

        ! Get symmetry coefficients for state
        call glueball%get_sym_coeff()

        ! Allocate and assign loop_coefficients
        call glueball%get_loop_coeff()

        ! Allocate and assign loop_contributes array
        ! An element of loop_contributes is TRUE only if the loop contributes to the state, which is determined by if its coefficient is non-zero
        allocate(glueball%loop_contributes(8, 2, glueball%number_of_distinct_loops))
        glueball%loop_contributes = (glueball%loop_coefficients == 0)

        ! Allocate and assign operator_contributes array
        ! An element of operator_contributes is TRUE only if any of the symmetry transformations of the given loop contribute to the state
        allocate(glueball%operator_contributes(2, glueball%number_of_distinct_loops))
        glueball%operator_contributes = any(glueball%loop_contributes, dim=1)

        ! Find how many operators contribute to this state by counting the number of TRUE values in the operator_contributes array
        glueball%number_of_operators = count(glueball%operator_contributes)

        ! Define glueball winding as (0,0) and get phase factors
        glueball%winding = [0, 0]
        call glueball%get_winding_phase_factors()

        ! Reset operator_index ready for first measurement
        glueball%operator_index = 1
        call glueball%reset_operators()

        ! Allocate all measurement arrays
        call glueball%allocate_measurement_arrays(my_rank)
    end subroutine
end module