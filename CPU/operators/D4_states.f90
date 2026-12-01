module D4_states
    use matrix_glueball_3d_parameters
    use D4_loops, only: loop_length

    implicit none

    ! Class containing variables and methods common to all states
    type D4_state
        private

        ! Decriptor variables
        character(len=255) :: identifier ! String identifying the state, used when outputting vev and correlation matrix results
        integer(int32) :: number_of_distinct_loops ! Number of sets of distinct loops in given loop_length members given to state
        integer(int32) :: number_of_operators ! Number of operators projecting onto this state in the calculation
        complex(real64) :: symmetry_coefficients(8) ! Coefficients multiplying loops that determinine the quantum numbers of each operator
        integer(int32) :: winding(2) ! Winding coefficient of state

        ! Loops that contribute to the state and their info
        complex(real64), allocatable :: loop_coefficients(:,:) ! Symmetry coefficients for each loop, taking into account the intraloop degeneracies
        logical, allocatable :: loop_contributes(:,:) ! Flags for whether a given loop should be added to operators for this state
        logical, allocatable :: operator_contributes(:) ! Flags for whether a given set of loops can form an operator that projects onto this state

        ! Measurement variables
        real(real64), allocatable :: operators(:,:) ! Operators contributing to the state from the current field configuration
        real(real64), allocatable :: vevs(:,:,:) ! Vevs of operators contributing to the state
        real(real64), allocatable :: corr_matrix(:,:,:,:,:) ! Correlation matrix of operators contributing to the state
    end type

    ! Class containing variables and methods unique to q=0 glueballs
    type, extends(D4_state) :: glueball_state
        private

        ! Descriptor variables
        integer(int32) :: spin ! Spin quantum number
        integer(int32) :: parity ! Parity quantum number

        contains
            procedure :: get_sym_coeff=>get_D4_glueball_sym_coeff
            procedure :: get_loop_coeff=>get_D4_glueball_loop_coeff
            procedure :: init=>init_D4_glueball_state
    end type

    ! Class containing variables and methods unique to q=0 torelons
    type, extends(D4_state) :: torelon_state
    end type

    ! Class containing variables and methods unique to q/=0 torelons
    type, extends(D4_state) :: torelon_momentum_state
    end type

    contains

    ! Define symmetry coefficients for glueball states based on spin and parity quantum numbers
    ! J is always in [0, 1, 2]
    ! P is always in [-1, 1]
    ! Group element indices:
    !  * g=1 -> id
    !  * g=2 -> R
    !  * g=3 -> R2
    !  * g=4 -> R3
    !  * g=5 -> P
    !  * g=6 -> PR
    !  * g=7 -> PR2
    !  * g=8 -> PR3
    subroutine get_D4_glueball_sym_coeff(glueball)
        class(glueball_state), intent(inout) :: glueball

        ! Define P=+ symmetry coefficients for each allowed spin
        select case (glueball%spin)
        case(0)
            select case (glueball%parity)
            case(1)
                glueball%symmetry_coefficients = [&
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64) &
                ]
            case(-1)
                glueball%symmetry_coefficients = [&
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64) &
                ]
            case default
                write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_sym_coeff]", &
                "Invalid parity:", glueball%parity
                error stop
            end select
        case(1)
            select case (glueball%parity)
            case(1)
                glueball%symmetry_coefficients = [&
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, 1.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, -1.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, 1.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, -1.0_real64, kind=real64) &
                ]
            case(-1)
                glueball%symmetry_coefficients = [&
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, 1.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, -1.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, -1.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(0.0_real64, 1.0_real64, kind=real64) &
                ]
            case default
                write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_sym_coeff]", &
                "Invalid parity:", glueball%parity
                error stop
            end select
        case(2)
            select case (glueball%parity)
            case(1)
                glueball%symmetry_coefficients = [&
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64) &
                ]
            case(-1)
                glueball%symmetry_coefficients = [&
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(-1.0_real64, 0.0_real64, kind=real64), &
                    cmplx(1.0_real64, 0.0_real64, kind=real64) &
                ]
            case default
                write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_sym_coeff]", &
                "Invalid parity:", glueball%parity
                error stop
            end select
        case default
            write(*, '(a, 4x, a, 2x, i0)') "[Error][get_D4_glueball_sym_coeff]", &
            "Invalid spin:", glueball%spin
            error stop
        end select
    end subroutine

    ! Find symmetry coefficients for all distinct loops, taking into account their intraloop degeneracies
    subroutine get_D4_glueball_loop_coeff(glueball, loop_members)
        implicit none
        class(glueball_state), intent(inout) :: glueball
        class(loop_length), intent(in) :: loop_members(:)

        integer(int32) :: g, loop_index, operator_index, number_of_loop_types, loop_type, i, j
        integer(int32), allocatable :: number_of_distinct_loops(:), number_of_vertices(:), &
        number_of_loops(:), distinct_loop_index(:), equivalent_index(:,:)
        logical :: equal_vertex_count
        logical, allocatable :: distinct_loops(:)

        ! Get number of loop types
        number_of_loop_types = size(loop_members)

        ! Allocate storage for loop data
        allocate(number_of_distinct_loops(number_of_loop_types), &
        number_of_vertices(number_of_loop_types), &
        number_of_loops(number_of_loop_types))

        ! Get loop data for each loop type
        do loop_type = 1, number_of_loop_types
            number_of_distinct_loops(loop_type) = loop_members(loop_type)%get_number_of_distinct_loops()
            number_of_vertices(loop_type) = loop_members(loop_type)%get_number_of_vertices()
            number_of_loops(loop_type) = loop_members(loop_type)%get_number_of_loops()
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
            write(*, '(a, 4x, a)') "[Error][get_D4_glueball_loop_coeff]", &
            "Two instances of loop_length cannot have the same number of vertices"
            error stop
        endif

        ! Get total number of distinct loops across all loop types
        glueball%number_of_distinct_loops = sum(number_of_distinct_loops)

        ! Allocate loop coefficient array
        if (allocated(glueball%loop_coefficients)) deallocate(glueball%loop_coefficients)
        allocate(glueball%loop_coefficients(8, glueball%number_of_distinct_loops))
        glueball%loop_coefficients = 0

        ! Find loop coefficients for every distinct loop for this state
        operator_index = 0
        do loop_type = 1, number_of_loop_types
            ! Get indices of distinct loops and equivalent indices in this loop type
            allocate(distinct_loop_index(number_of_loops(loop_type)), &
            distinct_loops(number_of_loops(loop_type)), &
            equivalent_index(8, number_of_distinct_loops(loop_type)))
            distinct_loop_index = loop_members(loop_type)%get_distinct_loop_index()
            distinct_loops = loop_members(loop_type)%get_distinct_loops()
            equivalent_index = loop_members(loop_index)%get_equivalent_index()

            ! Iterate over distinct loops in this loop type
            ! loop_index refers to the index of the loop within the loop_length member, so includes degenerate loops. Therefore max(loop_index) >= number_of_distinct_loops(loop_type).
            do loop_index = 1, number_of_loops(loop_type)
                ! If this is a distinct loop, compute its loop coefficients
                if (distinct_loops(loop_index)) then
                    ! Update operator_index and check it has not gone out of bounds
                    operator_index = operator_index + 1
                    if (operator_index > glueball%number_of_distinct_loops) then
                        write(*, '(a, 4x, a)') "[Error][get_D4_glueball_loop_coeff]", &
                        "operator_index has gone out of bounds"
                    endif

                    ! Check the distinct loop index is valid
                    if (&
                        distinct_loop_index(loop_index) < 1 &
                        .or. distinct_loop_index(loop_index) > number_of_distinct_loops(loop_type)&
                        ) then
                        write(*, '(a, 4x, a)') "[Error][get_D4_glueball_loop_coeff]", &
                        "distinct loop index must be in the range [1, <number of distinct loops>]"
                        error stop
                    endif

                    ! Add symmetry coefficients for each transformation, taking into account which transformations are degenerate
                    do g = 1, 8
                        ! If the transformation is distinct, then this is the first time this loop has been encouterred in the factorisation. If not, the element of equivalent_index gives what transformation it is equivalent to, and hence how this loop factorises.
                        if (equivalent_index(g, distinct_loop_index(loop_index)) == 0) then
                            glueball%loop_coefficients(g, operator_index) = glueball%symmetry_coefficients(g)
                        else
                            glueball%loop_coefficients(&
                                equivalent_index(g, distinct_loop_index(loop_index)), &
                                operator_index &
                            ) = glueball%loop_coefficients(&
                                equivalent_index(g, distinct_loop_index(loop_index)), &
                                operator_index &
                            ) &
                            + glueball%symmetry_coefficients(g)
                        endif
                    enddo
                endif
            enddo

            ! Deallocate arrays specific to this loop type
            deallocate(distinct_loop_index, distinct_loops, equivalent_index)
        enddo
    end subroutine

    ! Initialise glueball state
    subroutine init_D4_glueball_state(glueball, J, P, loop_members, my_rank)
        implicit none
        class(glueball_state), intent(inout) :: glueball
        integer(int32), intent(in) :: J, P
        class(loop_length), intent(in) :: loop_members(:)
        integer(int32), intent(in), optional :: my_rank

        integer(int32) :: number_of_loop_types, number_of_vertices(size(loop_members)), loop_type, i, k
        logical :: equal_vertex_count, allocate_operators, allocate_measurments
        character(len=15) :: file_spin, file_parity

        ! Check given spin and parity are valid
        if (J /= 0 .and. J /= 1 .and. J /= 2) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_state]", &
            "Glueball spin must be J = 0, 1, 2"
            error stop
        endif
        if (P /= 1 .and. P /= -1) then
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_state]", &
            "Glueball parity must be P = +1, -1"
            error stop
        endif

        ! Check if any loop members have the same number of vertices and reject if they do
        number_of_loop_types = size(loop_members)
        do loop_type = 1, number_of_loop_types
            number_of_vertices(loop_type) = loop_members(loop_type)%get_number_of_vertices()
        enddo
        equal_vertex_count = .false.
        do i = 1, number_of_loop_types
            do k = i+1, number_of_loop_types
                if (number_of_vertices(i) == number_of_vertices(k)) then
                    equal_vertex_count = .true.
                    exit
                endif
            enddo
            if (equal_vertex_count) exit
        enddo
        if (equal_vertex_count) then
            write(*, '(a, 4x, a)') "[Error][get_D4_glueball_loop_coeff]", &
            "Two instances of loop_length cannot have the same number of vertices"
            error stop
        endif

        ! By default, assume this is a non-MPI program, and so allocate all arrays
        if (present(my_rank)) then
            allocate_operators = (my_rank /= 0)
            allocate_measurments = (my_rank == 0)
        else
            allocate_operators = .true.
            allocate_measurments = .true.
        endif
        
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
            write(*, '(a, 4x, a)') "[Error][init_D4_glueball_state]", &
            "Glueball parity must be P = +1, -1"
            error stop
        end select
        glueball%identifier = 'glueball_J' // trim(file_spin) // trim(file_parity) // 'q0'

        ! Get symmetry coefficients for state
        call glueball%get_sym_coeff()

        ! Allocate and assign loop_coefficients
        call glueball%get_loop_coeff(loop_members)

        ! Allocate and assign loop_contributes array
        ! An element of loop_contributes is TRUE only if the loop contributes to the state, which is determined by if its coefficient is non-zero
        allocate(glueball%loop_contributes(8, glueball%number_of_distinct_loops))
        glueball%loop_contributes = (abs(glueball%loop_coefficients) <= epsilon(1.0_real64))

        ! Allocate and assign operator_contributes array
        ! An element of operator_contributes is TRUE only if any of the symmetry transformations of the given loop contribute to the state
        allocate(glueball%operator_contributes(glueball%number_of_distinct_loops))
        glueball%operator_contributes = any(glueball%loop_contributes, dim=1)

        ! Find how many operators contribute to this state by counting the number of TRUE values in the operator_contributes array
        glueball%number_of_operators = count(glueball%operator_contributes)

        ! Allocate all storage variables
        if (allocate_operators) then
            allocate(glueball%operators(2, glueball%number_of_operators))
        endif
        if (allocate_measurments) then
            allocate(glueball%vevs(2, glueball%number_of_operators, NUM_BINS), &
            glueball%corr_matrix(2, glueball%number_of_operators, glueball%number_of_operators, &
            0:MAX_DELTA_T, NUM_BINS))
        endif
    end subroutine
end module