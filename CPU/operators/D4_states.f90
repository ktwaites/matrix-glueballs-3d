module D4_states
    use matrix_glueball_3d_parameters
    use D4_loops, only: loop_length

    implicit none

    ! Class containing variables and methods common to all states
    type D4_state
        private

        ! Decriptor variables
        character(len=255) :: identifier ! String identifying the state, used when outputting vev and correlation matrix results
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
end module