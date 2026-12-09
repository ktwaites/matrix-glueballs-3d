module linalg
    use iso_fortran_env, only : int32, real32, real64
    implicit none

    interface eigenpairs
        module procedure eigenpairs_real_symmetric
    end interface

    interface generalised_eigenpairs
        module procedure generalised_eigenpairs_real_symmetric
        module procedure generalised_eigenpairs_complex_Hermitian
    end interface

    interface solve_linear_system
        module procedure solve_linear_system_real32
        module procedure solve_linear_system_complex32
        module procedure solve_linear_system_real64
        module procedure solve_linear_system_complex64
        module procedure solve_linear_system_multi_rhs_real32
        module procedure solve_linear_system_multi_rhs_complex32
        module procedure solve_linear_system_multi_rhs_real64
        module procedure solve_linear_system_multi_rhs_complex64
    end interface

    interface det_2x2
        module procedure det_2x2_real32
        module procedure det_2x2_complex32
        module procedure det_2x2_real64
        module procedure det_2x2_complex64
    end interface

    interface determinant
        module procedure determinant_real32
        module procedure determinant_complex32
        module procedure determinant_real64
        module procedure determinant_complex64
    end interface

    interface hermc
        module procedure hermc_complex32
        module procedure hermc_complex64
    end interface

    interface trace
        module procedure trace_real32
        module procedure trace_real64
        module procedure trace_complex32
        module procedure trace_complex64
    end interface

    interface print_matrix
        module procedure print_matrix_real32
        module procedure print_matrix_complex32
        module procedure print_matrix_real64
        module procedure print_matrix_complex64
    end interface

    contains

    ! Print matrix to screen
    subroutine print_matrix_real32(matrix)
        implicit none
        real(real32), dimension(:,:), intent(in) :: matrix

        integer(int32) :: i, j

        do i = 1, size(matrix, dim=1)
            do j = 1, size(matrix, dim=2)
                write(6, '(f0.6, 4x)', advance='no') matrix(i,j)
            enddo
            print *, ""
        enddo
        print *, ""
    end subroutine

    subroutine print_matrix_complex32(matrix)
        implicit none
        complex(real32), dimension(:,:), intent(in) :: matrix

        integer(int32) :: i, j

        do i = 1, size(matrix, dim=1)
            do j = 1, size(matrix, dim=2)
                write(6, '(f0.6, a, f0.6, a, 4x)', advance='no') matrix(i,j)%re, "+",&
                matrix(i,j)%im, "i"
            enddo
            print *, ""
        enddo
        print *, ""
    end subroutine

    subroutine print_matrix_real64(matrix)
        implicit none
        real(real64), dimension(:,:), intent(in) :: matrix

        integer(int32) :: i, j

        do i = 1, size(matrix, dim=1)
            do j = 1, size(matrix, dim=2)
                write(6, '(f0.6, 4x)', advance='no') matrix(i,j)
            enddo
            print *, ""
        enddo
        print *, ""
    end subroutine

    subroutine print_matrix_complex64(matrix)
        implicit none
        complex(real64), dimension(:,:), intent(in) :: matrix

        integer(int32) :: i, j

        do i = 1, size(matrix, dim=1)
            do j = 1, size(matrix, dim=2)
                write(6, '(f0.6, a, f0.6, a, 4x)', advance='no') matrix(i,j)%re, "+",&
                matrix(i,j)%im, "i"
            enddo
            print *, ""
        enddo
        print *, ""
    end subroutine

    ! Return identity matrix of size nxn and numeric type given by kind
    pure function eye_real32(n) result(eye)
        implicit none

        integer(int32), intent(in) :: n
        real(real32) :: eye(n,n)

        integer(int32) :: i

        eye = 0.0_real32
        do i = 1, n
            eye(i,i) = 1.0_real32
        enddo
    end function

    pure function eye_complex32(n) result(eye)
        implicit none

        integer(int32), intent(in) :: n
        complex(real32) :: eye(n,n)

        integer(int32) :: i

        eye = cmplx(0.0_real32, 0.0_real32, kind=real32)
        do i = 1, n
            eye(i,i) = cmplx(1.0_real32, 0.0_real32, kind=real32)
        enddo
    end function

    pure function eye_real64(n) result(eye)
        implicit none

        integer(int32), intent(in) :: n
        real(real64) :: eye(n,n)

        integer(int32) :: i

        eye = 0.0_real64
        do i = 1, n
            eye(i,i) = 1.0_real64
        enddo
    end function

    pure function eye_complex64(n) result(eye)
        implicit none

        integer(int32), intent(in) :: n
        complex(real64) :: eye(n,n)

        integer(int32) :: i

        eye = cmplx(0.0_real64, 0.0_real64, kind=real64)
        do i = 1, n
            eye(i,i) = cmplx(1.0_real64, 0.0_real64, kind=real64)
        enddo
    end function

    ! Output hermitian conjugate of matrix
    pure function hermc_complex32(matrix) result(hermc)
        implicit none
        complex(real32), intent(in) :: matrix(:,:)
        complex(real32) :: hermc(size(matrix, dim=1), size(matrix, dim=2))

        hermc = conjg(transpose(matrix))
    end function

    pure function hermc_complex64(matrix) result(hermc)
        implicit none
        complex(real64), intent(in) :: matrix(:,:)
        complex(real64) :: hermc(size(matrix, dim=1), size(matrix, dim=2))

        hermc = conjg(transpose(matrix))
    end function

    ! Calculate normalised trace of matrix
    pure function trace_real32(matrix) result(trace)
        implicit none
        real(real32), intent(in) :: matrix(:,:)
        real(real32) :: trace

        integer(int32) :: n, i

        n = size(matrix, dim=1)
        trace = 0.0_real32
        do i = 1, n
            trace = trace + matrix(i,i)
        enddo
        trace = trace / real(n, kind=real32)
    end function

    pure function trace_real64(matrix) result(trace)
        implicit none
        real(real64), intent(in) :: matrix(:,:)
        real(real64) :: trace

        integer(int32) :: n, i

        n = size(matrix, dim=1)
        trace = 0.0_real64
        do i = 1, n
            trace = trace + matrix(i,i)
        enddo
        trace = trace / real(n, kind=real64)
    end function

    pure function trace_complex32(matrix) result(trace)
        implicit none
        complex(real32), intent(in) :: matrix(:,:)
        complex(real32) :: trace

        integer(int32) :: n, i

        n = size(matrix, dim=1)
        trace = cmplx(0.0_real32, 0.0_real32, kind=real32)
        do i = 1, n
            trace = trace + matrix(i,i)
        enddo
        trace = trace / real(n, kind=real32)
    end function

    pure function trace_complex64(matrix) result(trace)
        implicit none
        complex(real64), intent(in) :: matrix(:,:)
        complex(real64) :: trace

        integer(int32) :: n, i

        n = size(matrix, dim=1)
        trace = cmplx(0.0_real64, 0.0_real64, kind=real64)
        do i = 1, n
            trace = trace + matrix(i,i)
        enddo
        trace = trace / real(n, kind=real64)
    end function

    ! Solve a general real system Ax=b using LAPACK routine SGESV.
    function solve_linear_system_real32(A, b) result(x)
        implicit none

        real(real32), intent(in) :: A(:,:), b(:)
        real(real32) :: x(size(b))

        real(real32), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, info

        n = size(A, 1)

        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"

        if (size(b) /= n) &
        error stop "[Error][solve_linear_system]    b must have size n"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        x = b

        ! SGESV overwrites A and b, so solve using local copies.
        call SGESV(n, 1, Acopy, n, ipiv, x, n, info)

        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    SGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    SGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_real32

    ! Solve a general complex system Ax=b using LAPACK routine CGESV.
    function solve_linear_system_complex32(A, b) result(x)
        implicit none

        complex(real32), intent(in) :: A(:,:), b(:)
        complex(real32) :: x(size(b))

        complex(real32), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, info

        n = size(A, 1)

        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"

        if (size(b) /= n) &
        error stop "[Error][solve_linear_system]    b must have size n"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        x = b

        ! CGESV overwrites A and b, so solve using local copies.
        call CGESV(n, 1, Acopy, n, ipiv, x, n, info)

        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    CGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    CGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_complex32

    ! Solve a general real system Ax=b using LAPACK routine DGESV.
    function solve_linear_system_real64(A, b) result(x)
        implicit none

        real(real64), intent(in) :: A(:,:), b(:)
        real(real64) :: x(size(b))

        real(real64), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, info

        n = size(A, 1)

        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"

        if (size(b) /= n) &
        error stop "[Error][solve_linear_system]    b must have size n"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        x = b

        ! DGESV overwrites A and b, so solve using local copies.
        call DGESV(n, 1, Acopy, n, ipiv, x, n, info)

        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    DGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    DGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_real64

    ! Solve a general complex system Ax=b using LAPACK routine ZGESV.
    function solve_linear_system_complex64(A, b) result(x)
        implicit none

        complex(real64), intent(in) :: A(:,:), b(:)
        complex(real64) :: x(size(b))

        complex(real64), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, info

        n = size(A, 1)

        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"

        if (size(b) /= n) &
        error stop "[Error][solve_linear_system]    b must have size n"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        x = b

        ! ZGESV overwrites A and b, so solve using local copies.
        call ZGESV(n, 1, Acopy, n, ipiv, x, n, info)

        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    ZGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    ZGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_complex64

    ! Solve A X=B with multiple real32 right-hand sides using SGESV.
    function solve_linear_system_multi_rhs_real32(A, B) result(X)
        implicit none

        real(real32), intent(in) :: A(:,:), B(:,:)
        real(real32) :: X(size(B,1), size(B,2))
        real(real32), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, nrhs, info

        n = size(A,1)
        nrhs = size(B,2)
        if (n < 1 .or. size(A,2) /= n) &
            error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"
        if (size(B,1) /= n .or. nrhs < 1) &
            error stop "[Error][solve_linear_system]    B must have shape (n,k), with k >= 1"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        X = B
        call SGESV(n, nrhs, Acopy, n, ipiv, X, n, info)
        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    SGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    SGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_multi_rhs_real32

    ! Solve A X=B with multiple complex32 right-hand sides using CGESV.
    function solve_linear_system_multi_rhs_complex32(A, B) result(X)
        implicit none

        complex(real32), intent(in) :: A(:,:), B(:,:)
        complex(real32) :: X(size(B,1), size(B,2))
        complex(real32), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, nrhs, info

        n = size(A,1)
        nrhs = size(B,2)
        if (n < 1 .or. size(A,2) /= n) &
            error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"
        if (size(B,1) /= n .or. nrhs < 1) &
            error stop "[Error][solve_linear_system]    B must have shape (n,k), with k >= 1"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        X = B
        call CGESV(n, nrhs, Acopy, n, ipiv, X, n, info)
        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    CGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    CGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_multi_rhs_complex32

    ! Solve A X=B with multiple real64 right-hand sides using DGESV.
    function solve_linear_system_multi_rhs_real64(A, B) result(X)
        implicit none

        real(real64), intent(in) :: A(:,:), B(:,:)
        real(real64) :: X(size(B,1), size(B,2))
        real(real64), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, nrhs, info

        n = size(A,1)
        nrhs = size(B,2)
        if (n < 1 .or. size(A,2) /= n) &
            error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"
        if (size(B,1) /= n .or. nrhs < 1) &
            error stop "[Error][solve_linear_system]    B must have shape (n,k), with k >= 1"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        X = B
        call DGESV(n, nrhs, Acopy, n, ipiv, X, n, info)
        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    DGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    DGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_multi_rhs_real64

    ! Solve A X=B with multiple complex64 right-hand sides using ZGESV.
    function solve_linear_system_multi_rhs_complex64(A, B) result(X)
        implicit none

        complex(real64), intent(in) :: A(:,:), B(:,:)
        complex(real64) :: X(size(B,1), size(B,2))
        complex(real64), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, nrhs, info

        n = size(A,1)
        nrhs = size(B,2)
        if (n < 1 .or. size(A,2) /= n) &
            error stop "[Error][solve_linear_system]    A must be a non-empty square matrix"
        if (size(B,1) /= n .or. nrhs < 1) &
            error stop "[Error][solve_linear_system]    B must have shape (n,k), with k >= 1"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        X = B
        call ZGESV(n, nrhs, Acopy, n, ipiv, X, n, info)
        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][solve_linear_system]    ZGESV: illegal argument ', -info
            else
                write(*,'(a,i0,a,i0,a)') '[Error][solve_linear_system]    ZGESV: U(', info, ',', info, ') is zero'
            endif
            error stop
        endif
    end function solve_linear_system_multi_rhs_complex64

    ! Calculate determinant of 2x2 matrix
    pure function det_2x2_real32(A) result(det)
        implicit none

        real(real32), intent(in) :: A(2,2)
        real(real32) :: det

        det = A(1,1) * A(2,2) - A(1,2) * A(2,1)
    end function

    pure function det_2x2_complex32(A) result(det)
        implicit none

        complex(real32), intent(in) :: A(2,2)
        complex(real32) :: det

        det = A(1,1) * A(2,2) - A(1,2) * A(2,1)
    end function

    pure function det_2x2_real64(A) result(det)
        implicit none

        real(real64), intent(in) :: A(2,2)
        real(real64) :: det

        det = A(1,1) * A(2,2) - A(1,2) * A(2,1)
    end function

    pure function det_2x2_complex64(A) result(det)
        implicit none

        complex(real64), intent(in) :: A(2,2)
        complex(real64) :: det

        det = A(1,1) * A(2,2) - A(1,2) * A(2,1)
    end function

    ! Calculate a real32 determinant using LAPACK routine SGETRF.
    function determinant_real32(A) result(det)
        implicit none

        real(real32), intent(in) :: A(:,:)
        real(real32) :: det

        real(real32), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, i, info

        n = size(A, 1)
        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][determinant]    A must be a non-empty square matrix"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        call SGETRF(n, n, Acopy, n, ipiv, info)

        if (info < 0) then
            write(*,'(a,i0)') '[Error][determinant]    SGETRF: illegal argument ', -info
            error stop
        endif

        det = 1.0_real32
        do i = 1, n
            det = det * Acopy(i,i)
            if (ipiv(i) /= i) det = -det
        enddo
    end function determinant_real32

    ! Calculate a complex32 determinant using LAPACK routine CGETRF.
    function determinant_complex32(A) result(det)
        implicit none

        complex(real32), intent(in) :: A(:,:)
        complex(real32) :: det

        complex(real32), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, i, info

        n = size(A, 1)
        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][determinant]    A must be a non-empty square matrix"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        call CGETRF(n, n, Acopy, n, ipiv, info)

        if (info < 0) then
            write(*,'(a,i0)') '[Error][determinant]    CGETRF: illegal argument ', -info
            error stop
        endif

        det = cmplx(1.0_real32, 0.0_real32, kind=real32)
        do i = 1, n
            det = det * Acopy(i,i)
            if (ipiv(i) /= i) det = -det
        enddo
    end function determinant_complex32

    ! Calculate a real64 determinant using LAPACK routine DGETRF.
    function determinant_real64(A) result(det)
        implicit none

        real(real64), intent(in) :: A(:,:)
        real(real64) :: det

        real(real64), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, i, info

        n = size(A, 1)
        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][determinant]    A must be a non-empty square matrix"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        call DGETRF(n, n, Acopy, n, ipiv, info)

        if (info < 0) then
            write(*,'(a,i0)') '[Error][determinant]    DGETRF: illegal argument ', -info
            error stop
        endif

        det = 1.0_real64
        do i = 1, n
            det = det * Acopy(i,i)
            if (ipiv(i) /= i) det = -det
        enddo
    end function determinant_real64

    ! Calculate a complex64 determinant using LAPACK routine ZGETRF.
    function determinant_complex64(A) result(det)
        implicit none

        complex(real64), intent(in) :: A(:,:)
        complex(real64) :: det

        complex(real64), allocatable :: Acopy(:,:)
        integer, allocatable :: ipiv(:)
        integer :: n, i, info

        n = size(A, 1)
        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][determinant]    A must be a non-empty square matrix"

        allocate(Acopy(n,n), ipiv(n))
        Acopy = A
        call ZGETRF(n, n, Acopy, n, ipiv, info)

        if (info < 0) then
            write(*,'(a,i0)') '[Error][determinant]    ZGETRF: illegal argument ', -info
            error stop
        endif

        det = cmplx(1.0_real64, 0.0_real64, kind=real64)
        do i = 1, n
            det = det * Acopy(i,i)
            if (ipiv(i) /= i) det = -det
        enddo
    end function determinant_complex64

    ! Return a list of evenly spaced real numbers in the interval [start, stop]
    pure function linspace(start, stop, num)
        implicit none

        real(8), intent(in) :: start, stop
        integer, intent(in) :: num

        real(8) :: linspace(num)

        real(8) :: step
        integer :: i

        step = (stop - start) / real(num - 1, kind=8)
        do i = 1, num
            linspace(i) = start + real(i - 1, kind=8) * step
        enddo
    end function

    ! Solve real symmetric eigenvalue problem using LAPACK routine DSYEV.
    ! All eigenpairs are returned in ascending order of eigenvalue.
    ! The columns of eigenvectors contain the corresponding eigenvectors.
    subroutine eigenpairs_real_symmetric(A, eigenvalues, eigenvectors)
        implicit none

        real(8), intent(in)  :: A(:,:)
        real(8), intent(out) :: eigenvalues(:), eigenvectors(:,:)

        real(8), allocatable :: Acopy(:,:), work(:)
        integer :: lwork, info, n

        ! Get size of matrix
        n = size(A, 1)

        ! Check dimensions
        if (n < 1 .or. size(A, 2) /= n) &
        error stop "[Error][eigenpairs_real_symmetric]    A must be a non-empty square matrix"

        if (size(eigenvalues) /= n) &
        error stop "[Error][eigenpairs_real_symmetric]    eigenvalues must have shape (n)"

        if (size(eigenvectors, 1) /= n .or. size(eigenvectors, 2) /= n) &
        error stop "[Error][eigenpairs_real_symmetric]    eigenvectors must have shape (n,n)"

        ! Copy matrix, since DSYEV overwrites it
        allocate(Acopy(n,n))
        Acopy = A

        ! Workspace query
        allocate(work(1))
        lwork = -1

        call DSYEV('V', 'U', n, Acopy, n, eigenvalues, work, lwork, info)

        if (info /= 0) &
        error stop "[Error][eigenpairs_real_symmetric]    DSYEV workspace query failed"

        ! Allocate optimal workspace
        lwork = max(1, 3*n-1, int(work(1)))
        deallocate(work)
        allocate(work(lwork))

        ! Restore matrix before solving
        Acopy = A

        ! Solve symmetric eigenvalue problem
        call DSYEV('V', 'U', n, Acopy, n, eigenvalues, work, lwork, info)

        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') &
                    '[Error][eigenpairs_real_symmetric]    DSYEV: illegal argument ', -info
            else
                write(*,'(a,i0)') &
                    '[Error][eigenpairs_real_symmetric]    DSYEV failed to converge, INFO = ', info
            endif
            error stop
        endif

        ! DSYEV returns eigenvectors as columns of Acopy
        eigenvectors = Acopy

    end subroutine eigenpairs_real_symmetric


    ! Solve real symmetric generalised eigenvalue problem using LAPACK routine DSYGVX. Eigenpairs are returned in ascending order (so eigenvalues(k) refers to the largest eigenvalue)
    subroutine generalised_eigenpairs_real_symmetric(A, B, eigenvalues, eigenvectors)
        implicit none

        real(8), intent(in) :: A(:,:), B(:,:)
        real(8), intent(out) :: eigenvalues(:), eigenvectors(:,:)

        real(8), allocatable :: Acopy(:,:), Bcopy(:,:), work(:)
        integer, allocatable :: iwork(:), ifail(:)
        integer :: lwork, info, n, m, il, iu, k
        real(8) :: abstol

        ! Get size of matrices
        n = size(A, 1)

        ! Get requested number of eigenpairs
        k = size(eigenvalues)

        ! Check dimensions
        if (size(A, 2) /= n .or. size(B, 1) /= n .or. size(B, 2) /= n) &
        error stop "[Error][generalised_eigenpairs]    A and B must be square and of equal size"

        if (k < 1 .or. k > n) &
        error stop "[Error][generalised_eigenpairs]    k must be between 1 and n"

        if (size(eigenvectors, 1) /= n .or. size(eigenvectors, 2) /= k) &
        error stop "[Error][generalised_eigenpairs]    eigenvectors must have shape (n,k)"

        ! Allocate arrays
        allocate(Acopy(n,n), Bcopy(n,n))
        allocate(iwork(5*n), ifail(n))

        ! Copy matrices, since DSYGVX overwrites them
        Acopy = A
        Bcopy = B

        ! Select largest k eigenvalues
        il = n - k + 1
        iu = n

        ! Default absolute tolerance
        abstol = 0.0d0

        ! Workspace query
        allocate(work(1))
        lwork = -1

        call DSYGVX(1, 'V', 'I', 'U', n, Acopy, n, Bcopy, n, &
                    0.0d0, 0.0d0, il, iu, abstol, m, &
                    eigenvalues, eigenvectors, n, &
                    work, lwork, iwork, ifail, info)

        if (info /= 0) &
        error stop "[Error][generalised_eigenpairs]    DSYGVX workspace query failed"

        ! Allocate optimal workspace
        lwork = max(8*n, int(work(1)))
        deallocate(work)
        allocate(work(lwork))

        ! Solve generalized eigenvalue problem
        call DSYGVX(1, 'V', 'I', 'U', n, Acopy, n, Bcopy, n, &
                    0.0d0, 0.0d0, il, iu, abstol, m, &
                    eigenvalues, eigenvectors, n, &
                    work, lwork, iwork, ifail, info)

        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][generalised_eigenpairs]    DSYGVX: illegal argument ', -info
            else
                write(*,'(a,i0)') '[Error][generalised_eigenpairs]    DSYGVX failed, INFO = ', info
            endif
            error stop
        endif

        if (m /= k) &
        error stop "[Error][generalised_eigenpairs]    DSYGVX returned an unexpected number of eigenpairs"
    end subroutine

    subroutine generalised_eigenpairs_complex_Hermitian(A, B, eigenvalues, eigenvectors)
        implicit none

        complex(8), intent(in) :: A(:,:), B(:,:)
        real(8), intent(out) :: eigenvalues(:)
        complex(8), intent(out) :: eigenvectors(:,:)

        complex(8), allocatable :: Acopy(:,:), Bcopy(:,:), work(:)
        real(8), allocatable :: rwork(:)
        integer, allocatable :: iwork(:), ifail(:)

        integer :: lwork, info, n, m, il, iu, k
        real(8) :: abstol

        ! Get size of matrices
        n = size(A, 1)

        ! Get requested number of eigenpairs
        k = size(eigenvalues)

        ! Check dimensions
        if (size(A, 2) /= n .or. size(B, 1) /= n .or. size(B, 2) /= n) &
        error stop "[Error][generalised_eigenpairs]    A and B must be square and of equal size"

        if (k < 1 .or. k > n) &
        error stop "[Error][generalised_eigenpairs]    k must be between 1 and n"

        if (size(eigenvectors, 1) /= n .or. size(eigenvectors, 2) /= k) &
        error stop "[Error][generalised_eigenpairs]    eigenvectors must have shape (n,k)"

        ! Allocate arrays
        allocate(Acopy(n,n), Bcopy(n,n))
        allocate(rwork(7*n), iwork(5*n), ifail(n))

        ! Copy matrices, since ZHEGVX overwrites them
        Acopy = A
        Bcopy = B

        ! Select largest k eigenvalues
        il = n - k + 1
        iu = n

        ! Default absolute tolerance
        abstol = 0.0d0

        ! Workspace query
        allocate(work(1))
        lwork = -1

        call ZHEGVX(1, 'V', 'I', 'U', n, Acopy, n, Bcopy, n, &
                    0.0d0, 0.0d0, il, iu, abstol, m, &
                    eigenvalues, eigenvectors, n, &
                    work, lwork, rwork, iwork, ifail, info)

        if (info /= 0) &
        error stop "ZHEGVX workspace query failed"

        ! Allocate optimal workspace
        lwork = max(2*n, int(real(work(1))))
        deallocate(work)
        allocate(work(lwork))

        ! Solve generalized eigenvalue problem
        call ZHEGVX(1, 'V', 'I', 'U', n, Acopy, n, Bcopy, n, &
                    0.0d0, 0.0d0, il, iu, abstol, m, &
                    eigenvalues, eigenvectors, n, &
                    work, lwork, rwork, iwork, ifail, info)

        if (info /= 0) then
            if (info < 0) then
                write(*,'(a,i0)') '[Error][generalised_eigenpairs]    ZHEGVX: illegal argument ', -info
            else if (info <= n) then
                write(*,'(a,i0)') &
                '[Error][generalised_eigenpairs]    ZHEGVX: eigenvectors failed to converge, INFO = ', info
            else
                write(*,'(a,i0)') &
                '[Error][generalised_eigenpairs]    ZHEGVX: B is not positive definite, INFO = ', info
            endif
            error stop
        endif

        if (m /= k) &
        error stop "[Error][generalised_eigenpairs]    ZHEGVX returned an unexpected number of eigenpairs"
    end subroutine

    ! Check if two integer-valued vectors are Linearly Independent over the integers
    ! if v_1 = q * v_2 for some rational q, then the vectors are lineraly dependent
    function check_integer_LI(v_1, v_2)
        implicit none
        integer(int32), intent(in) :: v_1(:), v_2(:)
        logical :: check_integer_LI

        integer(int32) :: vector_size, i

        ! Check vectors are same size
        if (size(v_1) /= size(v_2)) then
            check_integer_LI = .true.
            write(*, '(a, 4x, a)') "[Warning][check_integer_LI]", &
            "Input vectors different lengths, so trivially independent"
            return
        endif

        ! Check neither vector is entirely zero
        if (all(v_1 == 0) .or. all(v_2 == 0)) then
            check_integer_LI = .false.
            write(*, '(a, 4x, a)') "[Warning][check_integer_LI]", &
            "One of input vectors is 0, so vectors are trivially dependent"
            return
        endif

        ! Check if linear dependence is trivial
        if (all(v_1 == v_2)) then
            check_integer_LI = .false.
            return
        endif

        ! Get size of vectors
        vector_size = size(v_1)

        ! Iterate through vector elements
        do i = 1, vector_size
            ! We will check v_1 = q * v_2 by checking if v_2(i) * v_1 = v_1(i) * v_2 for some i
            ! This check trivially passes if both v_1(i) and v_2(i) = 0, so filter out this case
            if (.not. (v_1(i) == 0 .and. v_2(i) == 0)) then
                ! Check condition
                if (all(v_2(i) * v_1 == v_1(i) * v_2)) then
                    check_integer_LI = .false.
                    return
                endif
            endif

            ! Check if we have reached the end of the vector. If we have, we have not found a common factor and hence v_1 /= q * v_2.
            if (i == vector_size) then
                check_integer_LI = .true.
                return
            endif
        enddo
    end function

    ! Helper function for check_integer_LI
    ! Check linear-independence of two integer-valued vectors only one-way, by only checking the case v_1 = q * v_2 for some rational number q
    function check_integer_LI_one_way(v_1, v_2)
        implicit none
        integer(int32), intent(in) :: v_1(:), v_2(:)
        logical :: check_integer_LI_one_way

        integer(int32) :: vector_size, n, i

        ! Get size of vectors
        vector_size = size(v_1)

        ! Check vectors are same size
        if (size(v_2) /= vector_size) then
            check_integer_LI_one_way = .true.
            write(*, '(a, 4x, a)') "[Warning][check_integer_LI_one_way]", &
            "Input vectors different lengths, so trivially independent"
            return
        endif

        ! Check neither vector is entirely zero
        if (all(v_1 == 0) .or. all(v_2 == 0)) then
            check_integer_LI_one_way = .false.
            write(*, '(a, 4x, a)') "[Warning][check_integer_LI_one_way]", &
            "One of input vectors is 0, so vectors are trivially dependent"
            return
        endif

        ! Check for v_1 = n * v_2 by computing the ratio v_1/v_2 for each non-zero element of v_2, and comparing all values
        ! Iterate through v_2 to find the next non-zero element
        do i = 1, vector_size
            if (v_2(i) /= 0) then
                ! Check if the ratio v_1(i) / v_2(i) is an integer
                if (modulo(v_1(i), v_2(i)) == 0) then
                    ! Define trial factor n = v_1(i) / v_2(i)
                    n = v_1(i) / v_2(i)

                    ! Check if n satisfies v_1 = n * v_2 for the whole vectors
                    if (all(v_1 == n * v_2)) then
                        ! We have found a common factor, and so v_1 is not independent of v_2
                        check_integer_LI_one_way = .false.
                        return
                    endif
                endif
            endif

            ! Check if we have reached the end of the vector. If we have, we have not found a common factor and hence v_1 /= n * v_2 for any integer n.
            if (i == vector_size) then
                check_integer_LI_one_way = .true.
                return
            endif
        enddo
    end function
end module
