!> Box copies, axis permutations and repeated elements (zarr_layout),
!> checked against element-by-element reference implementations.
program test_layout
    use zarr
    use zarr_layout
    use zarr_assert
    implicit none

    call test_copy_box()
    call test_permute()
    call test_repeat()
    call assert_summary()

contains

    !> C-order linear index of `idx` in an array of shape `shape` (0-based).
    pure integer(int64) function linear(idx, shape)
        integer(int64), intent(in) :: idx(:)  !! multi-index, 0-based
        integer(int64), intent(in) :: shape(:)  !! array shape
        integer :: d
        linear = 0
        do d = 1, size(shape)
            linear = linear * shape(d) + idx(d)
        end do
    end function linear

    !> Multi-index (0-based) of C-order linear index `k` in shape `shape`.
    pure function unlinear(k, shape) result(idx)
        integer(int64), intent(in) :: k  !! linear index, 0-based
        integer(int64), intent(in) :: shape(:)  !! array shape
        integer(int64) :: idx(size(shape))
        integer(int64) :: r
        integer :: d
        r = k
        do d = size(shape), 1, -1
            idx(d) = mod(r, shape(d))
            r = r / shape(d)
        end do
    end function unlinear

    !> Buffer of `n` elements of `isz` bytes, each element's bytes distinct.
    function pattern(n, isz, seed) result(b)
        integer(int64), intent(in) :: n  !! number of elements
        integer, intent(in) :: isz  !! element size
        integer, intent(in) :: seed  !! varies the contents
        integer(int8), allocatable :: b(:)
        integer(int64) :: i
        allocate(b(n * isz))
        do i = 1, n * isz
            b(i) = int(mod(i * 7 + seed, 251_int64) - 125, int8)
        end do
    end function pattern

    !> Random boxes in random shapes of ranks 0 to 4, against a reference.
    subroutine test_copy_box()
        integer(int64), allocatable :: sshape(:), dshape(:), sstart(:), dstart(:), count(:), idx(:)
        integer(int8), allocatable :: src(:), dst(:), want(:)
        integer(int64) :: k, s, d
        integer :: trial, r, isz, dim, failures
        real :: u

        call random_seed_fixed()
        failures = 0
        do trial = 1, 400
            call random_number(u)
            r = int(u * 5)
            isz = 2**mod(trial, 5)
            allocate(sshape(r), dshape(r), sstart(r), dstart(r), count(r))
            do dim = 1, r
                count(dim) = rand_int(0, 4)
                if (trial < 300) count(dim) = max(count(dim), 1_int64)
                sstart(dim) = rand_int(0, 3)
                dstart(dim) = rand_int(0, 3)
                sshape(dim) = sstart(dim) + count(dim) + rand_int(0, 2)
                dshape(dim) = dstart(dim) + count(dim) + rand_int(0, 2)
                ! sometimes the box spans whole rows, so dimensions fold
                if (mod(trial, 3) == 0 .and. dim == r) then
                    sstart(dim) = 0
                    dstart(dim) = 0
                    sshape(dim) = count(dim)
                    dshape(dim) = count(dim)
                end if
            end do
            src = pattern(product(sshape), isz, trial)
            dst = pattern(product(dshape), isz, -trial)
            want = dst
            allocate(idx(r))
            do k = 0, product(count) - 1
                idx = unlinear(k, count)
                s = linear(sstart + idx, sshape) * isz
                d = linear(dstart + idx, dshape) * isz
                want(d + 1:d + isz) = src(s + 1:s + isz)
            end do
            call zarr_copy_box(src, sshape, sstart, dst, dshape, dstart, count, isz)
            if (any(dst /= want)) failures = failures + 1
            deallocate(sshape, dshape, sstart, dstart, count, idx)
        end do
        call assert_equal(failures, 0, 'copy_box: 400 random boxes match the reference')
    end subroutine test_copy_box

    !> Every permutation of ranks 0 to 4, against a reference.
    subroutine test_permute()
        integer(int64), allocatable :: shape(:), idx(:), didx(:)
        integer(int8), allocatable :: src(:), dst(:), want(:)
        integer, allocatable :: perm(:)
        integer(int64) :: k, s, d
        integer :: r, isz, failures, np

        failures = 0
        np = 0
        do r = 0, 4
            shape = [(int(r + 2 - mod(k, 3_int64), int64), k = 1, r)]
            do isz = 1, 8, 7
                perm = [(int(k), k = 1, r)]
                do
                    src = pattern(product(shape), isz, r + isz)
                    allocate(dst(size(src)), want(size(src)))
                    do k = 0, product(shape) - 1
                        idx = unlinear(k, shape)
                        didx = idx(perm)
                        s = k * isz
                        d = linear(didx, shape(perm)) * isz
                        want(d + 1:d + isz) = src(s + 1:s + isz)
                    end do
                    call zarr_permute(src, shape, perm, isz, dst)
                    if (any(dst /= want)) failures = failures + 1
                    np = np + 1
                    deallocate(dst, want)
                    if (.not. next_permutation(perm)) exit
                end do
            end do
        end do
        call assert_equal(failures, 0, 'permute: every permutation of ranks 0 to 4 matches the reference')
        call check(np == 2 * (1 + 1 + 2 + 6 + 24), 'permute: all permutations visited')

        ! Fortran order to C order: the transpose of a 2x3 matrix
        src = [1_int8, 2_int8, 3_int8, 4_int8, 5_int8, 6_int8]   ! shape (2, 3), C order
        allocate(dst(6))
        call zarr_permute(src, [2_int64, 3_int64], [2, 1], 1, dst)
        call assert_equal(dst, [1_int8, 4_int8, 2_int8, 5_int8, 3_int8, 6_int8], 'permute: 2x3 transpose')
    end subroutine test_permute

    !> zarr_repeat for several element sizes and counts.
    subroutine test_repeat()
        integer(int8), allocatable :: b(:)
        integer(int64) :: n, i
        logical :: ok
        ok = .true.
        do n = 0, 37
            b = zarr_repeat([1_int8, 2_int8, 3_int8], n)
            ok = ok .and. size(b, kind=int64) == 3 * n
            do i = 0, n - 1
                ok = ok .and. all(b(3 * i + 1:3 * i + 3) == [1_int8, 2_int8, 3_int8])
            end do
        end do
        call check(ok, 'repeat: 0 to 37 copies of 3 bytes')
        b = zarr_repeat([0_int8, 0_int8], 5_int64)
        call check(size(b) == 10 .and. all(b == 0), 'repeat: zeros')
        b = zarr_repeat([integer(int8) ::], 5_int64)
        call assert_equal(size(b), 0, 'repeat: empty element')
    end subroutine test_repeat

    !> Next permutation in lexicographic order; false after the last.
    logical function next_permutation(p) result(more)
        integer, intent(inout) :: p(:)  !! the permutation, advanced in place
        integer :: i, j, t
        more = .false.
        do i = size(p) - 1, 1, -1
            if (p(i) < p(i + 1)) then
                more = .true.
                exit
            end if
        end do
        if (.not. more) return
        do j = size(p), i + 1, -1
            if (p(j) > p(i)) exit
        end do
        t = p(i)
        p(i) = p(j)
        p(j) = t
        p(i + 1:) = p(size(p):i + 1:-1)
    end function next_permutation

    !> A random integer in [lo, hi].
    integer(int64) function rand_int(lo, hi)
        integer, intent(in) :: lo  !! smallest value
        integer, intent(in) :: hi  !! largest value
        real :: u
        call random_number(u)
        rand_int = lo + min(int(u * (hi - lo + 1), int64), int(hi - lo, int64))
    end function rand_int

    !> Seed the generator the same way on every run.
    subroutine random_seed_fixed()
        integer :: n
        integer, allocatable :: seed(:)
        call random_seed(size=n)
        allocate(seed(n))
        seed = [(1234 + 17 * n, n = 1, size(seed))]
        call random_seed(put=seed)
    end subroutine random_seed_fixed

end program test_layout
