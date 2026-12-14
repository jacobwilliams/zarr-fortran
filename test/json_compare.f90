!> Structural comparison of JSON documents for the tests: object member order
!> is ignored, everything else (types, values, array order) must match.
!> Reals are compared bit for bit, so -0.0 differs from 0.0.
module json_compare
    use, intrinsic :: iso_fortran_env, only: int64
    use json_module, only: json_core, json_value, json_IK, json_RK, json_LK, json_CK, &
        json_null, json_object, json_array, json_logical, json_integer, json_real, json_string
    implicit none
    private

    public :: json_text_equal

contains

    !> True if the two texts parse to equal JSON values; `why` says where they differ.
    function json_text_equal(a, b, why) result(same)
        character(len=*), intent(in) :: a  !! first JSON text
        character(len=*), intent(in) :: b  !! second JSON text
        character(len=:), allocatable, intent(out) :: why  !! where they differ (empty if equal)
        logical :: same
        type(json_core) :: json
        type(json_value), pointer :: pa, pb
        call json%initialize(strict_integer_type_checking=.false.)
        call json%deserialize(pa, a)
        call json%deserialize(pb, b)
        why = ''
        if (json%failed()) then
            same = .false.
            why = 'invalid JSON'
            call json%clear_exceptions()
        else
            same = equal(json, pa, pb, '$', why)
        end if
        call json%destroy(pa)
        call json%destroy(pb)
    end function json_text_equal

    !> Compare two JSON values recursively; on a difference, say where in `why`.
    recursive function equal(json, a, b, path, why) result(same)
        type(json_core), intent(inout) :: json  !! JSON parser
        type(json_value), pointer :: a  !! first value
        type(json_value), pointer :: b  !! second value
        character(len=*), intent(in) :: path  !! where in the document the values are, for `why`
        character(len=:), allocatable, intent(inout) :: why  !! where they differ, set on the first difference
        logical :: same
        integer(json_IK) :: ta, tb, na, nb, i
        type(json_value), pointer :: ca, cb
        character(kind=json_CK, len=:), allocatable :: sa, sb, name
        integer(json_IK) :: ia, ib
        real(json_RK) :: ra, rb
        logical(json_LK) :: la, lb, found

        call json%info(a, var_type=ta, n_children=na)
        call json%info(b, var_type=tb, n_children=nb)
        same = .false.
        if (ta /= tb) then
            why = path // ': different types'
            return
        end if
        select case (ta)
        case (json_null)
            same = .true.
        case (json_logical)
            call json%get(a, la); call json%get(b, lb)
            same = la .eqv. lb
        case (json_integer)
            call json%get(a, ia); call json%get(b, ib)
            same = ia == ib
        case (json_real)
            call json%get(a, ra); call json%get(b, rb)
            same = transfer(ra, 0_int64) == transfer(rb, 0_int64)
        case (json_string)
            call json%get(a, sa); call json%get(b, sb)
            same = sa == sb .and. len(sa) == len(sb)
        case (json_array)
            if (na /= nb) then
                why = path // ': arrays of different lengths'
                return
            end if
            do i = 1, na
                call json%get_child(a, i, ca)
                call json%get_child(b, i, cb)
                if (.not. equal(json, ca, cb, path // '[' // itoa(int(i)) // ']', why)) return
            end do
            same = .true.
        case (json_object)
            if (na /= nb) then
                why = path // ': objects with different numbers of members'
                return
            end if
            do i = 1, na
                call json%get_child(a, i, ca)
                call json%info(ca, name=name)
                call json%get_child(b, name, cb, found)
                if (.not. found) then
                    why = path // ': member "' // name // '" missing'
                    return
                end if
                if (.not. equal(json, ca, cb, path // '.' // name, why)) return
            end do
            same = .true.
        end select
        if (.not. same .and. len(why) == 0) why = path // ': different values'
    end function equal

    !> Decimal digits of an integer.
    pure function itoa(i) result(s)
        integer, intent(in) :: i  !! the integer
        character(len=:), allocatable :: s
        character(len=12) :: buf
        write(buf, '(i0)') i
        s = trim(buf)
    end function itoa

end module json_compare
