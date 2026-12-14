!> The v3 `crc32c` codec: appends the CRC-32C (Castagnoli) of the data,
!> 4 bytes little-endian, and checks it when decoding.
module zarr_codec_crc32c
    use zarr_kinds
    use zarr_meta, only: zarr_codec_spec
    use zarr_codec_base
    implicit none
    private

    public :: zarr_crc32c_update

    !> The codec. It has no configuration.
    type, extends(zarr_codec), public :: zarr_crc32c_codec
    contains
        procedure :: configure => crc32c_configure
        procedure :: encode => crc32c_encode
        procedure :: decode => crc32c_decode
        procedure :: to_spec => crc32c_to_spec
    end type zarr_crc32c_codec

    ! The table of the reflected polynomial 0x82F63B78, built at compile time:
    ! entry i is i shifted through 8 rounds of the bitwise CRC.
    integer :: k_
    integer(int64), parameter :: POLY = int(z'82F63B78', int64)
    integer(int64), parameter :: T0(0:255) = [(int(k_, int64), k_ = 0, 255)]
    integer(int64), parameter :: T1(0:255) = merge(ieor(shiftr(T0, 1), POLY), shiftr(T0, 1), btest(T0, 0))
    integer(int64), parameter :: T2(0:255) = merge(ieor(shiftr(T1, 1), POLY), shiftr(T1, 1), btest(T1, 0))
    integer(int64), parameter :: T3(0:255) = merge(ieor(shiftr(T2, 1), POLY), shiftr(T2, 1), btest(T2, 0))
    integer(int64), parameter :: T4(0:255) = merge(ieor(shiftr(T3, 1), POLY), shiftr(T3, 1), btest(T3, 0))
    integer(int64), parameter :: T5(0:255) = merge(ieor(shiftr(T4, 1), POLY), shiftr(T4, 1), btest(T4, 0))
    integer(int64), parameter :: T6(0:255) = merge(ieor(shiftr(T5, 1), POLY), shiftr(T5, 1), btest(T5, 0))
    integer(int64), parameter :: T7(0:255) = merge(ieor(shiftr(T6, 1), POLY), shiftr(T6, 1), btest(T6, 0))
    integer(int64), parameter :: TABLE(0:255) = merge(ieor(shiftr(T7, 1), POLY), shiftr(T7, 1), btest(T7, 0))

contains

    !> CRC-32C of `data`, continuing from `crc` (0 to start).
    pure function zarr_crc32c_update(crc, data) result(c)
        integer(int64), intent(in) :: crc  !! CRC of the data before (0 for none)
        integer(int8), intent(in) :: data(:)  !! the data
        integer(int64) :: c
        integer :: i
        c = ieor(crc, int(z'FFFFFFFF', int64))
        do i = 1, size(data)
            c = ieor(TABLE(iand(ieor(c, int(data(i), int64)), 255_int64)), shiftr(c, 8))
        end do
        c = ieor(c, int(z'FFFFFFFF', int64))
    end function zarr_crc32c_update

    !> No configuration to read.
    subroutine crc32c_configure(self, cfg, repr, zarr_format, stat, errmsg)
        class(zarr_crc32c_codec), intent(inout) :: self  !! the codec
        type(zarr_codec_config), intent(inout) :: cfg  !! its configuration
        type(zarr_chunk_repr), intent(inout) :: repr  !! the chunk going in; on return, coming out
        integer, intent(in) :: zarr_format  !! format of the metadata it comes from (2 or 3)
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(cfg, repr)
        self%kind = ZARR_CODEC_BYTES_BYTES
        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only exists in Zarr v3')
            return
        end if
        stat = ZARR_OK
    end subroutine crc32c_configure

    !> Append the checksum.
    subroutine crc32c_encode(self, input, output, stat, errmsg)
        class(zarr_crc32c_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        call zarr_ignore(self, present(errmsg))
        output = [input, zarr_put_le(zarr_crc32c_update(0_int64, input), 4)]
        stat = ZARR_OK
    end subroutine crc32c_encode

    !> Check and remove the checksum.
    subroutine crc32c_decode(self, input, output, stat, errmsg)
        class(zarr_crc32c_codec), intent(in) :: self  !! the codec
        integer(int8), intent(in) :: input(:)  !! the data going in
        integer(int8), allocatable, intent(out) :: output(:)  !! the data coming out
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        integer :: n
        n = size(input)
        if (n < 4) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CORRUPT, 'data shorter than its checksum')
            return
        end if
        if (zarr_crc32c_update(0_int64, input(1:n - 4)) /= zarr_get_le(input, n - 3, 4)) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_CHECKSUM, 'CRC-32C mismatch')
            return
        end if
        output = input(1:n - 4)
        stat = ZARR_OK
    end subroutine crc32c_decode

    !> `{"name": "crc32c"}`.
    subroutine crc32c_to_spec(self, zarr_format, spec, stat, errmsg)
        class(zarr_crc32c_codec), intent(in) :: self  !! the codec
        integer, intent(in) :: zarr_format  !! 2 (numcodecs `id` and members) or 3 (`name`, `configuration`)
        type(zarr_codec_spec), intent(out) :: spec  !! the entry
        integer, intent(out) :: stat  !! `ZARR_OK`, or the error code
        character(len=:), allocatable, intent(inout), optional :: errmsg  !! error message, set on failure
        if (zarr_format /= 3) then
            call zarr_codec_fail(self%name, stat, errmsg, ZARR_ERR_UNSUPPORTED, 'only exists in Zarr v3')
            return
        end if
        spec%name = 'crc32c'
        stat = ZARR_OK
    end subroutine crc32c_to_spec

end module zarr_codec_crc32c
