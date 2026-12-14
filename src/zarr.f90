!> Zarr for modern Fortran: umbrella module.
!>
!> Programs need only `use zarr`. The library is in its earliest stage; see
!> PLAN.md in the repository for what comes next.
module zarr
    implicit none
    private

    !> Version of this library.
    character(len=*), parameter, public :: ZARR_FORTRAN_VERSION = '0.1.0'

end module zarr
