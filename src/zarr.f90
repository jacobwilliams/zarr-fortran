!> Zarr for modern Fortran: umbrella module.
!>
!> Programs need only `use zarr`. So far it provides the building blocks:
!> status codes, data types, array and group metadata (v2 and v3), and chunk
!> grid geometry. See PLAN.md in the repository for what comes next.
module zarr
    use zarr_kinds
    use zarr_data_types
    use zarr_meta
    use zarr_chunk_grid
    implicit none
    public

    !> Version of this library.
    character(len=*), parameter :: ZARR_FORTRAN_VERSION = '0.1.0'

end module zarr
