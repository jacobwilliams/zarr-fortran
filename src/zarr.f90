!> Zarr for modern Fortran: umbrella module.
!>
!> Programs need only `use zarr`: groups (`zarr_group`) and arrays
!> (`zarr_array`, with typed `read` and `write`), opened or created with
!> `zarr_open_group`, `zarr_create_group`, `zarr_open_array` and
!> `zarr_create_array` at a path or in a store (`zarr_directory_store`,
!> `zarr_memory_store`, `zarr_zip_store`), the codecs to choose for new
!> arrays (`zarr_zstd`, `zarr_blosc`, `zarr_gzip`, ...; `shards=` for
!> sharding), `zarr_consolidate_metadata`, plus the building blocks below
!> them: status codes, data types, metadata (v2 and v3) and chunk grid
!> geometry.
module zarr
    use zarr_kinds
    use zarr_data_types
    use zarr_meta
    use zarr_chunk_grid
    use zarr_store_base
    use zarr_store_directory
    use zarr_store_memory
    use zarr_store_zip
    use zarr_codec_pipeline
    use zarr_nodes
    use zarr_array_typed
    implicit none
    public

    !> Version of this library.
    character(len=*), parameter :: ZARR_FORTRAN_VERSION = '0.2.0'

end module zarr
