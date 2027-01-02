// Keep versioned link-info structs, predefined types and property macros in C.
#include <hdf5.h>
#include <stdint.h>
#include <string.h>

_Static_assert(sizeof(hid_t) == 8 && sizeof(hsize_t) == 8, "unsupported HDF5 ABI");
_Static_assert(sizeof(double) == 8 && sizeof(float) == 4, "unsupported floating point ABI");

// Rust passes the HDF5 type names as literal strings, not runtime file data.
#define NUMBER(tag, disk, mem) \
    if (strcmp(type, #tag) == 0) { *file = H5T_##disk; *native = H5T_NATIVE_##mem; return 0; }
static int number(const char *type, hid_t *file, hid_t *native) {
    NUMBER(u8, STD_U8LE, UINT8)
    NUMBER(u16, STD_U16LE, UINT16)
    NUMBER(u32, STD_U32LE, UINT32)
    NUMBER(u64, STD_U64LE, UINT64)
    NUMBER(i8, STD_I8LE, INT8)
    NUMBER(i16, STD_I16LE, INT16)
    NUMBER(i32, STD_I32LE, INT32)
    NUMBER(i64, STD_I64LE, INT64)
    NUMBER(f32, IEEE_F32LE, FLOAT)
    NUMBER(f64, IEEE_F64LE, DOUBLE)
    return -1;
}

int64_t peroxide_h5_open(const char *path, int write) {
    hid_t id;
    H5E_BEGIN_TRY {
        id = write ? H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT)
                   : H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    } H5E_END_TRY;
    return id;
}

// Only a single root-level hard link. Never resolve external data or filters.
int64_t peroxide_h5_dataset(int64_t file, const char *name, const char *type,
                            int rank, uint64_t *dims, int write) {
    hid_t disk, mem, ds = -1, space = -1, actual = -1, props = -1;
    hsize_t size[2];
    H5L_info_t info;
    int ok = 0;
    if (rank < 1 || rank > 2 || number(type, &disk, &mem) < 0) return -1;
    if (write) {
        for (int i = 0; i < rank; ++i) size[i] = dims[i];
        space = H5Screate_simple(rank, size, NULL);
        if (space < 0) goto done;
        ds = H5Dcreate2(file, name, disk, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        ok = ds >= 0;
    } else {
        H5E_BEGIN_TRY {
            if (H5Lget_info(file, name, &info, H5P_DEFAULT) >= 0 && info.type == H5L_TYPE_HARD)
                ds = H5Dopen2(file, name, H5P_DEFAULT);
        } H5E_END_TRY;
        if (ds < 0) goto done;
        props = H5Dget_create_plist(ds);
        if (props < 0 || H5Pget_external_count(props) != 0 || H5Pget_nfilters(props) != 0)
            goto done;
        H5D_layout_t layout = H5Pget_layout(props);
        if (layout != H5D_CONTIGUOUS && layout != H5D_COMPACT) goto done;
        actual = H5Dget_type(ds);
        if (actual < 0 || H5Tequal(actual, disk) <= 0) goto done;
        space = H5Dget_space(ds);
        if (space < 0 || H5Sget_simple_extent_type(space) != H5S_SIMPLE ||
            H5Sget_simple_extent_ndims(space) != rank ||
            H5Sget_simple_extent_dims(space, size, NULL) != rank) goto done;
        for (int i = 0; i < rank; ++i) dims[i] = size[i];
        ok = 1;
    }
done:
    if (props >= 0 && H5Pclose(props) < 0) ok = 0;
    if (actual >= 0 && H5Tclose(actual) < 0) ok = 0;
    if (space >= 0 && H5Sclose(space) < 0) ok = 0;
    if (!ok && ds >= 0) H5Dclose(ds);
    return ok ? ds : -1;
}

// The memory space is sized from the Rust slice, never H5S_ALL on the memory side.
int peroxide_h5_transfer(int64_t ds, const char *type, uint64_t len, size_t width,
                         void *out, const void *in) {
    hid_t disk, mem;
    if (number(type, &disk, &mem) < 0 || H5Tget_size(mem) != width) return -1;
    if (!len) return 0;
    hsize_t n = len;
    hid_t space = H5Screate_simple(1, &n, NULL);
    if (space < 0) return -1;
    int rc = in ? H5Dwrite(ds, mem, space, H5S_ALL, H5P_DEFAULT, in)
                : H5Dread(ds, mem, space, H5S_ALL, H5P_DEFAULT, out);
    return H5Sclose(space) < 0 ? -1 : rc;
}
