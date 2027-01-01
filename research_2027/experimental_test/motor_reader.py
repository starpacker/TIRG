"""Read the two Nord et al. BFM records from one pinned 7z archive, offline.

The approved input is SMADynamics/BFM_radial_fluct at commit
5810d9273746c55575e506b217d6bdbed682a672, file2000res.npy.7z.
This is a dataset-specific reader, not a general pickle sandbox.
"""
import ctypes as ct
from ctypes.util import find_library
import hashlib
import io
import math
import pickle
import pickletools
import stat

import numpy as np

try:  # NumPy 2 and 1 respectively. Pickles may use either module name.
    from numpy._core.multiarray import _reconstruct, scalar
except ImportError:
    from numpy.core.multiarray import _reconstruct, scalar

_ARCHIVE_BYTES = 86_518_504
_BLOB_ID = "b9217fc73efc62f15dc598c0221edc1ad8ffba9d"
_MAX_MEMBER = 512 * 1024**2
_MEMBER = b"file2000res.npy"


def _verified_bytes(path):
    with open(path, "rb") as src:
        raw = src.read(_ARCHIVE_BYTES + 1)
    if len(raw) != _ARCHIVE_BYTES:
        raise ValueError("wrong motor archive length")
    # Git's blob ID includes the type, length, and NUL terminator.
    h = hashlib.sha1(f"blob {len(raw)}\0".encode("ascii"), usedforsecurity=False)
    h.update(raw)
    if h.hexdigest() != _BLOB_ID:
        raise ValueError("motor archive does not match the pinned Git blob")
    return raw  # decode these exact bytes, never re-open the input path


def _unpack(raw):
    """Read exactly one regular file in memory. No archive paths reach disk."""
    soname = find_library("archive")
    if soname is None:
        raise RuntimeError("libarchive with 7z support is required")
    lib = ct.CDLL(soname)
    ptr, num, size = ct.c_void_p, ct.c_int, ct.c_size_t

    def bind(name, result, *args):
        f = getattr(lib, "archive_" + name)
        f.restype, f.argtypes = result, args
        return f

    new = bind("read_new", ptr)
    free = bind("read_free", num, ptr)
    enable = bind("read_support_format_7zip", num, ptr)
    start = bind("read_open_memory", num, ptr, ct.c_char_p, size)
    header = bind("read_next_header", num, ptr, ct.POINTER(ptr))
    get_name = bind("entry_pathname", ct.c_char_p, ptr)
    get_type = bind("entry_filetype", ct.c_uint, ptr)
    get_size = bind("entry_size", ct.c_int64, ptr)
    read = bind("read_data", ct.c_ssize_t, ptr, ptr, size)
    error = bind("error_string", ct.c_char_p, ptr)
    arc, entry = new(), ptr()
    if not arc:
        raise MemoryError("libarchive initialization failed")

    def check(code):
        if code != 0:
            msg = error(arc) or b"unexpected archive status"
            raise ValueError(msg.decode("utf-8", errors="replace"))

    try:
        check(enable(arc))
        check(start(arc, raw, len(raw)))
        check(header(arc, ct.byref(entry)))
        if (get_name(entry) not in (_MEMBER, b"./" + _MEMBER)
                or get_type(entry) != stat.S_IFREG):
            raise ValueError("unexpected archive member")
        expected = get_size(entry)
        if not 0 < expected <= _MAX_MEMBER:
            raise ValueError("invalid uncompressed length")
        out = io.BytesIO()
        buf = ct.create_string_buffer(1024**2)
        while True:
            n = read(arc, buf, len(buf))
            if n == 0:
                break
            if n < 0:
                check(n)
            if out.tell() + n > expected:
                raise ValueError("oversized archive member")
            out.write(memoryview(buf)[:n])
        if out.tell() != expected or header(arc, ct.byref(entry)) != 1:  # ARCHIVE_EOF
            raise ValueError("truncated member or unexpected additional file")
        out.seek(0)
        return out
    finally:
        free(arc)


_ALLOWED = {
    ("numpy", "ndarray"): np.ndarray,
    ("numpy", "dtype"): np.dtype,
    ("numpy.core.multiarray", "_reconstruct"): _reconstruct,
    ("numpy.core.multiarray", "scalar"): scalar,
    ("numpy._core.multiarray", "_reconstruct"): _reconstruct,
    ("numpy._core.multiarray", "scalar"): scalar,
}


class _MotorUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        try:
            return _ALLOWED[module, name]
        except KeyError:
            raise pickle.UnpicklingError(f"disallowed global {module}.{name}") from None

    def persistent_load(self, pid):
        raise pickle.UnpicklingError("persistent references are not supported")


def _decode(src):
    fmt = np.lib.format
    version = fmt.read_magic(src)
    read_header = {(1, 0): fmt.read_array_header_1_0,
                   (2, 0): fmt.read_array_header_2_0}.get(version)
    if read_header is None:
        raise ValueError("unexpected NPY version")
    shape, _, dtype = read_header(src)
    if shape not in ((), (1,)) or dtype != np.dtype(object):
        raise ValueError("expected a single NPY object")
    start = src.tell()
    # Extension codes can consult a process-global cache without find_class.
    for op, arg, _ in pickletools.genops(src):
        if op.name in {"EXT1", "EXT2", "EXT4", "PERSID", "BINPERSID",
                       "NEXT_BUFFER", "READONLY_BUFFER"}:
            raise pickle.UnpicklingError("unsupported pickle opcode: " + op.name)
    if src.read(1):
        raise ValueError("unexpected trailing bytes in NPY object")
    src.seek(start)
    root = _MotorUnpickler(src, fix_imports=False).load()
    if type(root) is not np.ndarray or root.dtype != dtype or root.shape != shape:
        raise ValueError("object does not match NPY header")
    data = root.item()
    if type(data) is not dict or set(data) != {20, 29}:
        raise ValueError("expected exactly the two motor IDs 20 and 29")
    result = {}
    for key in (20, 29):
        rec = data[key]
        if type(rec) is not dict or not {"x", "y", "FPS"} <= rec.keys():
            raise ValueError(f"missing motor fields for {key}")
        x, y, rate = (np.asarray(rec[name]) for name in ("x", "y", "FPS"))
        if any(v.dtype.kind not in "iuf" for v in (x, y, rate)):
            raise ValueError("expected real-valued coordinates and sampling rate")
        if x.ndim != 1 or x.size == 0 or x.shape != y.shape:
            raise ValueError(f"invalid coordinate dimensions for {key}")
        if rate.size != 1 or not math.isfinite(float(rate.item())) or rate.item() <= 0:
            raise ValueError(f"invalid FPS for {key}")
        result[key] = (x, y, float(rate.item()))
    return result


def load_motor(path):
    """Return {20: (x, y, fps), 29: (x, y, fps)} in original frame order.

    The coordinates are unchanged, including any nonfinite samples. No
    filtering, clipping, interpolation, time alignment, or selection is done.
    """
    with _unpack(_verified_bytes(path)) as src:
        return _decode(src)
