"""One-sided SPD certificate for a symmetric lower triangle in units of 2^-40.

The proposal may use any floating arithmetic. Verification uses exact integer
digit products on ordinary binary64 DGEMM, or int64 matmul with integer=True.
False means that this test did not certify strict positive definiteness.
"""
from contextlib import nullcontext
import tempfile
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from threadpoolctl import threadpool_limits

Q = 40
K = 19
BASE = 1 << K
HALF = BASE >> 1
MAX_DIM = 8192


def _proposal(g, a, shift, block):
    """Blocked left-looking Cholesky. Input upper triangle is never needed."""
    n = len(g)
    largest = 0.0
    for i in range(0, n, block):
        end = min(n, i + block)
        p = np.tril(g[i:end, i:end]).astype(np.float64) * 2.0**(-Q)
        p.flat[::len(p)+1] -= 2.0**(-shift)
        if i:
            v = a[i:end, :i]
            p -= v @ v.T
        t = cholesky(p, lower=True, check_finite=False)
        # Only the diagonal is needed to select a trial precision.
        largest = max(largest, float(np.max(t.diagonal())))
        a[i:end, i:end] = np.tril(t)
        for j in range(end, n, block):
            top = min(j + block, n)
            b = g[j:top, i:end].astype(np.float64) * 2.0**(-Q)
            if i:
                b -= a[j:top, :i] @ v.T
            a[j:top, i:end] = solve_triangular(t, b.T, lower=True, check_finite=False).T
            largest = max(largest, float(np.max(np.abs(a[j:top, i:end]))))
        largest = max(largest, float(np.max(np.abs(t))))
    return largest


def _quantize(a, block, bits, peak):
    """Overwrite the trial with two balanced integer limbs per entry."""
    if not np.isfinite(peak):
        return None
    while bits >= 20 and peak * 2**bits >= HALF * BASE - HALF - 1:
        bits -= 1
    if bits < 20:
        return None
    n = len(a)
    out = a.view(np.int32)
    for i in range(0, n, block):
        end = min(n, i + block)
        raw = np.rint(a[i:end, :end] * 2**bits)
        if not np.isfinite(raw).all() or np.max(np.abs(raw)) > HALF * BASE:
            return None
        x = raw.astype(np.int64)
        del raw
        high = (x + HALF) >> K
        low = x - (high << K)
        if np.max(np.abs(high)) > HALF or np.max(np.abs(low)) > HALF:
            return None
        out[i:end, :end] = high
        out[i:end, n:n+end] = low
    return bits


def _limbs(a, i, end, dtype):
    n = len(a)
    v = a.view(np.int32)
    h = v[i:end, :end].astype(dtype)
    l = v[i:end, n:n+end].astype(dtype)
    return h, l, h + l


def _product(x, y):
    """Return high and unsigned low near radix 2^38, without overflowing."""
    k = y[0].shape[1]
    def dot(i):
        z = x[i][:, :k] @ y[i].T
        return z.astype(np.int64, copy=False)
    hh = dot(0)
    ll = dot(1)
    cross = dot(2) - hh - ll
    mid = cross + (ll >> K)
    high = hh + (mid >> K)
    low = ((mid & (BASE-1)) << K) + (ll & (BASE-1))
    return high, low


def _absolute(g, prod, bits, shift):
    """Return arrays a,b with abs(residual)*2^(2*bits) = a*2^38+b."""
    high, low = prod
    scale = 2*bits-Q
    k = 2*K-scale
    # 6 <= k <= 38. Even the extremal int64 input cannot overflow here.
    dh = (g >> k) - high
    dl = ((g & ((1 << k)-1)) << scale) - low
    h = np.abs(dh)
    if int(np.max(h)) > ((1 << (2*bits-shift)) >> (2*K)) + 1:
        return None
    l = np.where(dh == 0, np.abs(dl), np.where(dh < 0, -dl, dl))
    return h, l


def _accumulate(rows, start, residual, axis, limit):
    hi, lo = residual
    a = hi.sum(axis=axis, dtype=np.int64)
    b = lo.sum(axis=axis, dtype=np.int64)
    for index, (u, v) in enumerate(zip(a, b), start):
        rows[index] += (int(u) << (2*K)) + int(v)
        if rows[index] >= limit:
            return False
    return True


def _check(g, a, block, bits, shift, integer, report):
    n = len(g)
    rows = [0]*n
    dtype = np.int64 if integer else np.float64
    limit = 1 << (2*bits-shift)
    for i in range(0, n, block):
        end = min(n, i + block)
        x = _limbs(a, i, end, dtype)
        for j in range(0, i+1, block):
            top = min(n, j + block)
            y = x if j == i else _limbs(a, j, top, dtype)
            p = _product(x, y)
            del y
            d = g[i:end, j:top]
            if j == i:
                d = np.tril(d) + np.tril(d, -1).T
                d.flat[::len(d)+1] -= 1 << (Q-shift)
            v = _absolute(d, p, bits, shift)
            del p
            if v is None or not _accumulate(rows, i, v, 1, limit):
                return False
            if j < i and not _accumulate(rows, j, v, 0, limit):
                return False
            del v
        del x
    if report is not None:
        report.update(bits=bits, max_row=max(rows), limit=limit,
                      denominator=1 << (2*bits), lower_numerator=limit-max(rows))
    return True


def factor(matrix, shift=18, *, block=192, bits=36, integer=False,
           workdir=None, threads=1, report=None):
    """Return True only if the supplied symmetric fixed-point matrix is SPD.

    Input is a stable np.memmap or ndarray with native int64 dtype, order n<=8192.
    Only the lower triangle including the diagonal is significant. Shift is
    the nonnegative exponent in delta=2^-shift. block controls peak workspace.
    bits is the maximum precision of the trial; it adapts to its largest entry.
    A scratch file of 8*n*n bytes is opened under workdir or the default temp dir.
    Use integer=True to replace all verification DGEMMs with int64 matmuls.
    Optional report receives an exact lower eigenvalue bound on success.
    """
    if report is not None:
        report.clear()
    if not isinstance(matrix, np.ndarray) or matrix.dtype != np.dtype(np.int64):
        return False
    g = np.asarray(matrix)
    if g.ndim != 2 or g.shape[0] != g.shape[1] or not 1 <= len(g) <= MAX_DIM:
        return False
    if any(type(z) is not int for z in (shift, bits, block)):
        return False
    if not (0 <= shift <= Q and 20 <= bits <= 36 and block > 0):
        return False
    if threads is not None and (type(threads) is not int or threads < 1):
        return False
    if np.min(g.diagonal()) <= 0:
        return False
    block = min(block, len(g))
    guard = threadpool_limits(limits=threads, user_api='blas') if threads else nullcontext()
    try:
        with guard, tempfile.TemporaryFile(dir=workdir) as fp, np.errstate(all='raise'):
            fp.truncate(g.size * 8)
            a = np.memmap(fp, mode='r+', dtype=np.float64, shape=g.shape)
            try:
                peak = _proposal(g, a, shift, block)
                b = _quantize(a, block, bits, peak)
                if b is None:
                    return False
                return _check(g, a, block, b, shift, integer, report)
            finally:
                del a
    except (np.linalg.LinAlgError, FloatingPointError, MemoryError, OSError, ValueError):
        return False
