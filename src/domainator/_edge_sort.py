"""numba kernel for sorting edge scores in ``data_matrix.sorted_undirected_edges``.

It is in its own module so that importing data_matrix doesn't load numba.
"""
import numba as nb
import numpy as np

_DIGIT_BITS = 16
_N_DIGITS = 64 // _DIGIT_BITS


@nb.njit(cache=True)
def _sortable_keys(score, bits):
    """Map each float64 to a uint64 that sorts the way numpy sorts the floats.

    -0.0 and 0.0 get the same key (numpy treats them as equal), and every NaN gets the
    largest key, so NaNs sort last and keep their input order, as in numpy.
    """
    sign = np.uint64(1) << np.uint64(63)
    keys = np.empty(len(score), dtype=np.uint64)
    for i in range(len(score)):
        value = score[i]
        if value != value:
            keys[i] = np.uint64(0xFFFFFFFFFFFFFFFF)
        elif value == 0.0:
            keys[i] = sign
        elif bits[i] & sign:
            keys[i] = ~bits[i]
        else:
            keys[i] = bits[i] | sign
    return keys


@nb.njit(cache=True)
def _radix_argsort(keys, order):
    """Stable LSD radix sort of ``keys``, carrying ``order`` (the initial permutation) along.

    Passes whose digit is the same for every key are skipped: they would not move anything.
    """
    n = len(keys)
    n_buckets = 1 << _DIGIT_BITS
    mask = np.uint64(n_buckets - 1)
    counts = np.zeros((_N_DIGITS, n_buckets), dtype=np.int64)
    for i in range(n):
        key = keys[i]
        for digit in range(_N_DIGITS):
            counts[digit, (key >> np.uint64(digit * _DIGIT_BITS)) & mask] += 1

    keys_out = np.empty_like(keys)
    order_out = np.empty_like(order)
    for digit in range(_N_DIGITS):
        shift = np.uint64(digit * _DIGIT_BITS)
        if counts[digit, (keys[0] >> shift) & mask] == n:
            continue
        offsets = np.empty(n_buckets, dtype=np.int64)
        total = 0
        for bucket in range(n_buckets):
            offsets[bucket] = total
            total += counts[digit, bucket]
        for i in range(n):
            key = keys[i]
            bucket = (key >> shift) & mask
            position = offsets[bucket]
            offsets[bucket] = position + 1
            keys_out[position] = key
            order_out[position] = order[i]
        keys, keys_out = keys_out, keys
        order, order_out = order_out, order
    return order


def stable_argsort(score: np.ndarray) -> np.ndarray:
    """Return ``np.argsort(score, kind="stable")`` for a float64 array, computed by radix sort.

    The indices are int32 when they fit, to save memory on large edge tables.
    """
    score = np.ascontiguousarray(score, dtype=np.float64)
    if len(score) == 0:
        return np.zeros(0, dtype=np.intp)
    index_dtype = np.int32 if len(score) <= np.iinfo(np.int32).max else np.int64
    keys = _sortable_keys(score, score.view(np.uint64))
    return _radix_argsort(keys, np.arange(len(score), dtype=index_dtype))
