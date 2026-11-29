# cython: language_level=3
# Time-stamp: <2025-04-11 13:26:28 Tao Liu>

"""Module Description:

New pileup algorithm based on p-v array idea. It's modified from
original algorithm in MACS2 proposed by Jie Wang. Now we allow
different weights for different genomic ranges, and simplify the
approach. The basic idea is to remember for each position, how we
modify the 'pileup' value while walking on the chromosome.

For a genomic range r_i covering genomic positions from `s_i` to `e_i`
to be piled up, we assign the start position a value `w_i`, and the
end -`w_i`, so we will use a tuple of position and weight to remember
these operations: (`s_i`, `w_i`) and (`e_i`, `-w_i`). Then all N
ranges will be made into an array (2D) of position and weights as:

PV = [ (s_0, w_0), (e_0, -w_0), (s_1, w_1), (e_1, -w_1), ... (s_i, w_i),
       (e_i, -w_i), ..., (s_N, w_N), (e_N, -w_N) ]

Then the array PV will be sorted by the first dimension, aka the
position, no matter the position is from start or end positions from
ranges.

PV_sorted = [ (p_0, v_0), (p_1, v_1), ... , (p_i, v_i), ..., (p_{2N}, v_{2N}) ]

The pileup algorithm to produce a bedGraph style pileup (another p-v
array as in Pileup.py) can be simply described as:

set the initial pileup z as 0 or a given value, and a start position s
as 0, and an end position e as not-defined.

for i from 0 to 2N in PV_sorted:
    1: z = z + v_i
    2: e = p_i
    3: save the pileup from position s to e is z,
       in bedGraph style is to only save (e, z)
    4: s = e

This code is free software; you can redistribute it and/or modify it
under the terms of the BSD License (see the file LICENSE included with
the distribution).
"""
# ------------------------------------
import numpy as np
import cython
import cython.cimports.numpy as cnp
from cython.cimports.libc.stdio import FILE, fopen, fclose, fprintf

# ------------------------------------
# from cython.cimports.libc.stdlib import malloc, free, qsort

# The record layouts of the LR and LRC arrays the functions below pile
# up: the locations of one PETrackI chromosome (LR) and of one PETrackII
# chromosome (LRC). PairedEndTrack imports both from here.
LR_DTYPE = np.dtype([('l', 'i4'), ('r', 'i4')])
LRC_DTYPE = np.dtype([('l', 'i4'), ('r', 'i4'), ('c', 'u2')])

# ------------------------------------
# utility internal functions
# ------------------------------------


@cython.ccall
def mapping_function_always_1(L: cython.int, R: cython.int) -> cython.float:
    # always return 1, useful while the weight is already 1, or in
    # case of simply piling up fragments for coverage.
    return 1.0


@cython.cfunc
def clean_up_ndarray(x: cnp.ndarray):
    """ Clean up numpy array in two steps
    """
    i: cython.long
    i = x.shape[0] // 2
    x.resize(100000 if i > 100000 else i, refcheck=False)
    x.resize(0, refcheck=False)
    return


@cython.cfunc
def fix_coordinates(poss: cnp.ndarray, rlength: cython.int) -> cnp.ndarray:
    """Clip a sorted coordinate array to [0, rlength]."""
    i: cython.long
    ptr: cython.pointer(cython.int) = cython.cast(cython.pointer(cython.int),
                                                  poss.data)

    for i in range(poss.shape[0]):
        if ptr[i] < 0:
            ptr[i] = 0
        else:
            break

    for i in range(poss.shape[0]-1, -1, -1):
        if ptr[i] > rlength:
            ptr[i] = rlength
        else:
            break
    return poss


@cython.cfunc
def _pileup_sorted_unit(start_poss: cnp.ndarray,
                        end_poss: cnp.ndarray) -> cnp.ndarray:
    """Fast sweep for unit-weight sorted start/end positions."""
    p: cython.int
    pre_p: cython.int = 0
    z: cython.float = 0
    pre_z: cython.float = -10000
    i_s: cython.long = 0
    i_e: cython.long = 0
    c: cython.long = 0
    ls: cython.long = start_poss.shape[0]
    le: cython.long = end_poss.shape[0]
    ret: cnp.ndarray
    ret_p: cnp.ndarray
    ret_v: cnp.ndarray
    start_ptr: cython.pointer(cython.int)
    end_ptr: cython.pointer(cython.int)
    ret_p_ptr: cython.pointer(cython.int)
    ret_v_ptr: cython.pointer(cython.float)

    if ls + le == 0:
        return np.zeros(shape=0, dtype=[('p', 'i4'), ('v', 'f4')])

    ret_p = np.zeros(shape=ls + le, dtype="i4")
    ret_v = np.zeros(shape=ls + le, dtype="f4")
    start_ptr = cython.cast(cython.pointer(cython.int), start_poss.data)
    end_ptr = cython.cast(cython.pointer(cython.int), end_poss.data)
    ret_p_ptr = cython.cast(cython.pointer(cython.int), ret_p.data)
    ret_v_ptr = cython.cast(cython.pointer(cython.float), ret_v.data)

    while i_s < ls or i_e < le:
        if i_s < ls and (i_e >= le or start_ptr[i_s] < end_ptr[i_e]):
            p = start_ptr[i_s]
        elif i_e < le and (i_s >= ls or end_ptr[i_e] < start_ptr[i_s]):
            p = end_ptr[i_e]
        else:
            p = start_ptr[i_s]

        if p != pre_p:
            if z == pre_z:
                ret_p_ptr[c-1] = p
            else:
                ret_p_ptr[c] = p
                ret_v_ptr[c] = z
                c += 1
                pre_z = z
            pre_p = p

        while i_s < ls and start_ptr[i_s] == p:
            z += 1
            i_s += 1
        while i_e < le and end_ptr[i_e] == p:
            z -= 1
            i_e += 1

    ret_p.resize(c, refcheck=False)
    ret_v.resize(c, refcheck=False)
    ret = np.zeros(shape=c, dtype=[('p', 'i4'), ('v', 'f4')])
    ret['p'] = ret_p
    ret['v'] = ret_v
    clean_up_ndarray(ret_p)
    clean_up_ndarray(ret_v)
    return ret


@cython.cfunc
def _pileup_sorted_weighted(start_poss: cnp.ndarray,
                            start_weights: cnp.ndarray,
                            end_poss: cnp.ndarray,
                            end_weights: cnp.ndarray) -> cnp.ndarray:
    """Fast sweep for weighted sorted start/end positions."""
    p: cython.int
    pre_p: cython.int = 0
    z: cython.float = 0
    pre_z: cython.float = -10000
    i_s: cython.long = 0
    i_e: cython.long = 0
    c: cython.long = 0
    ls: cython.long = start_poss.shape[0]
    le: cython.long = end_poss.shape[0]
    ret: cnp.ndarray
    ret_p: cnp.ndarray
    ret_v: cnp.ndarray
    start_ptr: cython.pointer(cython.int)
    end_ptr: cython.pointer(cython.int)
    start_w_ptr: cython.pointer(cython.float)
    end_w_ptr: cython.pointer(cython.float)
    ret_p_ptr: cython.pointer(cython.int)
    ret_v_ptr: cython.pointer(cython.float)

    if ls + le == 0:
        return np.zeros(shape=0, dtype=[('p', 'i4'), ('v', 'f4')])

    ret_p = np.zeros(shape=ls + le, dtype="i4")
    ret_v = np.zeros(shape=ls + le, dtype="f4")
    start_ptr = cython.cast(cython.pointer(cython.int), start_poss.data)
    end_ptr = cython.cast(cython.pointer(cython.int), end_poss.data)
    start_w_ptr = cython.cast(cython.pointer(cython.float),
                              start_weights.data)
    end_w_ptr = cython.cast(cython.pointer(cython.float), end_weights.data)
    ret_p_ptr = cython.cast(cython.pointer(cython.int), ret_p.data)
    ret_v_ptr = cython.cast(cython.pointer(cython.float), ret_v.data)

    while i_s < ls or i_e < le:
        if i_s < ls and (i_e >= le or start_ptr[i_s] < end_ptr[i_e]):
            p = start_ptr[i_s]
        elif i_e < le and (i_s >= ls or end_ptr[i_e] < start_ptr[i_s]):
            p = end_ptr[i_e]
        else:
            p = start_ptr[i_s]

        if p != pre_p:
            if z == pre_z:
                ret_p_ptr[c-1] = p
            else:
                ret_p_ptr[c] = p
                ret_v_ptr[c] = z
                c += 1
                pre_z = z
            pre_p = p

        while i_s < ls and start_ptr[i_s] == p:
            z += start_w_ptr[i_s]
            i_s += 1
        while i_e < le and end_ptr[i_e] == p:
            z -= end_w_ptr[i_e]
            i_e += 1

    ret_p.resize(c, refcheck=False)
    ret_v.resize(c, refcheck=False)
    ret = np.zeros(shape=c, dtype=[('p', 'i4'), ('v', 'f4')])
    ret['p'] = ret_p
    ret['v'] = ret_v
    clean_up_ndarray(ret_p)
    clean_up_ndarray(ret_v)
    return ret


@cython.cfunc
def _pileup_sorted_weighted_as_list(start_poss: cnp.ndarray,
                                    start_weights: cnp.ndarray,
                                    end_poss: cnp.ndarray,
                                    end_weights: cnp.ndarray,
                                    scale_factor: cython.float,
                                    baseline_value: cython.float) -> list:
    """Fast weighted sweep returning compact legacy [p, v] arrays."""
    p: cython.int
    pre_p: cython.int = 0
    z: cython.float = 0
    pre_z: cython.float = -10000
    scaled_z: cython.float
    i_s: cython.long = 0
    i_e: cython.long = 0
    c: cython.long = 0
    ls: cython.long = start_poss.shape[0]
    le: cython.long = end_poss.shape[0]
    ret_p: cnp.ndarray
    ret_v: cnp.ndarray
    start_ptr: cython.pointer(cython.int)
    end_ptr: cython.pointer(cython.int)
    start_w_ptr: cython.pointer(cython.float)
    end_w_ptr: cython.pointer(cython.float)
    ret_p_ptr: cython.pointer(cython.int)
    ret_v_ptr: cython.pointer(cython.float)

    if ls + le == 0:
        return [np.zeros(shape=0, dtype="i4"),
                np.zeros(shape=0, dtype="f4")]

    ret_p = np.zeros(shape=ls + le, dtype="i4")
    ret_v = np.zeros(shape=ls + le, dtype="f4")
    start_ptr = cython.cast(cython.pointer(cython.int), start_poss.data)
    end_ptr = cython.cast(cython.pointer(cython.int), end_poss.data)
    start_w_ptr = cython.cast(cython.pointer(cython.float),
                              start_weights.data)
    end_w_ptr = cython.cast(cython.pointer(cython.float), end_weights.data)
    ret_p_ptr = cython.cast(cython.pointer(cython.int), ret_p.data)
    ret_v_ptr = cython.cast(cython.pointer(cython.float), ret_v.data)

    # the sweep reads and writes C arrays only: other threads may run
    with cython.nogil:
        while i_s < ls or i_e < le:
            if i_s < ls and (i_e >= le or start_ptr[i_s] < end_ptr[i_e]):
                p = start_ptr[i_s]
            elif i_e < le and (i_s >= ls or end_ptr[i_e] < start_ptr[i_s]):
                p = end_ptr[i_e]
            else:
                p = start_ptr[i_s]

            if p != pre_p:
                scaled_z = z * scale_factor
                if scaled_z < baseline_value:
                    scaled_z = baseline_value
                if scaled_z == pre_z:
                    ret_p_ptr[c-1] = p
                else:
                    ret_p_ptr[c] = p
                    ret_v_ptr[c] = scaled_z
                    c += 1
                    pre_z = scaled_z
                pre_p = p

            while i_s < ls and start_ptr[i_s] == p:
                z += start_w_ptr[i_s]
                i_s += 1
            while i_e < le and end_ptr[i_e] == p:
                z -= end_w_ptr[i_e]
                i_e += 1

    ret_p.resize(c, refcheck=False)
    ret_v.resize(c, refcheck=False)
    return [ret_p, ret_v]


@cython.cfunc
def _pileup_from_PN_shifted(P_array: cnp.ndarray,
                            N_array: cnp.ndarray,
                            five_shift: cython.long,
                            three_shift: cython.long,
                            rlength: cython.int) -> cnp.ndarray:
    """Pile up plus/minus read ends using V1-compatible shifts."""
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray

    start_poss = np.concatenate((P_array-five_shift, N_array-three_shift))
    end_poss = np.concatenate((P_array+three_shift, N_array+five_shift))
    start_poss.sort()
    end_poss.sort()
    start_poss = fix_coordinates(start_poss, rlength)
    end_poss = fix_coordinates(end_poss, rlength)
    return _pileup_sorted_unit(start_poss, end_poss)


@cython.cfunc
def _pv_to_scaled_list(pv: cnp.ndarray,
                       scale_factor: cython.float,
                       baseline_value: cython.float) -> list:
    """Convert structured PV to the legacy [p, v] shape."""
    v: cnp.ndarray

    v = pv['v'] * scale_factor
    v = v.astype("f4", copy=False)
    v[v < baseline_value] = baseline_value
    return [pv['p'], v]


@cython.cfunc
def _pileup_sorted_unit_as_list(start_poss: cnp.ndarray,
                                end_poss: cnp.ndarray,
                                scale_factor: cython.float,
                                baseline_value: cython.float) -> list:
    """Fast V1-compatible sweep returning every legacy breakpoint."""
    p: cython.int
    pre_p: cython.int
    pileup: cython.int = 0
    i_s: cython.long = 0
    i_e: cython.long = 0
    i: cython.long
    I: cython.long = 0
    ls: cython.long = start_poss.shape[0]
    le: cython.long = end_poss.shape[0]
    value: cython.float
    ret_p: cnp.ndarray
    ret_v: cnp.ndarray
    start_ptr: cython.pointer(cython.int)
    end_ptr: cython.pointer(cython.int)
    ret_p_ptr: cython.pointer(cython.int)
    ret_v_ptr: cython.pointer(cython.float)

    if ls == 0 or le == 0:
        # Down-sampling can leave a chromosome with no intervals.
        # Preserve the legacy pileup shape and dtypes, even with a baseline.
        return [np.empty(0, dtype="i4"), np.empty(0, dtype="f4")]

    start_ptr = cython.cast(cython.pointer(cython.int), start_poss.data)
    end_ptr = cython.cast(cython.pointer(cython.int), end_poss.data)

    ret_p = np.zeros(ls + le, dtype="i4")
    ret_v = np.zeros(ls + le, dtype="f4")
    ret_p_ptr = cython.cast(cython.pointer(cython.int), ret_p.data)
    ret_v_ptr = cython.cast(cython.pointer(cython.float), ret_v.data)

    # the sweep reads and writes C arrays only: other threads may run
    with cython.nogil:
        pre_p = start_ptr[0] if start_ptr[0] < end_ptr[0] else end_ptr[0]
        if pre_p != 0:
            ret_p_ptr[0] = pre_p
            value = 0.0
            if value < baseline_value:
                value = baseline_value
            ret_v_ptr[0] = value
            ret_p_ptr += 1
            ret_v_ptr += 1
            I += 1

        while i_s < ls and i_e < le:
            if start_ptr[0] < end_ptr[0]:
                p = start_ptr[0]
                if p != pre_p:
                    ret_p_ptr[0] = p
                    value = pileup * scale_factor
                    if value < baseline_value:
                        value = baseline_value
                    ret_v_ptr[0] = value
                    ret_p_ptr += 1
                    ret_v_ptr += 1
                    I += 1
                    pre_p = p
                pileup += 1
                i_s += 1
                start_ptr += 1
            elif start_ptr[0] > end_ptr[0]:
                p = end_ptr[0]
                if p != pre_p:
                    ret_p_ptr[0] = p
                    value = pileup * scale_factor
                    if value < baseline_value:
                        value = baseline_value
                    ret_v_ptr[0] = value
                    ret_p_ptr += 1
                    ret_v_ptr += 1
                    I += 1
                    pre_p = p
                pileup -= 1
                i_e += 1
                end_ptr += 1
            else:
                i_s += 1
                i_e += 1
                start_ptr += 1
                end_ptr += 1

        if i_e < le:
            for i in range(i_e, le):
                p = end_ptr[0]
                if p != pre_p:
                    ret_p_ptr[0] = p
                    value = pileup * scale_factor
                    if value < baseline_value:
                        value = baseline_value
                    ret_v_ptr[0] = value
                    ret_p_ptr += 1
                    ret_v_ptr += 1
                    I += 1
                    pre_p = p
                pileup -= 1
                end_ptr += 1

    ret_p.resize(I, refcheck=False)
    ret_v.resize(I, refcheck=False)
    return [ret_p, ret_v]


@cython.cfunc
def _write_pv_to_bedGraph(pv: cnp.ndarray,
                          chrom: bytes,
                          output_filename: bytes,
                          scale_factor: cython.float,
                          baseline_value: cython.float):
    """Append one chromosome PV array to a bedGraph file."""
    fh: cython.pointer(FILE)
    p: cnp.ndarray
    v: cnp.ndarray
    p_ptr: cython.pointer(cython.int)
    v_ptr: cython.pointer(cython.float)
    i: cython.long
    l_pv: cython.long = pv.shape[0]
    pre: cython.int = 0
    pos: cython.int
    value: cython.float
    py_bytes: bytes = chrom
    chrom_char: cython.pointer(cython.char) = py_bytes

    fh = fopen(output_filename, b"a")
    if fh == cython.NULL:
        raise OSError("Unable to open bedGraph output file")

    p = np.ascontiguousarray(pv['p'])
    v = np.ascontiguousarray(pv['v'])
    p_ptr = cython.cast(cython.pointer(cython.int), p.data)
    v_ptr = cython.cast(cython.pointer(cython.float), v.data)

    for i in range(l_pv):
        pos = p_ptr[i]
        value = v_ptr[i] * scale_factor
        if value < baseline_value:
            value = baseline_value
        fprintf(fh, b"%s\t%d\t%d\t%.5f\n", chrom_char, pre, pos, value)
        pre = pos
    fclose(fh)
    return


@cython.cfunc
def make_PV_from_LR(LR_array: cnp.ndarray,
                    mapping_func=mapping_function_always_1) -> cnp.ndarray:
    """Make sorted PV array from a LR array for certain chromosome in a
    PETrackI object. The V/weight will be assigned as
    `mapping_func( L, R )` or simply 1 if mapping_func is the default.

    LR array is an np.ndarray as with dtype
    [('l','i4'),('r','i4')] with length of N

    PV array is an np.ndarray with
    dtype=[('p','i4'),('v','f4')] with length of 2N
    """
    l_LR: cython.ulong
    l_PV: cython.ulong
    i: cython.ulong
    L: cython.int
    R: cython.int
    weight: cython.float
    PV: cnp.ndarray
    LR_l: cnp.ndarray
    LR_r: cnp.ndarray
    PV_p: cnp.ndarray
    PV_v: cnp.ndarray

    l_LR = LR_array.shape[0]
    l_PV = 2 * l_LR
    PV = np.zeros(shape=l_PV, dtype=[('p', 'i4'), ('v', 'f4')])
    LR_l = LR_array['l']
    LR_r = LR_array['r']
    PV_p = PV['p']
    PV_v = PV['v']
    for i in range(l_LR):
        L = LR_l[i]
        R = LR_r[i]
        weight = mapping_func(L, R)
        PV_p[i*2] = L
        PV_v[i*2] = weight
        PV_p[i*2 + 1] = R
        PV_v[i*2 + 1] = -1.0 * weight
    PV.sort(order='p')
    return PV


@cython.cfunc
def make_PV_from_LRC(LRC_array: cnp.ndarray,
                     mapping_func=mapping_function_always_1) -> cnp.ndarray:
    """Make sorted PV array from a LR array for certain chromosome in a
    PETrackII object. The V/weight will be assigned as
    `mapping_func( L, R )` or simply 1 if mapping_func is the default.

    LRC array is an np.ndarray as with dtype
    [('l','i4'),('r','i4'),('c','u2')] with length of N

    PV array is an np.ndarray with
    dtype=[('p','i4'),('v','f4')] with length of 2N
    """
    l_LRC: cython.ulong
    l_PV: cython.ulong
    i: cython.ulong
    L: cython.int
    R: cython.int
    C: cython.ushort
    weight: cython.float
    PV: cnp.ndarray
    LRC_l: cnp.ndarray
    LRC_r: cnp.ndarray
    LRC_c: cnp.ndarray
    PV_p: cnp.ndarray
    PV_v: cnp.ndarray

    l_LRC = LRC_array.shape[0]
    l_PV = 2 * l_LRC
    PV = np.zeros(shape=l_PV, dtype=[('p', 'i4'), ('v', 'f4')])
    LRC_l = LRC_array['l']
    LRC_r = LRC_array['r']
    LRC_c = LRC_array['c']
    PV_p = PV['p']
    PV_v = PV['v']
    for i in range(l_LRC):
        L = LRC_l[i]
        R = LRC_r[i]
        C = LRC_c[i]
        weight = C * mapping_func(L, R)
        PV_p[i*2] = L
        PV_v[i*2] = weight
        PV_p[i*2 + 1] = R
        PV_v[i*2 + 1] = -1.0 * weight
    PV.sort(order='p')
    return PV


# the largest magnitude up to which a float32 holds every integer
F32_EXACT = cython.declare(cython.longlong, 16777216)


@cython.cfunc
@cython.boundscheck(False)
@cython.wraparound(False)
@cython.exceptval(check=False)
@cython.nogil
def sweep_equal_weights_as_list(s_ptr: cython.pointer(cython.int),
                                ls: cython.Py_ssize_t,
                                e_ptr: cython.pointer(cython.int),
                                le: cython.Py_ssize_t,
                                w: cython.longlong,
                                scale_factor: cython.float,
                                baseline_value: cython.float,
                                ret_p_ptr: cython.pointer(cython.int),
                                ret_v_ptr: cython.pointer(cython.float)) -> cython.Py_ssize_t:
    """`_pileup_sorted_weighted_as_list` for ranges that all have the
    weight ``w``: the same walk over the starts ``s_ptr[0:ls]`` and
    ends ``e_ptr[0:le]``, writing the same (p, v) points to
    ``ret_p_ptr`` and ``ret_v_ptr`` and returning their number.

    The running sum is kept as an integer. The caller makes sure that
    (ls + le) * w is at most 2^24, so every float32 sum
    `_pileup_sorted_weighted_as_list` makes on the way is exact, and
    the float32 of the integer sum is the value it holds.
    """
    p: cython.int
    pre_p: cython.int = 0
    z: cython.longlong = 0
    zf: cython.float
    pre_z: cython.float = -10000
    scaled_z: cython.float
    i_s: cython.Py_ssize_t = 0
    i_e: cython.Py_ssize_t = 0
    c: cython.Py_ssize_t = 0

    while i_s < ls or i_e < le:
        if i_s < ls and (i_e >= le or s_ptr[i_s] < e_ptr[i_e]):
            p = s_ptr[i_s]
        elif i_e < le and (i_s >= ls or e_ptr[i_e] < s_ptr[i_s]):
            p = e_ptr[i_e]
        else:
            p = s_ptr[i_s]

        if p != pre_p:
            zf = cython.cast(cython.float, z)
            scaled_z = zf * scale_factor
            if scaled_z < baseline_value:
                scaled_z = baseline_value
            if scaled_z == pre_z:
                ret_p_ptr[c-1] = p
            else:
                ret_p_ptr[c] = p
                ret_v_ptr[c] = scaled_z
                c += 1
                pre_z = scaled_z
            pre_p = p

        while i_s < ls and s_ptr[i_s] == p:
            z += w
            i_s += 1
        while i_e < le and e_ptr[i_e] == p:
            z -= w
            i_e += 1
    return c


@cython.cfunc
def equal_count(LRC_array: cnp.ndarray) -> cython.long:
    """The count of every range of an LRC array when they all have the
    same one and it is not 0, else -1 (also for an empty array)."""
    n: cython.Py_ssize_t
    i: cython.Py_ssize_t
    c0: cython.ushort
    Cs: cnp.ndarray
    c_ptr: cython.pointer(cython.ushort)

    Cs = np.ascontiguousarray(LRC_array['c'])
    n = Cs.shape[0]
    if n == 0:
        return -1
    c_ptr = cython.cast(cython.pointer(cython.ushort), Cs.data)
    c0 = c_ptr[0]
    if c0 == 0:
        return -1
    for i in range(1, n):
        if c_ptr[i] != c0:
            return -1
    return c0


@cython.cfunc
def sweep_to_list(starts: cnp.ndarray, ends: cnp.ndarray,
                  w: cython.long, scale_factor: cython.float,
                  baseline_value: cython.float) -> list:
    """[p, v] from sweep_equal_weights_as_list over the contiguous int32
    arrays ``starts`` and ``ends``, as `_pileup_sorted_weighted_as_list`
    returns them."""
    ret_p: cnp.ndarray
    ret_v: cnp.ndarray
    ls: cython.Py_ssize_t = starts.shape[0]
    le: cython.Py_ssize_t = ends.shape[0]
    c: cython.Py_ssize_t
    s_ptr: cython.pointer(cython.int)
    e_ptr: cython.pointer(cython.int)
    ret_p_ptr: cython.pointer(cython.int)
    ret_v_ptr: cython.pointer(cython.float)

    ret_p = np.zeros(shape=ls + le, dtype="i4")
    ret_v = np.zeros(shape=ls + le, dtype="f4")
    s_ptr = cython.cast(cython.pointer(cython.int), starts.data)
    e_ptr = cython.cast(cython.pointer(cython.int), ends.data)
    ret_p_ptr = cython.cast(cython.pointer(cython.int), ret_p.data)
    ret_v_ptr = cython.cast(cython.pointer(cython.float), ret_v.data)
    with cython.nogil:
        c = sweep_equal_weights_as_list(s_ptr, ls, e_ptr, le,
                                        w, scale_factor, baseline_value,
                                        ret_p_ptr, ret_v_ptr)
    ret_p.resize(c, refcheck=False)
    ret_v.resize(c, refcheck=False)
    return [ret_p, ret_v]


@cython.ccall
def pileup_LRC_as_list_equal(LRC_array: cnp.ndarray,
                             scale_factor: cython.float,
                             baseline_value: cython.float,
                             left_sorted: cython.bint):
    """What `pileup_from_LRC_as_list` returns, for an LRC array whose
    ranges all have one count, from int32 sorts instead of argsorts
    and float32 weight arrays. With one weight only the sorted
    positions matter: the starts are taken as they are when
    ``left_sorted`` (as `pileup_from_LRC_as_list` takes them) and
    sorted otherwise, and the ends are sorted. Returns None when the
    array is empty or not one of LRC_DTYPE, its counts differ, its
    total weight is above 2^24, or `pileup_from_LRC_as_list` would
    raise; the caller then runs `pileup_from_LRC_as_list`."""
    n: cython.Py_ssize_t
    w: cython.long
    starts: cnp.ndarray
    ends: cnp.ndarray

    if LRC_array.dtype != LRC_DTYPE:
        return None
    n = LRC_array.shape[0]
    w = equal_count(LRC_array)
    if w < 0 or n * w > F32_EXACT:
        return None
    starts = np.ascontiguousarray(LRC_array['l'])
    if left_sorted and not starts.flags.owndata:
        # A singleton field can alias the track. Use the general path,
        # which copies the starts before resizing its temporary buffers.
        return None
    if not left_sorted:
        starts = np.sort(starts)
    ends = np.sort(LRC_array['r'])
    return sweep_to_list(starts, ends, w, scale_factor, baseline_value)


@cython.ccall
def pileup_LRC_centers_as_list_equal(LRC_array: cnp.ndarray,
                                     d: cython.long,
                                     scale_factor: cython.float,
                                     baseline_value: cython.float):
    """What `pileup_from_LRC_centers_as_list` returns, for an LRC array
    whose ranges all have one count, from int32 sorts instead of
    argsorts and float32 weight arrays. The starts are the left and
    right ends minus d // 2, sorted; the ends are the sorted starts
    plus d, which are the sorted ends unless one of them wraps around
    int32 (then they are sorted on their own). Returns None when the
    array is empty or not one of LRC_DTYPE, its counts differ, ``d`` is
    not an int32, or its total weight, twice the counts, is above
    2^24; the caller then runs `pileup_from_LRC_centers_as_list`."""
    n: cython.Py_ssize_t
    n2: cython.Py_ssize_t
    w: cython.long
    half_d: cython.long
    starts: cnp.ndarray
    ends: cnp.ndarray

    if LRC_array.dtype != LRC_DTYPE:
        return None
    if not (-2147483648 <= d <= 2147483647):
        return None
    n = LRC_array.shape[0]
    w = equal_count(LRC_array)
    if w < 0 or 2 * n * w > F32_EXACT:
        return None
    half_d = d // 2
    n2 = 2 * n
    starts = np.empty(n2, dtype="i4")
    np.subtract(LRC_array['l'], half_d, out=starts[:n], casting="unsafe")
    np.subtract(LRC_array['r'], half_d, out=starts[n:], casting="unsafe")
    starts.sort()
    if (cython.cast(cython.long, starts[0]) + d >= -2147483648 and
            cython.cast(cython.long, starts[n2 - 1]) + d <= 2147483647):
        ends = starts + d
    else:
        ends = np.concatenate((LRC_array['l'] - half_d,
                               LRC_array['r'] - half_d)) + d
        ends.sort()
    return sweep_to_list(starts, ends, w, scale_factor, baseline_value)


@cython.cfunc
def make_PV_from_PN(P_array: cnp.ndarray, N_array: cnp.ndarray,
                    extsize: cython.int) -> cnp.ndarray:
    """Make sorted PV array from two arrays for certain chromosome in
    a FWTrack object. P_array is for the 5' end positions in plus
    strand, and N_array is for minus strand. We don't support weight
    in this case since all positions should be extended with a fixed
    'extsize'.

    P_array or N_array is an np.ndarray with dtype='i4'

    PV array is an np.ndarray with
    dtype=[('p','i4'),('v','f4')] with length of 2N
    """
    l_PN: cython.ulong
    l_PV: cython.ulong
    i: cython.ulong
    L: cython.int
    R: cython.int
    PV: cnp.ndarray
    PV_p: cnp.ndarray
    PV_v: cnp.ndarray

    l_PN = P_array.shape[0]
    assert l_PN == N_array.shape[0]
    l_PV = 4 * l_PN
    PV = np.zeros(shape=l_PV, dtype=[('p', 'i4'), ('v', 'f4')])
    PV_p = PV['p']
    PV_v = PV['v']
    for i in range(l_PN):
        L = P_array[i]
        R = L + extsize
        PV_p[i*2] = L
        PV_v[i*2] = 1
        PV_p[i*2 + 1] = R
        PV_v[i*2 + 1] = -1
    for i in range(l_PN):
        R = N_array[i]
        L = R - extsize
        PV_p[(l_PN + i)*2] = L
        PV_v[(l_PN + i)*2] = 1
        PV_p[(l_PN + i)*2 + 1] = R
        PV_v[(l_PN + i)*2 + 1] = -1
    PV.sort(order='p')
    return PV


@cython.cfunc
def pileup_PV(PV_array: cnp.ndarray) -> cnp.ndarray:
    """The pileup algorithm to produce a bedGraph style pileup (another
    p-v array as in Pileup.py) can be simply described as:

    set the initial pileup z as 0 or a given value, and a start
    position s as 0, and an end position e as not-defined.

    for i from 0 to 2N in PV_sorted:
        z = z + v_i
        e = p_i
        save the pileup from position s to e is z --  in bedGraph style is to only save (e, z)
        s = e
    """
    z: cython.float
    e: cython.int
    s: cython.int
    c: cython.int
    v: cython.float
    i: cython.ulong
    pre_z: cython.float

    # this is in bedGraph style as in Pileup.pyx, p is the end of a
    # region, and v is the pileup value.
    pileup_PV: cnp.ndarray
    z = 0
    pre_z = -10000
    s = 0
    pileup_PV = np.zeros(shape=PV_array.shape[0], dtype=[('p', 'i4'),
                                                         ('v', 'f4')])
    c = 0
    for i in range(PV_array.shape[0]):
        e = PV_array[i]['p']
        v = PV_array[i]['v']
        # make sure only to record the final value for the same position
        if e != s:
            # merge the p-v pair with the previous pair if the same v is found
            if z == pre_z:
                pileup_PV[c-1]['p'] = e
            else:
                pileup_PV[c] = (e, z)
                c += 1
                pre_z = z
        z += v
        s = e
    pileup_PV.resize(c, refcheck=False)
    # assert z == 0
    return pileup_PV

# ------------------------------------
# public python functions
# ------------------------------------


@cython.ccall
def pileup_from_LR_hmmratac(LR_array: cnp.ndarray,
                            mapping_dict: dict) -> cnp.ndarray:
    """Pile up LR fragments using HMMRATAC
    """
    # this function is specifically designed for piling up fragments
    # for `hmmratac`.
    #
    # As for `hmmratac`, the weight depends on the length of the
    # fragment, aka, value of R-L. Therefore, we need a mapping_dict
    # for mapping length to weight.
    l_LR: cython.ulong
    l_PV: cython.ulong
    i: cython.ulong
    L: cython.int
    R: cython.int
    PV: cnp.ndarray
    pileup: cnp.ndarray

    l_LR = LR_array.shape[0]
    l_PV = 2 * l_LR
    PV = np.zeros(shape=l_PV, dtype=[('p', 'i4'), ('v', 'f4')])
    for i in range(l_LR):
        (L, R) = LR_array[i]
        PV[i*2] = (L, mapping_dict[R - L])
        PV[i*2 + 1] = (R, -1 * mapping_dict[R - L])
    PV.sort(order='p')
    pileup = pileup_PV(PV)
    clean_up_ndarray(PV)
    return pileup


@cython.ccall
def pileup_from_LR(LR_array: cnp.ndarray,
                   mapping_func=mapping_function_always_1) -> cnp.ndarray:
    """This function will pile up the ndarray containing left and
    right positions, which is typically from PETrackI object. It's
    useful when generating the pileup of a single chromosome is
    needed.

    User needs to provide a numpy array of left and right positions,
    with dtype=[('l','i4'),('r','i4')]. User also needs to
    provide a mapping function to map the left and right position to
    certain weight.

    """
    PV_array: cnp.ndarray
    pileup: cnp.ndarray
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray

    if mapping_func is mapping_function_always_1:
        start_poss = np.sort(LR_array['l'])
        end_poss = np.sort(LR_array['r'])
        pileup = _pileup_sorted_unit(start_poss, end_poss)
        clean_up_ndarray(start_poss)
        clean_up_ndarray(end_poss)
        return pileup

    PV_array = make_PV_from_LR(LR_array, mapping_func=mapping_func)
    pileup = pileup_PV(PV_array)
    clean_up_ndarray(PV_array)
    return pileup


@cython.ccall
def pileup_from_LRC(LRC_array: cnp.ndarray,
                    mapping_func=mapping_function_always_1) -> cnp.ndarray:
    """This function will pile up the ndarray containing left and
    right positions and the counts, which is typically from PETrackII
    object. It's useful when generating the pileup of a single
    chromosome is needed.

    User needs to provide a numpy array of left and right positions
    and the counts, with
    dtype=[('l','i4'),('r','i4'),('c','u2')]. User also needs to
    provide a mapping function to map the left and right position to
    certain weight.

    """
    PV_array: cnp.ndarray
    pileup: cnp.ndarray
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray
    start_weights: cnp.ndarray
    end_weights: cnp.ndarray
    indices: cnp.ndarray
    start_indices: cnp.ndarray

    if mapping_func is mapping_function_always_1:
        start_indices = np.argsort(LRC_array['l'])
        start_poss = LRC_array['l'][start_indices]
        start_weights = LRC_array['c'][start_indices].astype("f4", copy=False)
        indices = np.argsort(LRC_array['r'])
        end_poss = LRC_array['r'][indices]
        end_weights = LRC_array['c'][indices].astype("f4", copy=False)
        pileup = _pileup_sorted_weighted(start_poss,
                                         start_weights,
                                         end_poss,
                                         end_weights)
        clean_up_ndarray(start_poss)
        clean_up_ndarray(start_weights)
        clean_up_ndarray(end_poss)
        clean_up_ndarray(end_weights)
        return pileup

    PV_array = make_PV_from_LRC(LRC_array, mapping_func=mapping_func)
    pileup = pileup_PV(PV_array)
    clean_up_ndarray(PV_array)
    return pileup


@cython.ccall
def pileup_from_PN(P_array: cnp.ndarray, N_array: cnp.ndarray,
                   extsize: cython.int) -> cnp.ndarray:
    """This function will pile up the ndarray containing plus
    (positive) and minus (negative) positions of all reads, which is
    typically from FWTrackI object. It's useful when generating the
    pileup of a single chromosome is needed.

    """
    pileup: cnp.ndarray
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray

    start_poss = np.concatenate((P_array, N_array-extsize))
    end_poss = np.concatenate((P_array+extsize, N_array))
    start_poss.sort()
    end_poss.sort()
    pileup = _pileup_sorted_unit(start_poss, end_poss)
    clean_up_ndarray(start_poss)
    clean_up_ndarray(end_poss)
    return pileup


@cython.ccall
def pileup_from_PN_shifted(P_array: cnp.ndarray,
                           N_array: cnp.ndarray,
                           five_shift: cython.long,
                           three_shift: cython.long,
                           rlength: cython.int,
                           scale_factor: cython.float = 1.0,
                           baseline_value: cython.float = 0.0) -> list:
    """Pile up plus/minus read ends using V1-compatible shifts.

    Returns the legacy ``[positions, values]`` shape used by track methods.
    """
    ret: list
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray
    w: cython.long
    lx: cython.long

    start_poss = np.concatenate((P_array-five_shift, N_array-three_shift))
    start_poss.sort()

    # A tag's end is its start plus w = five_shift + three_shift, so
    # the sorted ends are the sorted starts plus w: the same int32
    # values, in order unless one of them overflows.
    w = five_shift + three_shift
    lx = start_poss.shape[0]
    if (start_poss.dtype == np.int32 and
            -2147483648 <= w <= 2147483647 and
            (lx == 0 or
             (cython.cast(cython.long, start_poss[0]) + w >= -2147483648 and
              cython.cast(cython.long, start_poss[lx - 1]) + w <= 2147483647))):
        end_poss = start_poss + w
    else:
        end_poss = np.concatenate((P_array+three_shift, N_array+five_shift))
        end_poss.sort()
    start_poss = fix_coordinates(start_poss, rlength)
    end_poss = fix_coordinates(end_poss, rlength)
    ret = _pileup_sorted_unit_as_list(start_poss,
                                      end_poss,
                                      scale_factor,
                                      baseline_value)
    clean_up_ndarray(start_poss)
    clean_up_ndarray(end_poss)
    return ret


@cython.ccall
def pileup_from_LR_as_list(LR_array: cnp.ndarray,
                           scale_factor: cython.float = 1.0,
                           baseline_value: cython.float = 0.0) -> list:
    """Pile up LR fragments and return the legacy ``[p, v]`` shape."""
    ret: list
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray

    start_poss = np.sort(LR_array['l'])
    end_poss = np.sort(LR_array['r'])
    ret = _pileup_sorted_unit_as_list(start_poss,
                                      end_poss,
                                      scale_factor,
                                      baseline_value)
    clean_up_ndarray(start_poss)
    clean_up_ndarray(end_poss)
    return ret


@cython.ccall
def pileup_from_LRC_as_list(LRC_array: cnp.ndarray,
                            scale_factor: cython.float = 1.0,
                            baseline_value: cython.float = 0.0,
                            left_sorted: cython.bint = False) -> list:
    """Pile up count-weighted fragments and return compact ``[p, v]`` arrays."""
    ret: list
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray
    start_weights: cnp.ndarray
    end_weights: cnp.ndarray
    indices: cnp.ndarray
    start_indices: cnp.ndarray

    if left_sorted:
        # A single strided field is already 'contiguous' to NumPy. Own
        # the buffer: cleanup must never resize a view into the input track.
        start_poss = LRC_array['l'].copy()
        start_weights = np.ascontiguousarray(LRC_array['c'],
                                             dtype="f4")
    else:
        start_indices = np.argsort(LRC_array['l'])
        start_poss = LRC_array['l'][start_indices]
        start_weights = LRC_array['c'][start_indices].astype("f4",
                                                             copy=False)

    indices = np.argsort(LRC_array['r'])
    end_poss = LRC_array['r'][indices]
    end_weights = LRC_array['c'][indices].astype("f4", copy=False)
    ret = _pileup_sorted_weighted_as_list(start_poss,
                                          start_weights,
                                          end_poss,
                                          end_weights,
                                          scale_factor,
                                          baseline_value)
    clean_up_ndarray(start_poss)
    clean_up_ndarray(start_weights)
    clean_up_ndarray(end_poss)
    clean_up_ndarray(end_weights)
    return ret


@cython.ccall
def pileup_from_LRC_centers_as_list(LRC_array: cnp.ndarray,
                                    d: cython.long,
                                    scale_factor: cython.float = 1.0,
                                    baseline_value: cython.float = 0.0) -> list:
    """Pile up count-weighted intervals centered on left and right ends."""
    half_d: cython.long = d // 2
    l: cython.long = LRC_array.shape[0]
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray
    weights: cnp.ndarray
    start_weights: cnp.ndarray
    end_weights: cnp.ndarray
    indices: cnp.ndarray
    ret: list

    start_poss = np.concatenate((LRC_array['l'] - half_d,
                                 LRC_array['r'] - half_d))
    end_poss = start_poss + d
    weights = np.concatenate((LRC_array['c'], LRC_array['c'])).astype("f4",
                                                                     copy=False)

    indices = np.argsort(start_poss)
    start_poss = start_poss[indices]
    start_weights = weights[indices]

    indices = np.argsort(end_poss)
    end_poss = end_poss[indices]
    end_weights = weights[indices]

    ret = _pileup_sorted_weighted_as_list(start_poss,
                                          start_weights,
                                          end_poss,
                                          end_weights,
                                          scale_factor,
                                          baseline_value)
    clean_up_ndarray(start_poss)
    clean_up_ndarray(start_weights)
    clean_up_ndarray(end_poss)
    clean_up_ndarray(end_weights)
    clean_up_ndarray(weights)
    return ret


@cython.ccall
def over_two_pv_array(pv_array1: list,
                      pv_array2: list,
                      func: str = "max") -> list:
    """Merge two legacy [p, v] arrays with a pointwise reducer."""
    l1: cython.long
    l2: cython.long
    i1: cython.long = 0
    i2: cython.long = 0
    I: cython.long = 0
    value: cython.float
    a1_pos: cnp.ndarray
    a2_pos: cnp.ndarray
    ret_pos: cnp.ndarray
    a1_v: cnp.ndarray
    a2_v: cnp.ndarray
    ret_v: cnp.ndarray
    a1_pos_ptr: cython.pointer(cython.int)
    a2_pos_ptr: cython.pointer(cython.int)
    ret_pos_ptr: cython.pointer(cython.int)
    a1_v_ptr: cython.pointer(cython.float)
    a2_v_ptr: cython.pointer(cython.float)
    ret_v_ptr: cython.pointer(cython.float)

    [a1_pos, a1_v] = pv_array1
    [a2_pos, a2_v] = pv_array2
    a1_pos = np.ascontiguousarray(a1_pos)
    a1_v = np.ascontiguousarray(a1_v, dtype="f4")
    a2_pos = np.ascontiguousarray(a2_pos)
    a2_v = np.ascontiguousarray(a2_v, dtype="f4")
    ret_pos = np.zeros(a1_pos.shape[0] + a2_pos.shape[0], dtype="i4")
    ret_v = np.zeros(a1_pos.shape[0] + a2_pos.shape[0], dtype="f4")

    a1_pos_ptr = cython.cast(cython.pointer(cython.int), a1_pos.data)
    a1_v_ptr = cython.cast(cython.pointer(cython.float), a1_v.data)
    a2_pos_ptr = cython.cast(cython.pointer(cython.int), a2_pos.data)
    a2_v_ptr = cython.cast(cython.pointer(cython.float), a2_v.data)
    ret_pos_ptr = cython.cast(cython.pointer(cython.int), ret_pos.data)
    ret_v_ptr = cython.cast(cython.pointer(cython.float), ret_v.data)

    l1 = a1_pos.shape[0]
    l2 = a2_pos.shape[0]

    if func not in ("max", "min", "mean"):
        raise Exception("Invalid function")

    while i1 < l1 and i2 < l2:
        if func == "max":
            value = a1_v_ptr[0] if a1_v_ptr[0] > a2_v_ptr[0] else a2_v_ptr[0]
        elif func == "min":
            value = a1_v_ptr[0] if a1_v_ptr[0] < a2_v_ptr[0] else a2_v_ptr[0]
        else:
            value = (a1_v_ptr[0] + a2_v_ptr[0]) / 2.0

        ret_v_ptr[0] = value
        I += 1
        if a1_pos_ptr[0] < a2_pos_ptr[0]:
            ret_pos_ptr[0] = a1_pos_ptr[0]
            ret_pos_ptr += 1
            ret_v_ptr += 1
            a1_pos_ptr += 1
            a1_v_ptr += 1
            i1 += 1
        elif a1_pos_ptr[0] > a2_pos_ptr[0]:
            ret_pos_ptr[0] = a2_pos_ptr[0]
            ret_pos_ptr += 1
            ret_v_ptr += 1
            a2_pos_ptr += 1
            a2_v_ptr += 1
            i2 += 1
        else:
            ret_pos_ptr[0] = a1_pos_ptr[0]
            ret_pos_ptr += 1
            ret_v_ptr += 1
            a1_pos_ptr += 1
            a1_v_ptr += 1
            i1 += 1
            a2_pos_ptr += 1
            a2_v_ptr += 1
            i2 += 1

    ret_pos.resize(I, refcheck=False)
    ret_v.resize(I, refcheck=False)
    return [ret_pos, ret_v]


@cython.ccall
def naive_quick_pileup(sorted_poss: cnp.ndarray, extension: int) -> list:
    """Simple pileup by extending each sorted tag symmetrically."""
    start_poss: cnp.ndarray
    end_poss: cnp.ndarray
    ret: list

    if sorted_poss.shape[0] == 0:
        raise Exception("length is 0")

    start_poss = sorted_poss - extension
    start_poss[start_poss < 0] = 0
    end_poss = sorted_poss + extension
    ret = _pileup_sorted_unit_as_list(start_poss, end_poss, 1.0, 0.0)
    clean_up_ndarray(start_poss)
    clean_up_ndarray(end_poss)
    return ret


@cython.cfunc
def __close_peak(peak_content,
                 peaks,
                 max_v: cython.float,
                 min_length: cython.int):
    """Internal function to find the summit and height."""
    tsummit: list = []
    summit: cython.int = 0
    summit_value: cython.float = 0
    tstart: cython.int
    tend: cython.int
    tvalue: cython.float

    for (tstart, tend, tvalue) in peak_content:
        if not summit_value or summit_value < tvalue:
            tsummit = [int((tend+tstart)/2),]
            summit_value = tvalue
        elif summit_value == tvalue:
            tsummit.append(int((tend+tstart)/2))
    summit = tsummit[int((len(tsummit)+1)/2)-1]
    if summit_value < max_v:
        peaks.append((summit, summit_value))
    return


@cython.ccall
def naive_call_peaks(pv_array: list, min_v: cython.float,
                     max_v: cython.float = 1e30,
                     max_gap: cython.int = 50,
                     min_length: cython.int = 200):
    """Identify peak summits from a legacy [p, v] pileup array."""
    pre_p: cython.int
    p: cython.int
    i: cython.int
    x: cython.long
    v: cython.double
    peak_content: list
    ret_peaks: list = []

    peak_content = []
    (ps, vs) = pv_array
    psn = iter(ps).__next__
    vsn = iter(vs).__next__
    x = 0
    pre_p = 0
    while True:
        try:
            p = psn()
            v = vsn()
        except Exception:
            break
        x += 1
        if v > min_v:
            peak_content = [(pre_p, p, v),]
            pre_p = p
            break
        else:
            pre_p = p

    for i in range(x, len(ps)):
        p = psn()
        v = vsn()
        if v <= min_v:
            pre_p = p
            continue
        if pre_p - peak_content[-1][1] <= max_gap:
            peak_content.append((pre_p, p, v))
        else:
            if peak_content[-1][1] - peak_content[0][0] >= min_length:
                __close_peak(peak_content, ret_peaks, max_v, min_length)
            peak_content = [(pre_p, p, v),]
        pre_p = p

    if peak_content:
        if peak_content[-1][1] - peak_content[0][0] >= min_length:
            __close_peak(peak_content, ret_peaks, max_v, min_length)
    return ret_peaks


@cython.ccall
def pileup_and_write_se(trackI,
                        output_filename: bytes,
                        d: cython.int,
                        scale_factor: cython.float,
                        baseline_value: cython.float = 0.0,
                        directional: cython.bint = True,
                        halfextension: cython.bint = True):
    """Pile up a single-end track and write a bedGraph file."""
    five_shift: cython.long
    three_shift: cython.long
    rlength: cython.long
    chrom: bytes
    plus_tags: cnp.ndarray
    minus_tags: cnp.ndarray
    chrlengths: dict = trackI.get_rlengths()
    pv: cnp.ndarray
    fh: cython.pointer(FILE)

    if directional:
        if halfextension:
            five_shift = d//-4
            three_shift = d*3//4
        else:
            five_shift = 0
            three_shift = d
    else:
        if halfextension:
            five_shift = d//4
            three_shift = five_shift
        else:
            five_shift = d//2
            three_shift = d - five_shift

    fh = fopen(output_filename, b"w")
    if fh == cython.NULL:
        raise OSError("Unable to open bedGraph output file")
    fclose(fh)

    for chrom in list(chrlengths.keys()):
        (plus_tags, minus_tags) = trackI.get_locations_by_chr(chrom)
        rlength = cython.cast(cython.long, chrlengths[chrom])
        pv = _pileup_from_PN_shifted(plus_tags,
                                     minus_tags,
                                     five_shift,
                                     three_shift,
                                     rlength)
        _write_pv_to_bedGraph(pv,
                              chrom,
                              output_filename,
                              scale_factor,
                              baseline_value)
        clean_up_ndarray(pv)
    return


@cython.ccall
def pileup_and_write_pe(petrackI,
                        output_filename: bytes,
                        scale_factor: cython.float = 1.0,
                        baseline_value: cython.float = 0.0):
    """Pile up a paired-end track and write a bedGraph file."""
    chrom: bytes
    locs: cnp.ndarray
    pv: cnp.ndarray
    chrlengths: dict = petrackI.get_rlengths()
    fh: cython.pointer(FILE)

    fh = fopen(output_filename, b"w")
    if fh == cython.NULL:
        raise OSError("Unable to open bedGraph output file")
    fclose(fh)

    for chrom in sorted(chrlengths.keys()):
        locs = petrackI.get_locations_by_chr(chrom)
        if locs.dtype.names is not None and "c" in locs.dtype.names:
            pv = pileup_from_LRC(locs)
        else:
            pv = pileup_from_LR(locs)
        _write_pv_to_bedGraph(pv,
                              chrom,
                              output_filename,
                              scale_factor,
                              baseline_value)
        clean_up_ndarray(pv)
    return
