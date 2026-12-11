cimport cython

import numpy as np
import pandas as pd

from libc.stdint cimport uint64_t, uint32_t
from libc.stdlib cimport atof, atoi, free, malloc, realloc
from libc.string cimport memchr, memcmp, memcpy, memset


# (column name, start, width) in the order used by the scanner below
TEXT_FIELDS = (
    ('atom_name', 12, 4),
    ('alt_loc', 16, 1),
    ('residue_name', 17, 3),
    ('chain_id', 21, 1),
    ('insertion', 26, 1),
    ('element_symbol', 76, 2),
    ('charge', 78, 2),
)

COLUMNS = ('record_name', 'atom_number', 'atom_name', 'alt_loc', 'residue_name', 'chain_id',
           'residue_number', 'insertion', 'x_coord', 'y_coord', 'z_coord', 'occupancy',
           'b_factor', 'element_symbol', 'charge', 'model_idx')


cdef inline uint32_t _field_key(const char *line, Py_ssize_t n, int start, int width) noexcept nogil:
    # Pack columns [start, start + width) into an int; columns past the end of a short line count as blank
    cdef uint32_t key = 0
    cdef int i
    for i in range(width):
        key = (key << 8) | (<unsigned char> line[start + i] if start + i < n else 32)
    return key


cdef double[19] _POW10 = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12,
                          1e13, 1e14, 1e15, 1e16, 1e17, 1e18]


@cython.cdivision(True)
cdef inline double _field_float(const char *line, Py_ssize_t n, int start, int width) noexcept nogil:
    # Fast path for PDB's fixed-point "  -12.345"; anything else (exponents, junk) falls back to atof.
    # mantissa / 10**k divides two exactly representable doubles, so it rounds the same as atof.
    cdef char buf[16]
    cdef int w = min(width, max(0, n - start))
    cdef int i = 0
    cdef int n_digits = 0
    cdef int n_frac = 0
    cdef bint neg = False
    cdef bint dot = False
    cdef long long mantissa = 0
    cdef char c
    # Standard PDB fields use 8.3 for coordinates and 6.2 for occupancy and B-factor.
    cdef int dotpos = 3 if width == 6 else 4
    cdef int digit, val = 0
    cdef bint leading = True
    if w == width and line[start + dotpos] == c'.':
        for i in range(width):
            if i == dotpos:
                continue
            digit = line[start + i] - c'0'
            if <unsigned int>digit <= 9:
                val = val * 10 + digit
                leading = False
            elif leading and i < dotpos - 1 and line[start + i] == c' ':
                continue
            elif leading and i < dotpos - 1 and line[start + i] == c'-':
                neg = True
                leading = False
            else:
                break
        else:
            return (-<double>val if neg else <double>val) / (100. if width == 6 else 1000.)
        i = 0
        neg = False
    while i < w and line[start + i] == c' ':
        i += 1
    if i < w and (line[start + i] == c'-' or line[start + i] == c'+'):
        neg = line[start + i] == c'-'
        i += 1
    while i < w:
        c = line[start + i]
        if c'0' <= c <= c'9':
            mantissa = mantissa * 10 + (c - c'0')
            n_digits += 1
            n_frac += dot
        elif c == c'.' and not dot:
            dot = True
        else:
            break
        i += 1
    while i < w and line[start + i] == c' ':
        i += 1
    if i == w and 0 < n_digits <= 18:
        return -(mantissa / _POW10[n_frac]) if neg else mantissa / _POW10[n_frac]
    if w == 0:
        return 0.0
    memcpy(buf, line + start, w)
    buf[w] = 0
    return atof(buf)


cdef inline int _field_int(const char *line, Py_ssize_t n, int start, int width) noexcept nogil:
    cdef char buf[16]
    cdef int w = min(width, max(0, n - start))
    cdef int i, digit, value = 0
    cdef bint leading = True
    for i in range(w):
        digit = line[start + i] - c'0'
        if <unsigned int>digit > 9:
            if line[start + i] == c' ' and leading:
                continue
            memcpy(buf, line + start, w)
            buf[w] = 0
            return atoi(buf)
        leading = False
        value = value * 10 + digit
    return value


cdef inline Py_ssize_t _slot(uint64_t key, Py_ssize_t mask) noexcept nogil:
    return <Py_ssize_t> ((key * <uint64_t> 0x9E3779B97F4A7C15) >> 32) & mask


cdef object _expand(list values, object codes, object text_dtype):
    # Infer the pandas string type once, then gather directly from the small dictionary.
    if text_dtype is not None:
        return pd.array(values, dtype=text_dtype).take(codes)
    return np.array(values, dtype=object)[codes]


@cython.boundscheck(False)
@cython.wraparound(False)
cdef object _decode_column(uint32_t[::1] keys, int width, object text_dtype):
    cdef Py_ssize_t n_atoms = keys.shape[0]
    # Text columns have few distinct values: map each raw key to a code with a C open-addressing
    # table (slot_code -1 = empty), then decode + strip only the distinct keys
    codes = np.empty(n_atoms, dtype=np.intp)
    cdef Py_ssize_t[::1] cv = codes
    cdef Py_ssize_t capacity = 256
    cdef Py_ssize_t mask, s, code
    cdef Py_ssize_t i = 0
    cdef Py_ssize_t n_unique = 0
    cdef uint64_t key
    cdef uint64_t *unique_keys = NULL
    cdef uint64_t *grown_keys
    cdef Py_ssize_t *slot_code = NULL
    cdef int j
    cdef char raw[8]
    try:
        while True:
            # (Re)build an empty table at the current capacity and re-insert the keys seen so far
            free(slot_code)
            slot_code = <Py_ssize_t *> malloc(capacity * sizeof(Py_ssize_t))
            if slot_code == NULL:
                raise MemoryError()
            grown_keys = <uint64_t *> realloc(unique_keys, (capacity // 2) * sizeof(uint64_t))
            if grown_keys == NULL:
                raise MemoryError()
            unique_keys = grown_keys
            mask = capacity - 1
            memset(slot_code, 0xFF, capacity * sizeof(Py_ssize_t))
            for code in range(n_unique):
                s = _slot(unique_keys[code], mask)
                while slot_code[s] != -1:
                    s = (s + 1) & mask
                slot_code[s] = code

            with nogil:
                while i < n_atoms:
                    key = keys[i]
                    s = _slot(key, mask)
                    while slot_code[s] != -1 and unique_keys[slot_code[s]] != key:
                        s = (s + 1) & mask
                    if slot_code[s] == -1:
                        if n_unique * 2 >= capacity:
                            break  # keep load <= 1/2: grow, then resume at atom i
                        slot_code[s] = n_unique
                        unique_keys[n_unique] = key
                        n_unique += 1
                    cv[i] = slot_code[s]
                    i += 1
            if i == n_atoms:
                break
            capacity *= 2

        values = []
        for code in range(n_unique):
            for j in range(width):
                raw[j] = <char> (unique_keys[code] >> (8 * (width - 1 - j)))
            values.append(raw[:width].decode('utf-8', errors='replace').strip())
    finally:
        free(slot_code)
        free(unique_keys)
    return _expand(values, codes, text_dtype)


cdef inline bint _is_atom(const char *line, Py_ssize_t n) noexcept nogil:
    return (n >= 4 and memcmp(line, b"ATOM", 4) == 0) or (n >= 6 and memcmp(line, b"HETATM", 6) == 0)


cdef Py_ssize_t _count_atoms(const char *line, const char *end, Py_ssize_t limit) noexcept nogil:
    cdef const char *nl
    cdef Py_ssize_t count = 0
    while line < end and (limit < 0 or count < limit):
        nl = <const char *> memchr(line, b'\n', end - line)
        if _is_atom(line, (nl if nl != NULL else end) - line):
            count += 1
        line = nl + 1 if nl != NULL else end
    return count


@cython.boundscheck(False)
@cython.wraparound(False)
cdef object _parse(const char *buf, Py_ssize_t size, Py_ssize_t max_atoms, bint df):
    cdef const char *line = buf
    cdef const char *end = buf + size
    cdef const char *nl
    cdef Py_ssize_t n
    cdef Py_ssize_t n_atoms, i = 0
    cdef int n_model = 1
    cdef int f
    cdef float[::1] xv, yv, zv, ov, bv
    cdef int[::1] anv, rnv, mv
    cdef unsigned char[::1] hv

    # Count first so the scanner can write into the final arrays without reallocating.
    with nogil:
        n_atoms = _count_atoms(buf, end, max_atoms)
    cdef uint32_t[:, ::1] keys = np.empty((7, n_atoms), dtype=np.uint32)
    x_coords = np.empty(n_atoms, dtype=np.float32)
    y_coords = np.empty(n_atoms, dtype=np.float32)
    z_coords = np.empty(n_atoms, dtype=np.float32)
    occupancies = np.empty(n_atoms, dtype=np.float32)
    b_factors = np.empty(n_atoms, dtype=np.float32)
    atom_number = np.empty(n_atoms, dtype=np.int32)
    residue_number = np.empty(n_atoms, dtype=np.int32)
    model_idx = np.empty(n_atoms, dtype=np.int32)

    xv, yv, zv, ov, bv = x_coords, y_coords, z_coords, occupancies, b_factors
    anv, rnv, mv = atom_number, residue_number, model_idx
    hetatm = np.empty(n_atoms, dtype=np.uint8)
    hv = hetatm

    with nogil:
        while line < end and i < n_atoms:
            nl = <const char *> memchr(line, b'\n', end - line)
            n = (nl if nl != NULL else end) - line
            if n > 0 and line[n - 1] == b'\r':
                n -= 1

            if _is_atom(line, n):
                hv[i] = line[0] == b'H'
                anv[i] = _field_int(line, n, 6, 5)
                rnv[i] = _field_int(line, n, 22, 4)
                xv[i] = _field_float(line, n, 30, 8)
                yv[i] = _field_float(line, n, 38, 8)
                zv[i] = _field_float(line, n, 46, 8)
                ov[i] = _field_float(line, n, 54, 6)
                bv[i] = _field_float(line, n, 60, 6)
                keys[0, i] = _field_key(line, n, 12, 4)
                keys[1, i] = _field_key(line, n, 16, 1)
                keys[2, i] = _field_key(line, n, 17, 3)
                keys[3, i] = _field_key(line, n, 21, 1)
                keys[4, i] = _field_key(line, n, 26, 1)
                keys[5, i] = _field_key(line, n, 76, 2)
                keys[6, i] = _field_key(line, n, 78, 2)
                mv[i] = n_model
                i += 1
            elif n >= 6 and memcmp(line, b"ENDMDL", 6) == 0:
                n_model += 1

            line = nl + 1 if nl != NULL else end

    records = ['ATOM', 'HETATM']
    text_dtype = None
    if df and n_atoms:
        text_dtype = pd.Series(records).dtype
        if text_dtype == object:
            text_dtype = None
    result = {
        'record_name': _expand(records, hetatm, text_dtype),
        'atom_number': atom_number,
        'residue_number': residue_number,
        'x_coord': x_coords,
        'y_coord': y_coords,
        'z_coord': z_coords,
        'occupancy': occupancies,
        'b_factor': b_factors,
        'model_idx': model_idx,
    }
    for f, (name, _, width) in enumerate(TEXT_FIELDS):
        result[name] = _decode_column(keys[f], width, text_dtype)
    result = {k: result[k] for k in COLUMNS}
    return pd.DataFrame(result, copy=False) if df else result


# max_atoms < 0 means no limit
def parse_pdb_file(filename, Py_ssize_t max_atoms=-1, *, bint df=False) -> object:
    with open(filename, 'rb') as f:
        data = f.read()
    return parse_pdb_bytes(data, max_atoms, df=df)


def parse_pdb_string(str input_str, Py_ssize_t max_atoms=-1, *, bint df=False) -> object:
    return parse_pdb_bytes(input_str.encode('utf-8'), max_atoms, df=df)


def parse_pdb_bytes(bytes data, Py_ssize_t max_atoms=-1, *, bint df=False) -> object:
    return _parse(data, len(data), max_atoms, df)
