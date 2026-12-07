"""Read native ED2 checkpoint records for the small-system audit tools.

The production reader validates the metadata against the current basis.  This
independent test reader validates record boundaries, the supported format and
metadata shapes, and returns the actual coefficient payload.  It accepts both
legacy single-record colex checkpoints and both per-vector basis formats
(V1 int32 ranks, V2 int64 ranks, and bounded-record V3).
Only native-endian LP64 data with four- or eight-byte record markers are used
by these small GNU/Intel fixtures; split Fortran subrecords are not accepted.
"""
import math
import struct
import sys


BASIS_TAGS = {b'ED2_WAVEFUNCTION_BASIS_V1': (1, 4, 'i'),
              b'ED2_WAVEFUNCTION_BASIS_V2': (2, 8, 'q')}


def _records(data, marker_size):
    records, offset = [], 0
    while offset < len(data):
        if len(data) - offset < 2 * marker_size:
            raise ValueError('Truncated Fortran sequential record markers')
        size = int.from_bytes(data[offset:offset + marker_size],
                              sys.byteorder, signed=True)
        if size < 0:
            raise ValueError('Split Fortran subrecords are outside this audit format')
        start, end = offset + marker_size, offset + marker_size + size
        if end + marker_size > len(data):
            raise ValueError('Truncated Fortran sequential record payload')
        trailing = int.from_bytes(data[end:end + marker_size],
                                  sys.byteorder, signed=True)
        if trailing != size:
            raise ValueError('Fortran sequential record markers disagree')
        records.append((start, end))
        offset = end + marker_size
    if not records:
        raise ValueError('Empty checkpoint')
    return records


def _layout(data, dimension, marker_size):
    records = _records(data, marker_size)
    payloads = [data[start:end] for start, end in records]
    header = payloads[0]
    tag = header[:32].rstrip(b' ')
    if tag == b'ED2_WAVEFUNCTION_BASIS_V3':
        return _layout_v3(data, dimension, marker_size, records, payloads)
    tagged = tag in BASIS_TAGS
    if tagged:
        if len(header) != 52 or len(records) != 7:
            raise ValueError('Expected six basis metadata records and one coefficient record')
        convention = header[32:48].rstrip(b' ')
        if convention not in (b'colex-v1', b'lex-v1'):
            raise ValueError('Unknown wavefunction representative convention')
        version, rank_bytes, rank_code = BASIS_TAGS[tag]
        if struct.unpack('=i', header[48:])[0] != version:
            raise ValueError('Wavefunction basis tag and record version disagree')
        if len(payloads[1]) != 16:
            raise ValueError('Invalid basis dimension record')
        nsites, lo, hi, saved_dimension = struct.unpack('=4i', payloads[1])
        if nsites <= 0 or not 0 <= lo <= hi or saved_dimension != dimension:
            raise ValueError('Wavefunction basis dimensions do not match the audit fixture')
        expected_sizes = (48, 12 * nsites, 24 * (nsites + 1),
                          (rank_bytes + 8) * dimension)
        if tuple(map(len, payloads[2:6])) != expected_sizes:
            raise ValueError('Invalid sector, spin, generator or representative metadata record')
        sectors = struct.unpack('=12i', payloads[2])
        if any(period <= 0 for period in sectors[:6]):
            raise ValueError('Invalid symmetry period in checkpoint metadata')
        caps = struct.unpack(f'={nsites}i', payloads[3][:4 * nsites])
        spins = struct.unpack(f'={nsites}d', payloads[3][4 * nsites:])
        ranks = struct.unpack(f'={dimension}{rank_code}', payloads[5][:rank_bytes * dimension])
        norms = struct.unpack(f'={dimension}d', payloads[5][rank_bytes * dimension:])
        if any(cap < 0 for cap in caps) or not all(math.isfinite(s) and s >= 0 for s in spins):
            raise ValueError('Invalid local spin basis in checkpoint metadata')
        if not all(math.isfinite(norm) and norm > 0 for norm in norms):
            raise ValueError('Invalid basis normalization in checkpoint metadata')
        if any(rank <= 0 for rank in ranks) or any(a >= b for a, b in zip(ranks, ranks[1:])):
            raise ValueError('Representative ranks must be positive and strictly increasing')
        format_name = f'basis-v{version}'
        convention = convention.decode('ascii')
    else:
        # In particular, a damaged 52-byte new header cannot be confused with
        # legacy one- or two-dimensional complex vectors (16 or 32 bytes).
        if tag.startswith(b'ED2_WAVEFUNCTION_BASIS_') or len(records) != 1:
            raise ValueError('Unknown checkpoint header or extra legacy records')
        format_name, convention = 'legacy', 'colex-v1'
    start, end = records[-1]
    if end - start != dimension * 16:
        raise ValueError('Wavefunction coefficient record has the wrong dimension')
    values = struct.unpack(f'={2 * dimension}d', data[start:end])
    if not all(math.isfinite(value) for value in values):
        raise ValueError('Wavefunction contains a nonfinite coefficient')
    return dict(marker_size=marker_size, payload_offset=start,
                payload_size=end - start, format=format_name,
                convention=convention)


def _layout_v3(data, dimension, marker_size, records, payloads):
    """Independent small-fixture V3 reader; caller owns complete file bytes."""
    header = payloads[0]
    if len(header) != 52 or struct.unpack('=i', header[48:])[0] != 3:
        raise ValueError('Wavefunction basis tag and record version disagree')
    convention = header[32:48].rstrip(b' ')
    if convention not in (b'colex-v1', b'lex-v1'):
        raise ValueError('Unknown wavefunction representative convention')
    if len(payloads) < 9 or len(payloads[1]) != 16 or len(payloads[5]) != 4:
        raise ValueError('Invalid V3 metadata shape')
    nsites, lo, hi, saved_dimension = struct.unpack('=4i', payloads[1])
    if nsites < 1 or not 0 <= lo <= hi or saved_dimension != dimension:
        raise ValueError('Wavefunction basis dimensions do not match the audit fixture')
    if tuple(map(len, payloads[2:5])) != (48, 12 * nsites, 24 * (nsites + 1)):
        raise ValueError('Invalid V3 sector, spin or generator record')
    sectors = struct.unpack('=12i', payloads[2])
    if any(period < 1 for period in sectors[:6]):
        raise ValueError('Invalid V3 symmetry period')
    caps = struct.unpack('={}i'.format(nsites), payloads[3][:4 * nsites])
    spins = struct.unpack('={}d'.format(nsites), payloads[3][4 * nsites:])
    if any(cap < 0 for cap in caps) or not all(math.isfinite(x) and x >= 0 for x in spins):
        raise ValueError('Invalid V3 spin basis')
    chunk, = struct.unpack('=i', payloads[5])
    if not 1 <= chunk <= 65536:
        raise ValueError('Invalid V3 chunk size')
    chunks = (dimension + chunk - 1) // chunk
    if len(records) != 7 + 2 * chunks:
        raise ValueError('Invalid V3 record count')
    previous = 0
    ranges = []
    for block, first in enumerate(range(1, dimension + 1, chunk)):
        last = min(first + chunk - 1, dimension)
        count = last - first + 1
        basis = payloads[6 + block]
        vector = payloads[6 + chunks + block]
        if len(basis) != 16 + 16 * count or len(vector) != 16 + 16 * count:
            raise ValueError('Invalid V3 chunk length')
        if struct.unpack('=2q', basis[:16]) != (first, last):
            raise ValueError('V3 representative chunk order mismatch')
        if struct.unpack('=2q', vector[:16]) != (first, last):
            raise ValueError('V3 vector chunk order mismatch')
        ranks = struct.unpack('={}q'.format(count), basis[16:16 + 8 * count])
        norms = struct.unpack('={}d'.format(count), basis[16 + 8 * count:])
        for rank in ranks:
            if rank <= previous:
                raise ValueError('V3 representative ranks are not increasing')
            previous = rank
        if not all(math.isfinite(x) and x > 0 for x in norms):
            raise ValueError('Invalid V3 normalization')
        values = struct.unpack('={}d'.format(2 * count), vector[16:])
        if not all(math.isfinite(x) for x in values):
            raise ValueError('Nonfinite V3 wavefunction coefficient')
        start, end = records[6 + chunks + block]
        ranges.append((start + 16, end))
    if payloads[-1] != b'ED2_WAVEFUNCTION_END_V3'.ljust(32):
        raise ValueError('Invalid V3 completion marker')
    return dict(marker_size=marker_size, payload_offset=ranges[0][0],
                payload_size=16 * dimension, payload_ranges=ranges,
                format='basis-v3', convention=convention.decode('ascii'))


def checkpoint_layout(data, dimension):
    """Locate and validate a finite complex vector in a native checkpoint."""
    if dimension < 1:
        raise ValueError('The audit checkpoint dimension must be positive')
    errors = []
    for marker_size in (4, 8):
        try:
            return _layout(data, dimension, marker_size)
        except (ValueError, struct.error) as error:
            errors.append(f'{marker_size}-byte markers: {error}')
    raise AssertionError('Unrecognized native checkpoint record layout; ' + '; '.join(errors))


def checkpoint_payload(data, dimension):
    """Return the validated coefficient bytes, excluding all metadata."""
    layout = checkpoint_layout(data, dimension)
    if 'payload_ranges' in layout:
        return b''.join(data[start:end] for start, end in layout['payload_ranges'])
    start = layout['payload_offset']
    return data[start:start + layout['payload_size']]
