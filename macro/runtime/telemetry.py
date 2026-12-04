"""Compact Stage 4A telemetry from the frozen native engine."""
import ctypes as ct
import hashlib
import math
import os
from pathlib import Path
import re
import struct
import time

from .records import canonical, digest, put, require, sync
from .engine import D, P, Z, bound


GAPS = 6
MAP_SIDE = 64
MAP_CELL = struct.Struct('<6d')
REFERENCE_V = 1900.0
SUMMARY_CAP = 1_000_000
STRIP_FIELDS = tuple('strip_face%d_x%d_mV' % (face, i)
                     for face in (0, 13) for i in range(9))
CHARGE_FIELDS = tuple('floating_%d_C' % i for i in range(5)) + (
    'contact_left_face0_C', 'contact_left_face13_C',
    'contact_right_face0_C', 'contact_right_face13_C')
GAP_FIELDS = tuple('g%d_%s_from1900_mV' % (gap, stat)
                   for gap in range(1, GAPS + 1)
                   for stat in ('mean', 'rms', 'min', 'max'))
FIELDS = ('end_ms', 'bin_mips', 'cumulative_mips', 'ood_count', 'wall_ms') + (
    GAP_FIELDS + STRIP_FIELDS + CHARGE_FIELDS)


def _mV(voltage):
    return str(int(round(1000.0 * voltage)))


def _compact(value, digits, exponent_offset=0):
    """Decimal scientific notation with bounded precision and no redundant zeroes."""
    require(math.isfinite(value), 'nonfinite Stage 4A telemetry scalar')
    if value == 0:
        return '0'
    mantissa, exponent = ('%.*e' % (digits - 1, value)).split('e')
    mantissa = mantissa.replace('.', '').rstrip('0')
    exponent = int(exponent) + exponent_offset - len(mantissa.lstrip('-')) + 1
    return mantissa + 'e' + str(exponent) if exponent else mantissa


def _strip_mV(voltage):
    if abs(voltage) < 999.9995:
        return _mV(voltage)
    return _compact(voltage, 2, exponent_offset=3)


def _pin(path, body):
    put(path, body)
    return {'path': str(path), 'bytes': len(body), 'sha256': digest(body)}


class Telemetry:
    def __init__(self, run_dir, lib, engine, spec, started_mono):
        self.root = Path(run_dir)
        require(self.root.is_absolute() and self.root.resolve() == self.root and self.root.is_dir(),
                'telemetry requires a real absolute run directory')
        require(spec.base_gap == REFERENCE_V and spec.contact in (1, 2),
                'unexpected Stage 4A gap reference or strip contact kind')
        self.engine = engine
        self.started_mono = started_mono
        self.lx = spec.lx
        self.lz = spec.lz
        self.query = bound(lib, 'query', ct.c_int, P, D, D, ct.POINTER(D))
        self.strip = bound(lib, 'strip_profile', ct.c_int, P, ct.POINTER(D))
        self.charges = bound(lib, 'charges', ct.c_int, P, ct.POINTER(D), ct.POINTER(D), Z)
        contact_count = bound(lib, 'contact_count', ct.c_int, P)(engine.handle)
        require(contact_count == 2 * spec.contact * spec.nz, 'unexpected native strip charge row count')
        self.strip_values = (D * 18)()
        self.floating = (D * 5)()
        self.contact = (D * contact_count)()
        self.contacts_per_mode = 2 * spec.contact
        self.maps = []
        self.map_metadata = []
        self.labels = set()
        self.maps_dir = self.root / 'maps'
        self.maps_dir.mkdir()
        self.rows = 0
        self.events = 0
        self.ood = 0
        self._reset_bin()
        self.summary = self.root / 'summary_1ms.csv'
        self.log = self.summary.open('xb')
        self.csv_hash = hashlib.sha256()
        self.csv_size = 0
        self._append(FIELDS)
        self.metadata = _pin(self.root / 'summary_1ms_schema.json', canonical({
            'schema': 'P2C_STAGE4A_SUMMARY_1MS',
            'filename': self.summary.name,
            'columns': list(FIELDS),
            'bin_definition': 'left-closed right-open [end_ms-1, end_ms) except final endpoint may be inclusive',
            'gap_voltage': 'native six-gap pre-birth per-MIP field; each displayed value is integer mV '
                           'relative to 1900 V. RMS is sqrt(mean(V^2)); blank for empty bins.',
            'strip_voltage': 'native committed outer graphite perturbation, integer mV below 1000 V in '
                             'magnitude, two significant digits otherwise; ordered by face then x.',
            'strip_z_m': 0.5 * self.lz,
            'strip_x_m': [self.lx * i / 8 for i in range(9)],
            'charge': 'signed cumulative native charge in C, rounded to four significant digits. '
                      'Floating follows the native five invariant order. Contact totals use the nz=0 '
                      'longitudinal mode only, ordered left/right then face 0/13. Higher modes have '
                      'zero longitudinal integral. Blank right contacts in single-edge runs.',
            'wall_ms': 'monotonic elapsed milliseconds including orchestration and telemetry',
            'ood_count': 'cumulative admission failures; first failure hard-stops',
            'csv_byte_limit_exclusive': SUMMARY_CAP,
        }))
        sync(self.root)

    def _reset_bin(self):
        self.count = 0
        self.sums = [0.] * GAPS
        self.squares = [0.] * GAPS
        self.minima = [math.inf] * GAPS
        self.maxima = [-math.inf] * GAPS

    def event(self, voltages):
        v0, v1, v2, v3, v4, v5 = voltages
        if not (1000.0 <= v0 <= 2100.0 and 1000.0 <= v1 <= 2100.0
                and 1000.0 <= v2 <= 2100.0 and 1000.0 <= v3 <= 2100.0
                and 1000.0 <= v4 <= 2100.0 and 1000.0 <= v5 <= 2100.0):
            self.note_ood()
            raise ValueError('Stage 4A telemetry received an out-of-domain native voltage')
        sums, squares, minima, maxima = self.sums, self.squares, self.minima, self.maxima
        for gap, voltage in enumerate((v0, v1, v2, v3, v4, v5)):
            offset = voltage - REFERENCE_V
            sums[gap] += offset
            squares[gap] += offset * offset
            if voltage < minima[gap]:
                minima[gap] = voltage
            if voltage > maxima[gap]:
                maxima[gap] = voltage
        self.count += 1
        self.events += 1

    def note_ood(self):
        self.ood += 1

    def _check_position(self, time_s):
        stats = self.engine.stats()
        actual = stats['time_s']
        require(abs(actual - time_s) <= 8e-16 * max(1.0, abs(time_s))
                and stats['events'] == self.events,
                'telemetry cursor or native time differs from the requested aligned horizon')
        return actual

    def _append(self, fields):
        row = (','.join(fields) + '\n').encode('ascii')
        require(self.csv_size + len(row) < SUMMARY_CAP, 'Stage 4A 1 ms summary exceeds one decimal MB')
        require(self.log.write(row) == len(row), 'short Stage 4A telemetry write')
        self.csv_hash.update(row)
        self.csv_size += len(row)

    def close_bin(self, end_ms):
        require(end_ms == self.rows + 1 and end_ms <= 2000, 'unexpected Stage 4A 1 ms bin index')
        self._check_position(end_ms / 1000.0)
        self.engine.status(self.strip(self.engine.handle, self.strip_values))
        self.engine.status(self.charges(self.engine.handle, self.floating,
                                       self.contact, len(self.contact)))
        gap_fields = []
        for gap in range(GAPS):
            if self.count:
                centered = self.sums[gap] / self.count
                mean_square = REFERENCE_V ** 2 + 2 * REFERENCE_V * centered
                mean_square += self.squares[gap] / self.count
                rms = math.sqrt(mean_square)
                gap_fields.extend(_mV(value) for value in (
                    centered, rms - REFERENCE_V, self.minima[gap] - REFERENCE_V,
                    self.maxima[gap] - REFERENCE_V))
            else:
                gap_fields.extend(('', '', '', ''))
        base = (end_ms, self.count, self.events, self.ood,
                int(round(1000.0 * (time.monotonic() - self.started_mono))))
        fields = list(map(str, base)) + gap_fields
        fields.extend(_strip_mV(value) for value in self.strip_values)
        fields.extend(_compact(value, 4) for value in self.floating)
        fields.extend(_compact(self.contact[i], 4) for i in range(self.contacts_per_mode))
        fields.extend([''] * (4 - self.contacts_per_mode))
        self._append(fields)
        self.log.flush()
        self.rows += 1
        self._reset_bin()

    def map_at(self, label, time_s):
        require(re.fullmatch(r'[a-z0-9_]{1,48}', label) and label not in self.labels,
                'invalid or duplicate Stage 4A map name')
        actual = self._check_position(time_s)
        xs = [(i + 0.5) * self.lx / MAP_SIDE for i in range(MAP_SIDE)]
        zs = [(i + 0.5) * self.lz / MAP_SIDE for i in range(MAP_SIDE)]
        body = bytearray(MAP_SIDE * MAP_SIDE * MAP_CELL.size)
        gap_voltages = (D * GAPS)()
        at = 0
        for x in xs:
            for z in zs:
                self.engine.status(self.query(self.engine.handle, x, z, gap_voltages))
                MAP_CELL.pack_into(body, at, *gap_voltages)
                at += MAP_CELL.size
        require(self._check_position(time_s) == actual, 'native time changed while mapping the field')
        pin = _pin(self.maps_dir / (label + '.f64le'), body)
        metadata = _pin(self.maps_dir / (label + '.json'), canonical({
            'schema': 'P2C_STAGE4A_MAP_F64LE',
            'label': label,
            'nominal_time_s': time_s,
            'native_time_s': actual,
            'native_time_f64_hex': actual.hex(),
            'events': self.events,
            'axis_order': ['x', 'z', 'gap'],
            'shape': [MAP_SIDE, MAP_SIDE, GAPS],
            'axes_m': {'x': xs, 'z': zs},
            'voltage_unit': 'V',
            'native_observer': 'p2c_engine_query at the advanced alignment, no admissions within the map',
            'body': pin,
        }))
        sync(self.maps_dir)
        self.labels.add(label)
        self.maps.append(pin)
        self.map_metadata.append(metadata)
        return metadata

    def open_bin_metadata(self):
        return {'closed_bins': self.rows, 'all_events': self.events, 'ood_count': self.ood,
                'next_end_ms': self.rows + 1 if self.rows < 2000 else None, 'events': self.count,
                'deviation_reference_V': REFERENCE_V, 'sum_deviations_V': list(self.sums),
                'sum_squared_deviations_V2': list(self.squares),
                'min_V': list(self.minima) if self.count else None,
                'max_V': list(self.maxima) if self.count else None}

    def prefix(self):
        self.log.flush()
        os.fsync(self.log.fileno())
        require(os.fstat(self.log.fileno()).st_size == self.csv_size,
                'Stage 4A summary changed outside its telemetry writer')
        evidence = {'path': str(self.summary), 'bytes': self.csv_size,
                    'sha256': self.csv_hash.hexdigest()}
        return {'summary_prefix': evidence, 'metadata': self.metadata,
                'maps': list(self.maps), 'map_metadata': list(self.map_metadata),
                'rows': self.rows, 'events': self.events, 'ood': self.ood,
                'pending_bin': self.open_bin_metadata()}

    def close(self):
        self.log.close()

