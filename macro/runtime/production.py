"""Checkpointed BeamOn and the native 23-clock BeamOff trajectory."""
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import stat
import struct
import time

from . import checkpoint as core
from .engine import D, P, bound, Engine, packed, read_pinned
from .records import CAP, canonical, require

RECOVERY_TIMES = (0., 1e-6, 5e-6, 10e-6, 25e-6, 50e-6, .0001, .00025, .001, .003,
                  .01, .025, .05, .1, .25, .5, 1., 2., 4., 8., 12., 16., 20.)
EARLY_CAP = 50e-6
LATE_CAP = .25
RECOVERY_FILE = 'recovery_23.json'
PROBES_XZ = ((.025, .025), (.5, .5), (.975, .975), (.03, .45), (.56, .09))
HEADER = struct.Struct('<8sIQII')
ENTRY = struct.Struct('<IHBBIIII')
F64 = struct.Struct('<d')


def configure_child_threads(threads):
    omp = ct.PyDLL('libgomp.so.1')
    omp.omp_set_num_threads.argtypes = [ct.c_int]
    omp.omp_set_num_threads.restype = None
    omp.omp_get_max_threads.argtypes = []
    omp.omp_get_max_threads.restype = ct.c_int
    omp.omp_set_num_threads(threads)
    require(omp.omp_get_max_threads() == threads, 'child OpenMP limit differs from request')


def table_tail_seconds(table, source_pin):
    """Find the last admitted source time, not the arrival-time percentile."""
    cert = json.loads(read_pinned(source_pin))
    index = read_pinned(cert['index'])
    signature, version, _, rows, width = HEADER.unpack_from(index)
    require(signature == b'P2CRSRC1' and version == 1 and rows == 5040 and
            len(index) == HEADER.size + rows*ENTRY.size and width == 116, 'source table index type')
    terminal_offsets = {}
    for member, shard, gap, arm, off, knots, closed, reserved in ENTRY.iter_unpack(index[HEADER.size:]):
        if knots and arm == 0:
            terminal_offsets.setdefault(shard, []).append(off + (knots-1)*width*F64.size)
    latest = 0.
    for shard, offsets in terminal_offsets.items():
        shard_pin = cert['shards'][shard]
        path = Path(shard_pin['path'])
        require(path.parent == table, 'unexpected source shard path')
        raw = read_pinned(shard_pin)
        latest = max(latest, max(F64.unpack_from(raw, off)[0] for off in offsets))
    require(math.isfinite(latest) and latest > 0., 'invalid certified source support')
    return latest

def optional_call(lib, engine, name, fields):
    if not hasattr(lib, 'p2c_engine_' + name):
        return None
    call = bound(lib, name, ct.c_int, P, *[ct.POINTER(kind) for kind, _ in fields])
    arrays = [(kind*size)() for kind, size in fields]
    engine.status(call(engine.handle, *arrays))
    return [list(x) for x in arrays]


def state_sample(lib, engine):
    floating, contact = engine.charges()
    faces = optional_call(lib, engine, 'face_charges', ((D, 14),))
    return {'floating_C': floating, 'contact_C': contact,
            'faces_C': None if faces is None else faces[0]}

def probe_field(lib, engine, spec):
    f = bound(lib, 'query', ct.c_int, P, D, D, ct.POINTER(D))
    vals = []
    six = (D*6)()
    for px, pz in ((.025, .025), (.5, .5), (.975, .975), (.03, .45), (.56, .09)):
        engine.status(f(engine.handle, spec.lx*px, spec.lz*pz, six))
        vals.append(list(six))
    return vals

def recovery_pin(root, ref, horizon):
    require(ref and Path(ref['path']) == root / RECOVERY_FILE, 'recovery trajectory is missing')
    data = json.loads(core.read(root, ref))
    rows = data['observations']
    require(data['beam_endpoint_s'] == horizon and data['recovery_endpoint_s'] == horizon + 20.
            and [r['offset_s'] for r in rows] == list(RECOVERY_TIMES)
            and all(row['time_s'] == horizon + row['offset_s'] for row in rows)
            and data['source_free_five_plate_drift_C'] <= 1e-20, 'recovery trajectory identity')
    return ref


class Checkpoints(core.Checkpoints):
    def verify(self, ref):
        commit = super().verify(ref)
        horizon = self.scope['policy']['horizon_s']
        curve = commit['open_bin'].get('recovery_series')
        kind = commit['kind']
        if kind == 'recovered':
            require(commit['clock_s'] == horizon + 20., 'recovered endpoint lost exact clock')
            recovery_pin(self.root, curve, horizon)
        else:
            require(curve is None, 'early checkpoint must have no recovery curve')
            if kind == 'pre_recovery':
                require(commit['clock_s'] == horizon, 'nominal endpoint lost exact clock')
        return commit


def telemetry_for(legacy):
    class Telemetry(core.telemetry_class(legacy)):
        def __init__(self, root, lib, engine, spec, previous, ledger):
            super().__init__(root, lib, engine, spec, previous, ledger)
            self.recovery_series = previous['open_bin'].get('recovery_series') if previous else None

        def commit_bin(self):
            result = super().commit_bin()
            if self.recovery_series is not None:
                result['recovery_series'] = self.recovery_series
            return result
    return Telemetry


def run_recovery(root, lib, engine, spec, horizon, quiet_age):
    require(engine.stats()['time_s'] == horizon and not engine.stats()['beam_off'],
            'recovery needs the exact BeamOn endpoint')
    cursor = engine.stats()['events']
    previous, rows = horizon, []
    for offset in RECOVERY_TIMES:
        when = horizon + offset
        cap = EARLY_CAP if 50e-6 < offset <= .003 else LATE_CAP
        span = when - previous
        n = max(1, math.ceil(span / cap)) if offset else 0
        if n:
            # The native API divides this actual absolute-time interval by n.
            require(span / n <= cap, 'requested recovery step exceeds its cap')
            engine.recover_to(when, quiet_steps=n, refined=False)
        stats = engine.stats()
        require(stats['time_s'] == when and stats['events'] == cursor and
                stats['beam_off'] == int(bool(offset)), 'native recovery clock or cursor changed')
        probes = probe_field(lib, engine, spec)
        charge = state_sample(lib, engine)
        require(len(probes) == 5 and all(len(row) == 6 and all(math.isfinite(v) for v in row)
                                          for row in probes)
                and len(charge['floating_C']) == 5, 'native recovery observation shape or domain')
        rows.append(dict(offset_s=offset, time_s=when, requested_quiet_steps=n,
                         native_global_steps=stats['global_steps'], probes_V=probes, charge=charge))
        previous = when
    quiet = next(i for i, row in enumerate(rows) if row['offset_s'] >= quiet_age)
    baseline = rows[quiet]['charge']['floating_C']
    drift = max(abs(v - b) for row in rows[quiet:]
                for v, b in zip(row['charge']['floating_C'], baseline))
    require(drift <= 1e-20, 'source-free five-plate recovery drift exceeds 1e-20 C')
    body = canonical(dict(beam_endpoint_s=horizon, recovery_endpoint_s=horizon + 20.,
                          probes_xz_fractions=PROBES_XZ, inherited_events=cursor,
                          early_quiet_cap_s=EARLY_CAP, max_step_s=LATE_CAP,
                          transient_controller_ratio=.02, source_free_after_s=rows[quiet]['offset_s'],
                          source_free_five_plate_drift_C=drift, observations=rows,
                          **core.CHECKS))
    path = root / RECOVERY_FILE
    if path.exists():
        # A crash may leave a curve before ACTIVE committed the recovered endpoint.
        # Replaying from the unchanged pre-recovery state must reproduce every byte.
        require(core.read(root, core.pin(path)) == body, 'uncommitted recovery replay differs')
    else:
        core.replace(path, body)
    return recovery_pin(root, core.pin(path), horizon)


def validate_case_files(root):
    maximum = count = 0
    for directory, dirs, files in os.walk(str(root)):
        for name in dirs:
            require(not (Path(directory) / name).is_symlink(), 'linked output directory')
        for name in files:
            path = Path(directory) / name
            entry = path.lstat()
            require(stat.S_ISREG(entry.st_mode) and entry.st_size <= CAP,
                    'nonregular or oversized public artifact: ' + str(path))
            maximum = max(maximum, entry.st_size)
            count += 1
    return dict(max_public_file_bytes=maximum, public_files=count)


def worker(root, lib, spec, table, palette, roster, scope, policy, started, legacy):
    configure_child_threads(spec.threads)
    ledger = Checkpoints(root, scope)
    prior = ledger.latest
    cursor = prior['events'] if prior else 0
    phase = prior['kind'] if prior else 'periodic'
    horizon, limit, period = policy['horizon_s'], policy['events'], policy['period']
    stream = core.ArrivalStream(spec.lx, horizon, limit, policy['beam'], policy['seeds'])
    chain = bytes.fromhex(prior['event_digest']) if prior else bytes(32)
    if prior:
        stream.restore(prior['generator'])
    require(0 <= cursor <= limit and len(chain) == 32, 'invalid committed cursor or record chain')
    stopped, restart = False, None
    with Engine(lib, spec, table, palette, epoch_s=scope['epoch_s'], width_channels=3) as engine:
        engine.lib = lib
        telem = telemetry_for(legacy)(root, lib, engine, spec, prior, ledger)
        if prior:
            engine.restore(Path(prior['state_dir']), scope)
            stats = engine.stats()
            require(stats['time_s'] == prior['clock_s'] and stats['events'] == cursor == telem.events
                    and stats['beam_off'] == int(phase == 'recovered')
                    and core.reservoir(engine) == prior['native_reservoir']
                    and os.getpid() != prior['owner_pid'], 'fresh native restore differs from ACTIVE')
            restart = dict(from_pid=prior['owner_pid'], cursor=cursor, phase=phase,
                           native_sha256=prior['state_sha256'], open_bin=telem.commit_bin())

        def close_bin():
            end = telem.rows + 1
            when = end / 1000.
            engine.advance(when)
            telem.close_bin(end)
            if end in policy['maps_ms']:
                telem.map_at('beamon_%04dms' % end, when)

        if phase == 'periodic':
            pointer = ct.byref(engine.record)
            submit, handle = engine._event, engine.handle
            for i in range(cursor, limit):
                when, x, z = stream.next(i)
                require(0. <= when < horizon, 'conditional arrival outside the beam horizon')
                while telem.rows < policy['duration_ms'] and (telem.rows + 1)/1000. <= when:
                    close_bin()
                code = submit(handle, i, when, x, z, None, pointer)
                if code:
                    reason = engine.err().decode()
                    core.publish(root / 'REJECTED_EVENT.json',
                                 dict(i=i, time_s=when, x_m=x, z_m=z, error=reason,
                                      ood=int('P2C_OUT_OF_DOMAIN_VOLTAGE' in reason)))
                    engine.status(code)
                for donor in engine.record.donors:
                    require(donor.left in roster and donor.left == donor.right
                            and donor.left_weight == 1. and donor.right_weight == 0.
                            and math.copysign(1., donor.right_weight) == 1.,
                            'native event must use one certified WORKING TRAIN donor')
                telem.event(engine.record.voltage)
                if policy['record_chain']:
                    chain = hashlib.sha256(chain + packed(engine.record)).digest()
                admitted = i + 1
                if admitted % period == 0:
                    ledger.save(engine, telem, stream, 'periodic', chain)
                if admitted < limit and admitted % 256 == 0 and (
                        time.monotonic() - started >= policy['cooperative_wall_s']):
                    if not ledger.latest or ledger.latest['events'] != admitted:
                        ledger.save(engine, telem, stream, 'periodic', chain)
                    stopped = True
                    break
            if not stopped:
                while telem.rows < policy['duration_ms']:
                    close_bin()
                require(engine.stats()['time_s'] == horizon and telem.rows == policy['duration_ms'],
                        'native nominal BeamOn endpoint or bin denominator differs')
                ledger.save(engine, telem, stream, 'pre_recovery', chain)
                phase = 'pre_recovery'

        if phase == 'pre_recovery':
            quiet_age = table_tail_seconds(table, scope['source']) + scope['epoch_s']
            telem.recovery_series = run_recovery(root, lib, engine, spec, horizon, quiet_age)
            telem.map_at('recovered_20s', horizon + 20.)
            ledger.save(engine, telem, stream, 'recovered', chain)
            phase = 'recovered'
        final = engine.stats()
        sample = core.reservoir(engine)
        trace = telem.prefix()
        telem.close()
        endpoint = ledger.latest
        require(endpoint and final['events'] == telem.events == sample[0] == endpoint['events']
                and sample[1] == min(final['events'], spec.reservoir_capacity)
                and telem.ood == 0 and final['time_s'] == endpoint['clock_s'],
                'terminal cursor, event domain or native reservoir denominator')
        pre = ledger.endpoints.get('pre_recovery')
        post = ledger.endpoints.get('recovered')
        retained = [ref['events'] for ref in ledger.periodic]
        if not stopped:
            require(pre and post and phase == 'recovered' and final['events'] == limit
                    and final['time_s'] == horizon + 20.
                    and retained == [limit - period, limit],
                    'terminal and rolling checkpoint commits differ')
            require(len(trace['maps']) == len(policy['maps_ms']) + 1,
                    'required BeamOn or recovered map missing')
        manifest = core.pin(Path(endpoint['state_dir']) / 'manifest.json')
    physics = {k: v for k, v in final.items() if not k.endswith('_wall_s')}
    return dict(case=policy['case'], complete=not stopped, cooperative_stop=stopped,
                resumed=restart, native_physics=physics, native_reservoir=sample,
                native_reservoir_storage=dict(state_manifest=manifest,
                                              state_sha256=endpoint['state_sha256'],
                                              context_guard_s=spec.guard_s),
                single_donor_gap_count=6*final['events'], holdout=0, ood=telem.ood,
                summary=trace, summary_rows=telem.rows, event_digest=chain.hex(),
                active=core.pin(ledger.active), retained=retained, rolling_keep=core.KEEP,
                pre_recovery_checkpoint=pre, recovered_checkpoint=post,
                recovery_23=telem.recovery_series,
                terminal_native_sha256=endpoint['state_sha256'],
                peak_worker_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                **validate_case_files(root), **core.CHECKS)

