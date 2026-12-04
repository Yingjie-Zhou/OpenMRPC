"""Durable checkpoint and pre-birth telemetry transactions."""
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import tempfile
import time

from .records import CAP, ChunkReader, canonical, digest, put, require, sync
from .engine import D, P, Q, Z, bound

GENERATION = re.compile(r'(periodic|pre_recovery|recovered)_[0-9]{9}_[a-z0-9_]{8}')
KEEP = 2
CHECKS = dict(independent_audit_receipt=None,
              complete_four_canonical_body_reconstruction_qualified=False,
              physical_universal_accuracy_qualified=False, science_complete=False)


def pin(path, blob=None):
    path = Path(path)
    if blob is None:
        require(path.is_file() and path.resolve() == path and 0 < path.stat().st_size <= CAP,
                'not a regular bounded file: ' + str(path))
        blob = path.read_bytes()
    require(0 < len(blob) <= CAP, 'checkpoint file exceeds cap')
    return dict(path=str(path), bytes=len(blob), sha256=digest(blob))


def read(root, ref):
    path = Path(ref['path'])
    require(root in path.parents and path.is_file() and path.resolve() == path
            and type(ref['bytes']) is int and 0 < ref['bytes'] <= CAP
            and path.stat().st_size == ref['bytes'], 'unknown checkpoint or telemetry file')
    blob = path.read_bytes()
    require(pin(path, blob) == ref, 'checkpoint artifact SHA differs')
    return blob


def publish(path, value):
    blob = canonical(value)
    put(path, blob)
    sync(path.parent)
    return pin(path, blob)


def stage(path, data):
    """Create an fsynced replacement in the owning directory."""
    require(0 < len(data) <= CAP, 'atomic replacement exceeds file cap')
    disk = os.statvfs(str(path.parent))
    require((disk.f_blocks - disk.f_bfree) * 100 < 95 * disk.f_blocks, 'public storage at 95 percent')
    with tempfile.NamedTemporaryFile(prefix='.next-', dir=str(path.parent), delete=False) as out:
        require(out.write(data) == len(data), 'short durable replacement')
        out.flush()
        os.fsync(out.fileno())
        return Path(out.name)


def replace(path, blob):
    temporary = stage(path, blob)
    os.replace(str(temporary), str(path))
    sync(path.parent)


def clean_temps(path):
    for p in path.glob('.next-*'):
        require(p.is_file() and p.resolve() == p and p.stat().st_uid == os.getuid(), 'unowned staging file')
        p.unlink()
    sync(path)

class ArrivalStream:
    """Conditional Poisson arrivals, with separate position and Gaussian-cache state."""

    def __init__(self, lx, horizon, count, beam, seeds):
        self.lx, self.horizon, self.count, self.beam = lx, horizon, count, beam
        self.arrival, self.position = random.Random(seeds[0]), random.Random(seeds[1])
        self.clock = 0.
        _, power = math.frexp(horizon)
        self.guard = horizon - math.ldexp(1., power - 54 if horizon == 2. else power - 53)

    def next(self, cursor):
        u = self.arrival.random()
        dt = (self.horizon - self.clock) * (-math.expm1(math.log1p(-u) / (self.count - cursor)))
        self.clock = min(self.guard, self.clock + dt)
        l, r = self.lx, self.position
        if self.beam == 'uniform':
            return self.clock, r.random() * l, r.random() * l
        if self.beam == 'jam2_diag_grad':
            alpha = math.log(2.2)
            x = math.log1p(r.random() * math.expm1(alpha)) / alpha
            z = -math.log1p(r.random() * math.expm1(-alpha)) / alpha
            return self.clock, l*x, l*z
        require(self.beam == 'hotspot', 'unsupported spatial footprint')
        while True:
            x, z = r.gauss(.48 * l, .16 * l), r.gauss(.56 * l, .16 * l)
            if 0. <= x < l and 0. <= z < l:
                return self.clock, x, z

    def snapshot(self):
        return dict(arrival_rng=self.arrival.getstate(), position_rng=self.position.getstate(),
                    last_generated_arrival_s=self.clock)

    def restore(self, state):
        for rng, key in ((self.arrival, 'arrival_rng'), (self.position, 'position_rng')):
            version, words, gaussian = state[key]
            rng.setstate((version, tuple(words), gaussian))
        self.clock = state['last_generated_arrival_s']
        require(0. <= self.clock < self.horizon, 'stored arrival clock outside the beam horizon')

def telemetry_class(old):
    class Telemetry(old.Telemetry):
        def __init__(self, root, lib, engine, spec, previous, ledger):
            # The six-gap statistics and native strip/map observers retain Stage 4 order.
            self.root, self.engine, self.started_mono = root, engine, time.monotonic()
            self.lx, self.lz = spec.lx, spec.lz
            self.query = bound(lib, 'query', ct.c_int, P, D, D, ct.POINTER(D))
            self.strip = bound(lib, 'strip_profile', ct.c_int, P, ct.POINTER(D))
            self.charges = bound(lib, 'charges', ct.c_int, P, ct.POINTER(D), ct.POINTER(D), Z)
            contact_count = bound(lib, 'contact_count', ct.c_int, P)(engine.handle)
            require(contact_count == 2 * spec.contact * spec.nz and spec.base_gap == old.REFERENCE_V,
                    'native observation shape changed')
            self.strip_values, self.floating, self.contact = (D * 18)(), (D * 5)(), (D * contact_count)()
            self.contacts_per_mode = 2 * spec.contact
            self.maps, self.map_metadata, self.labels = [], [], set()
            self.maps_dir = root / 'maps'
            self.maps_dir.mkdir(exist_ok=True)
            require(self.maps_dir.resolve() == self.maps_dir, 'linked map directory')
            self.rows, self.events, self.ood = 0, 0, 0
            self._reset_bin()
            self.summary = root / 'summary_1ms.csv'
            fields = old.FIELDS[:4] + old.FIELDS[5:]
            header = (','.join(fields) + '\n').encode('ascii')
            schema = root / 'summary_1ms_schema.json'
            schema_value = dict(schema='P2C_V2_SUMMARY_1MS', columns=fields,
                                observation='native pre-birth field; integer mV relative to 1900 V',
                                bin='left-closed right-open; active bin is in the checkpoint',
                                wall_time='operational attempt receipts only')
            if schema.exists():
                require(schema.read_bytes() == canonical(schema_value), 'summary schema changed')
                self.metadata = pin(schema)
            else:
                self.metadata = publish(schema, schema_value)
            payload = header
            if previous:
                payload = read(root, previous['summary'])
                open_bin = previous['open_bin']
                self.rows, self.events = open_bin['closed_bins'], open_bin['all_events']
                self.ood, self.count = open_bin['ood_count'], open_bin['events']
                require(type(self.count) is int and 0 <= self.count <= self.events and self.ood == 0
                        and payload.startswith(header) and payload.count(b'\n') == self.rows + 1,
                        'committed summary or open bin cursor differs')
                # Re-establish the exact physical prefix and then append to it.
                for key, name in (('sum_deviations_V', 'sums'), ('sum_squared_deviations_V2', 'squares'),
                                  ('min_V', 'minima'), ('max_V', 'maxima')):
                    values = open_bin[key]
                    if values is not None:
                        require(len(values) == 6 and all(math.isfinite(x) for x in values),
                                'bad checkpointed bin moment')
                        setattr(self, name, values)
                    else:
                        require(self.count == 0 and name in ('minima','maxima'), 'missing bin moment')
                self.maps = previous['maps']
                self.map_metadata = previous['map_metadata']
                require(len(self.maps) == len(self.map_metadata), 'unpaired committed map bodies')
                for body, meta in zip(self.maps, self.map_metadata):
                    manifest = json.loads(read(root, meta))
                    require(manifest['body'] == body and manifest['label'] not in self.labels,
                            'map history and body differ')
                    read(root, body)
                    self.labels.add(manifest['label'])
            if self.summary.exists():
                require(self.summary.is_file() and self.summary.resolve() == self.summary,
                        'unowned summary file')
                with self.summary.open('rb') as live:
                    require(live.read(len(payload)) == payload or (not previous and self.summary.stat().st_size == 0),
                            'live summary prefix differs from the durable checkpoint')
            replace(self.summary, payload)
            valid = {Path(ref['path']) for ref in self.maps + self.map_metadata}
            for path in self.maps_dir.iterdir():
                require(path.is_file() and path.resolve() == path and
                        re.fullmatch(r'(beamon_[0-9]{4}ms|recovered_20s)\.(json|f64le)', path.name),
                        'unexpected file in owned maps directory')
                if path not in valid:
                    path.unlink()
            sync(self.maps_dir)
            self.log = self.summary.open('ab')
            self.csv_size, self.csv_hash = len(payload), hashlib.sha256(payload)

        def _append(self, fields):
            # The inherited writer supplies a scheduler-dependent wall_ms at index 4.
            super()._append(fields[:4] + fields[5:])

        def commit_bin(self):
            state = self.open_bin_metadata()
            require(state['all_events'] == self.engine.stats()['events'], 'open bin and engine cursor differ')
            return state
    return Telemetry


class Checkpoints:
    """ACTIVE authorizes only fully fsynced, read-back commits. Prune follows ACTIVE."""

    def __init__(self, root, scope):
        self.root, self.scope = root, scope
        self.folder = root / 'checkpoints'
        self.folder.mkdir(exist_ok=True)
        require(self.folder.resolve() == self.folder, 'linked checkpoint directory')
        sync(root)
        self.active = self.folder / 'ACTIVE.json'
        if self.active.exists():
            self.index = json.loads(read(root, pin(self.active)))
        else:
            self.index = dict(scope_sha256=digest(canonical(scope)), keep=KEEP, periodic=[], endpoints={})
        require(self.index['scope_sha256'] == digest(canonical(scope)) and self.index['keep'] == KEEP,
                'checkpoint run identity or rolling policy changed')
        self.periodic, self.endpoints = self.index['periodic'], self.index['endpoints']
        require(len(self.periodic) <= KEEP and set(self.endpoints) <= {'pre_recovery','recovered'}
                and ('recovered' not in self.endpoints or 'pre_recovery' in self.endpoints),
                'invalid active retention counts')
        selected = self.endpoints.get('recovered') or self.endpoints.get('pre_recovery') or (
            self.periodic[-1] if self.periodic else None)
        self.latest = None
        # Verify the full logical payload before using ACTIVE to authorize pruning.
        for ref in self.refs():
            commit = self.verify(ref)
            if ref == selected:
                self.latest = commit
        events = [r['events'] for r in self.periodic]
        require(events == sorted(set(events)), 'periodic cursor ordering changed')
        clean_temps(self.folder)
        clean_temps(root)
        self.prune()

    def refs(self):
        return self.periodic + list(self.endpoints.values())

    def verify(self, ref):
        path = Path(ref['pin']['path'])
        require(path.name == 'COMMIT.json' and path.parent.parent == self.folder and
                GENERATION.fullmatch(path.parent.name), 'unexpected committed generation path')
        commit = json.loads(read(self.root, ref['pin']))
        require(commit['events'] == ref['events'] and commit['kind'] == ref['kind']
                and commit['scope_sha256'] == self.index['scope_sha256']
                and Path(commit['state_dir']) == path.parent / 'state'
                and commit['open_bin']['all_events'] == commit['events'],
                'checkpoint native or telemetry identity differs')
        require(commit['clock_s'] >= 0. and math.isfinite(commit['clock_s'])
                and commit['kind'] in ('periodic','pre_recovery','recovered'),
                'checkpoint clock/phase')
        read(self.root, commit['summary'])
        state = ChunkReader(Path(commit['state_dir']), self.scope)
        require(state.manifest['sha256'] == commit['state_sha256']
                and len(state.manifest['parts']) == commit['state_parts'], 'checkpoint state manifest differs')
        while state.remaining:
            for unused in state.pieces(min(state.remaining, CAP)):
                pass
        state.finish()
        return commit

    def prune(self, cursor=None):
        live = {Path(ref['pin']['path']).parent for ref in self.refs()}
        for path in self.folder.iterdir():
            if path == self.active or path in live:
                continue
            require(path.is_dir() and path.resolve() == path and GENERATION.fullmatch(path.name)
                    and path.stat().st_uid == os.getuid() and shutil.rmtree.avoids_symlink_attacks,
                    'cannot remove unmanaged checkpoint directory')
            if cursor is not None:
                # Active is durable already. Revoke only the older body's native SAFE marker.
                safe = path / 'state' / 'SAFE.json'
                if safe.exists():
                    require(safe.is_file() and safe.resolve() == safe, 'retired SAFE path changed')
                    safe.unlink()
                    sync(safe.parent)
            shutil.rmtree(str(path))
            sync(self.folder)

    def save(self, engine, telemetry, stream, phase, event_digest):
        stats = engine.stats()
        cursor = stats['events']
        require((phase != 'recovered' and stats['beam_off'] == 0)
                or (phase == 'recovered' and stats['beam_off'] == 1), 'unexpected checkpoint Beam state')
        if phase == 'periodic':
            require(not self.periodic or cursor > self.periodic[-1]['events'], 'periodic cursor did not increase')
        else:
            require(phase not in self.endpoints, 'duplicate endpoint')
            if phase == 'recovered':
                require(self.endpoints['pre_recovery']['events'] == cursor, 'recovery changed event cursor')
        path = Path(tempfile.mkdtemp(prefix='%s_%09d_' % (phase, cursor), dir=str(self.folder)))
        sync(self.folder)
        prefix = telemetry.prefix()
        summary = path / 'summary_prefix.csv'
        put(summary, read(self.root, prefix['summary_prefix']))
        sync(path)
        state_path = path / 'state'
        state = engine.save(state_path, self.scope)
        sample = reservoir(engine)
        require(sample[0] == cursor, 'native reservoir cursor differs from native engine')
        commit = dict(kind=phase, events=cursor, clock_s=stats['time_s'], native_reservoir=sample,
                      scope_sha256=self.index['scope_sha256'], open_bin=telemetry.commit_bin(),
                      summary=pin(summary), maps=prefix['maps'], map_metadata=prefix['map_metadata'],
                      generator=stream.snapshot(), event_digest=event_digest.hex(), owner_pid=os.getpid(),
                      state_dir=str(state_path), state_sha256=state['sha256'], state_parts=len(state['parts']))
        ref = dict(kind=phase, events=cursor, pin=publish(path / 'COMMIT.json', commit))
        # The native writer has read every chunk before saving SAFE. Re-read all small links.
        read(self.root, ref['pin'])
        read(self.root, commit['summary'])
        for item in commit['maps'] + commit['map_metadata']:
            read(self.root, item)
        checker = ChunkReader(state_path, self.scope)
        require(checker.manifest == state, 'published native state differs')
        periodic, endpoints = list(self.periodic), dict(self.endpoints)
        if phase == 'periodic':
            periodic = (periodic + [ref])[-KEEP:]
        else:
            endpoints[phase] = ref
        data = canonical(dict(scope_sha256=self.index['scope_sha256'], keep=KEEP,
                              periodic=periodic, endpoints=endpoints))
        temporary = stage(self.active, data)
        os.replace(str(temporary), str(self.active))
        sync(self.folder)
        require(read(self.root, pin(self.active, data)) == data, 'published ACTIVE readback differs')
        self.periodic, self.endpoints, self.latest = periodic, endpoints, commit
        self.prune(cursor=cursor)
        return commit


def reservoir(engine):
    counts = (Q * 3)()
    engine.status(bound(engine.lib, 'reservoir_info', ct.c_int, P, ct.POINTER(Q))(engine.handle, counts))
    return list(counts)

