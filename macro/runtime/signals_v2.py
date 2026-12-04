"""Read and verify the canonical P2-C v2/v3 archived signal reservoir."""
import argparse
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import re
import stat
import struct
import sys

RELEASE = Path(__file__).resolve().parents[1]
PROJECT = RELEASE.parents[1]
RUNS = PROJECT / "mrpcsim_runs"
REGISTRY = PROJECT / "mrpcsim_releases/p1_5_v1/registry"
CELLS_SHA256 = "9307fe7a430b5c942934aebc66b43ec0abf6df3574da147d51fda6f04a872d80"
FACTS_SHA256 = "a72f45f1303db37fc184d1d3b2791b721e0131c3b2d3262a44a9fce6552bc251"
V2_MANIFEST_SHA256 = "7d191fe2289d08de0e0edf0267104afb272a2e01a0d1ef2602a0578c9c0352a6"
FORMATS = {
    "d9fdbf507d81f863704147b31e919345d37415967e31caae0b580fbbaee4b6f9":
        ("v2", 423040, 0x31524e4c433250),
    "847b5d7272e9f008fc388f1c2fdb598b638bd6f3775658e3b2ebbc69ba910ce7":
        ("v3", 520264, 0x32524e4c433250),
}
SLOTS, EVENTS, CAP = 100000, 80000000, 4000000
GUARD_S = 1e-7
CHUNK = struct.Struct("<8sIQQ")
EVENT = struct.Struct("<Q9d" + "IIdd" * 6)
CONFIG = ("lx lz rho base_gap max_step_s near_merge_s low_start_k low_end_k guard_s "
          "selection_seed reservoir_seed reservoir_capacity nx nz contact arm local_enabled").split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_file(path, expected=None):
    require(path.is_absolute() and path.resolve() == path, "noncanonical archived path: " + str(path))
    length = path.lstat()
    require(stat.S_ISREG(length.st_mode) and 0 < length.st_size <= CAP, "bounded regular archive: " + str(path))
    body = path.read_bytes()
    digest = hashlib.sha256(body).hexdigest()
    require(len(body) == length.st_size and (expected is None or digest == expected),
            "archived bytes or SHA256 changed: " + str(path))
    return body, {"path": str(path), "bytes": len(body), "sha256": digest}


def read_pin(pin, within=None):
    path = Path(pin["path"])
    require(within is None or within in path.parents, "archive pin escapes its case")
    body, actual = read_file(path, pin["sha256"])
    require(actual["bytes"] == pin["bytes"], "archive pin extent changed: " + str(path))
    return body


def version_for(sha256):
    require(sha256 in FORMATS, "unsupported archived P2-C ELF SHA256")
    return FORMATS[sha256]


def require_trailer(sha256, actual):
    version, _, expected = version_for(sha256)
    require(actual == expected, "P2-C {} near-state marker mismatch: got {}, expected {}".format(
            version, hex(actual), hex(expected)))


@lru_cache(maxsize=1)
def working_train():
    cells = json.loads(read_file(REGISTRY / "cells.json", CELLS_SHA256)[0])
    pin = cells[0]["source_facts"]
    require(pin["sha256"] == FACTS_SHA256 and all(c["source_facts"] == pin for c in cells),
            "shared frozen waveform catalogue")
    facts = json.loads(read_pin(pin))
    require(facts["row_count"] == 5040 and facts["holdout_response_count"] == 0,
            "frozen TRAIN catalogue scope")
    seen, members = set(), set()
    for part in facts["parts"]:
        require(part["first_ordinal"] == len(seen), "TRAIN order")
        rows = json.loads(read_pin(part["pin"]))["rows"]
        require(len(rows) == part["row_count"], "TRAIN part extent")
        for row in rows:
            m = row["member_id"]
            identity = row["source_identity"]
            require(type(m) is int and 0 <= m < 6192 and m not in seen and
                    identity["fold"] == "train" and identity["member_id"] == m,
                    "duplicate, holdout or invalid waveform member")
            seen.add(m)
            if row["arm"] == "REFINE02_WORKING":
                members.add(m)
    require(len(seen) == 5040 and len(members) == 2520, "exact WORKING TRAIN membership")
    return frozenset(members), pin


class Reservoir:
    """Single-pass reader of checked (center, preceding, following) wire bytes.

    Exhaust iteration to check the trailing context ring and the version marker.
    """

    def __init__(self, case_dir, terminal_sha256=None):
        case = Path(os.path.abspath(str(case_dir)))
        require(RUNS in case.parents and case.is_dir() and case.resolve() == case,
                "expected a regular case directory below mrpcsim_runs")
        if terminal_sha256 is not None:
            require(re.fullmatch(r"[0-9a-f]{64}", terminal_sha256) is not None, "invalid expected terminal SHA256")
        body, self.terminal = read_file(case / "TERMINAL.json", terminal_sha256)
        term = json.loads(body)
        result = term["result"]
        require(result["complete"] is True and result["cooperative_stop"] is False
                and (result["resumed"] is None or result["resumed"] is False)
                and result["native_physics"]["events"] == EVENTS
                and result["single_donor_gap_count"] == 6 * EVENTS
                and result["ood"] == result["holdout"] == 0, "complete canonical BeamOn provenance")
        scope = json.loads(read_pin(term["control"], case))["scope"]
        library = scope["library"]
        self.elf_sha256 = library["sha256"]
        self.version, library_size, _ = version_for(self.elf_sha256)
        require(library["bytes"] == library_size, "frozen ELF extent")
        read_pin(library)
        release = scope["release_manifest"]
        require(release["sha256"] == V2_MANIFEST_SHA256 or
                (self.version == "v3" and Path(release["path"]) == RELEASE / "release_manifest.json"),
                "unsupported archived release manifest")
        read_pin(release)

        head = result["pre_recovery_checkpoint"]
        self.commit = head["pin"]
        commit = json.loads(read_pin(self.commit, case))
        self.state = Path(commit["state_dir"])
        require(head["kind"] == commit["kind"] == "pre_recovery" and
                head["events"] == commit["events"] == EVENTS and commit["clock_s"] == 2. and
                self.state.parent == Path(self.commit["path"]).parent and self.state.resolve() == self.state,
                "sealed pre-recovery scope")
        safe = json.loads(read_file(self.state / "SAFE.json")[0])
        manifest_body, self.anchor = read_file(self.state / "manifest.json", safe["manifest_sha256"])
        self.manifest = json.loads(manifest_body)
        require(safe == {"durable": True, "manifest_sha256": self.anchor["sha256"]} and
                self.manifest["schema"] == 2 and self.manifest["scope"] == scope and
                self.manifest["sha256"] == commit["state_sha256"], "durable checkpoint provenance")
        self.parts = self.manifest["parts"]
        require(self.parts and len(self.parts) == commit["state_parts"], "state part count")
        part_bytes = self.parts[0]["bytes"]
        require(CHUNK.size < part_bytes <= CAP and
                all(p["name"] == "chunk_%06d.bin" % i and
                    (p["bytes"] == part_bytes if i + 1 < len(self.parts) else CHUNK.size < p["bytes"] <= part_bytes)
                    for i, p in enumerate(self.parts)) and
                sum(p["bytes"] - CHUNK.size for p in self.parts) == self.manifest["bytes"],
                "exact checkpoint transport extents")
        self.extent = part_bytes - CHUNK.size
        self.position = 0
        self.chunk_index = -1
        self.chunk = memoryview(b"")
        self.checked_parts = set()
        self.members, self.catalogue = working_train()
        self.center_digest = hashlib.sha256()
        self.guard_digest = hashlib.sha256()
        self.slots_checked = self.guards_checked = self.ring_checked = 0
        self.started = self.finished = False

        cfg = scope["config"]
        require(cfg["arm"] == 0 and cfg["contact"] in (1, 2) and cfg["lx"] == cfg["lz"] == .2 and
                cfg["nx"] == cfg["nz"] == 512 and scope["width_channels"] == 3 and
                tuple(commit["native_reservoir"][:2]) == (EVENTS, SLOTS), "canonical 200 mm WORKING 512-square input")
        self.ring_count = commit["native_reservoir"][2]
        require(self.unpack("Q") == (0x45504f4348303031,) and
                self.unpack("9d3Q5I") == tuple(cfg[k] for k in CONFIG), "native configuration bytes")
        require(self.unpack("dQI") == (2., EVENTS - 1, 0) and self.unpack("6Q")[0] == EVENTS,
                "canonical 80M BeamOn endpoint")
        n = 14 * cfg["nx"] * cfg["nz"]
        self.skip(8 * (2 + 3*n + 4*cfg["contact"]*cfg["nz"] + 4*14))
        epoch, _, start, end, detached = self.unpack("dQddB")
        require(epoch == scope["epoch_s"] and 0. <= start <= end == 2. and not detached, "native epoch extent")
        self.skip(42 * 8)
        journal, = self.unpack("Q")
        require(journal <= 1000000, "native epoch journal cap")
        self.skip(journal * struct.calcsize("<QII5d"))
        branches, = self.unpack("Q")
        require(branches <= 1000000, "native branch cap")
        self.skip(branches * struct.calcsize("<QIIIB5d"))
        retired, = self.unpack("Q")
        require(retired <= branches, "native retired branch cap")
        self.skip(8 * retired)
        self.begin = self.position
        magic, cap, guard, _, seen, last, self.last_time, count = self.unpack("QIdQQQdI")
        require((magic, cap, guard, seen, last, count) ==
                (0x3256534552334350, SLOTS, GUARD_S, EVENTS, EVENTS - 1, SLOTS)
                and 0. <= self.last_time < 2., "exact native Algorithm R header")

    def skip(self, size):
        require(0 <= size <= self.manifest["bytes"] - self.position, "archive skip beyond native state")
        self.position += size

    def read(self, size):
        require(0 <= size <= self.manifest["bytes"] - self.position, "archive read beyond native state")
        pieces = []
        while size:
            index, start = divmod(self.position, self.extent)
            if index != self.chunk_index:
                pin = self.parts[index]
                body, _ = read_file(self.state / pin["name"], pin["sha256"])
                require(len(body) == pin["bytes"] and CHUNK.unpack_from(body) ==
                        (b"P2CCKPT2", 2, index, len(body) - CHUNK.size), "native transport part header")
                self.checked_parts.add(index)
                self.chunk_index = index
                self.chunk = memoryview(body)[CHUNK.size:]
            n = min(size, len(self.chunk) - start)
            require(n > 0, "archive payload extent boundary")
            pieces.append(self.chunk[start:start+n])
            self.position += n
            size -= n
        return b"".join(pieces)

    def unpack(self, format_string):
        wire = struct.Struct("<" + format_string)
        return wire.unpack(self.read(wire.size))

    def validate_event(self, event):
        ident, clock, x, z = event[:4]
        require(ident < EVENTS and 0. <= clock < 2. and 0. <= x <= .2 and 0. <= z <= .2 and
                all(1000. <= v <= 2100. for v in event[4:10]), "out-of-domain native reservoir record")
        for i in range(10, len(event), 4):
            left, right, lw, rw = event[i:i+4]
            require(left == right and left in self.members and lw == 1. and rw == 0. and
                    math.copysign(1., rw) == 1., "invalid one-hot WORKING TRAIN donor")
        return ident, clock

    def guard(self, center, before):
        n, = self.unpack("I")
        require(n <= 1000, "native 100 ns guard count cap")
        raw = self.read(n * EVENT.size)
        expected = center[0] - n if before else center[0] + 1
        previous = -1.
        for row in EVENT.iter_unpack(raw):
            ident, clock = self.validate_event(row)
            offset = center[1] - clock if before else clock - center[1]
            require(ident == expected and clock >= previous and 0. <= offset <= GUARD_S,
                    "native contiguous chronological 100 ns guard")
            expected += 1
            previous = clock
        self.guards_checked += n
        self.guard_digest.update(struct.pack("<I", n))
        self.guard_digest.update(raw)
        return raw

    def __iter__(self):
        require(not self.started, "native reservoir reader is single-pass")
        self.started = True
        seen = set()
        for _ in range(SLOTS):
            raw = self.read(EVENT.size)
            center = self.validate_event(EVENT.unpack(raw))
            require(center[0] not in seen, "duplicate native reservoir slot")
            seen.add(center[0])
            earlier = self.guard(center, True)
            later = self.guard(center, False)
            self.slots_checked += 1
            self.center_digest.update(raw)
            yield raw, earlier, later
        ring, = self.unpack("I")
        require(0 < ring <= 1000 and ring == self.ring_count, "native final context ring extent")
        payload = self.read(ring * EVENT.size)
        expected, previous = EVENTS - ring, -1.
        for row in EVENT.iter_unpack(payload):
            ident, clock = self.validate_event(row)
            require(ident == expected and clock >= previous and 0. <= self.last_time-clock <= GUARD_S,
                    "native final context ring order")
            expected += 1
            previous = clock
        require(previous == self.last_time, "native final context ring last clock")
        self.ring_checked = ring
        self.end = self.position
        self.trailer, = self.unpack("Q")
        require_trailer(self.elf_sha256, self.trailer)
        self.finished = True

    def evidence(self):
        require(self.finished, "complete native receiver iteration required")
        return dict(version=self.version, elf_sha256=self.elf_sha256, terminal=self.terminal,
                    pre_recovery_commit=self.commit, state_manifest=self.anchor, waveform_train_catalogue=self.catalogue,
                    payload_byte_range=[self.begin, self.end], trailer_magic=hex(self.trailer),
                    slots_checked=self.slots_checked, one_hot_center_gaps=6*self.slots_checked,
                    context_guard_s=GUARD_S, context_records_checked=self.guards_checked,
                    final_ring_records_checked=self.ring_checked, zero_holdout=True,
                    center_wire_sha256=self.center_digest.hexdigest(), guard_wire_sha256=self.guard_digest.hexdigest(),
                    checkpoint_parts_sha256_verified=len(self.checked_parts),
                    checkpoint_total_parts=len(self.parts), native_solver_calls=0, waveform_reads=0)


def verify(case_dir, terminal_sha256=None):
    stream = Reservoir(case_dir, terminal_sha256)
    for _ in stream:
        pass
    return stream.evidence()


def main(argv=None):
    require(sys.executable == "/usr/bin/python3" and sys.version_info[:3] == (3, 6, 8) and
            sys.flags.ignore_environment and sys.flags.no_site and sys.dont_write_bytecode,
            "use /usr/bin/python3 -E -S -B")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", required=True)
    parser.add_argument("--terminal-sha256")
    args = parser.parse_args(argv)
    result = verify(args.case_dir, args.terminal_sha256)
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, TypeError, ValueError) as error:
        print("signals_v2: " + str(error), file=sys.stderr)
        sys.exit(2)
