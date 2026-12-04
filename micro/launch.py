#!/usr/bin/python3
"""Verify and invoke the byte-frozen avalanche executable."""

import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import stat
import sys

RELEASE = Path(__file__).resolve().parent
MANIFEST = "release_manifest.json"
SCHEMA = "MRPCSIM_AVALANCHE_3D_V2_RELEASE_V1"
NAME = "avalanche_3d_v2"
ELF = {
    "relative_path": "bin/avalanche_3d_v2",
    "bytes": 1162064,
    "sha256": "6314f62a95894a5366011e1274a36742fefe8af7ce9fb0ae4aa1557718f6f20b",
}
CPU_FLAGS = frozenset(("avx2", "avx512bw", "avx512dq", "avx512f", "avx512vl", "fma", "sse2"))
THREAD_ENV = dict.fromkeys(("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                            "NUMEXPR_NUM_THREADS"), "1")
THREAD_ENV["OMP_DYNAMIC"] = "FALSE"
PYTHON_VERSION = (3, 6, 8)
FILE_LIMIT = 5000000
HELP = """usage: /usr/bin/python3 -E -S -B launch.py {info|verify|run [--] NATIVE_OPTIONS}

Run accepts --key=value or --key value. Supply --output to an existing empty
case directory inside MRPCSim/mrpcsim_runs/avalanche_3d_v2_runs/.
Configuration-only checks may also write below avalanche_3d_v2_freeze_audit/.
Electron-ion substep N is fixed at 1."""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate manifest JSON key: " + key)
        result[key] = value
    return result


def regular_file(path):
    extent = path.lstat()
    require(stat.S_ISREG(extent.st_mode), "expected regular file: " + str(path))
    require(extent.st_size < FILE_LIMIT, "release file exceeds limit: " + str(path))
    return extent.st_size


def load_manifest():
    path = RELEASE / MANIFEST
    regular_file(path)
    raw = path.read_bytes()
    data = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_object)
    require(isinstance(data, dict), "manifest object required")
    require(data.get("schema") == SCHEMA and data.get("release_name") == NAME, "release identity")
    require(data.get("executable") == ELF, "frozen executable pin")
    runtime = data.get("runtime")
    require(isinstance(runtime, dict), "runtime contract")
    flags = runtime.get("required_cpu_flags")
    require(isinstance(flags, list) and all(isinstance(flag, str) for flag in flags) and
            len(flags) == len(CPU_FLAGS) and frozenset(flags) == CPU_FLAGS, "frozen CPU contract")
    require(runtime.get("python_version") == list(PYTHON_VERSION) and
            type(runtime.get("electron_ion_substep")) is int and runtime["electron_ion_substep"] == 1 and
            runtime.get("thread_environment") == THREAD_ENV, "frozen runtime contract")
    require(data.get("independent_audit_receipt", False) is None, "author audit field")
    for key in ("science_complete", "complete_four_canonical_body_reconstruction_qualified",
                "physical_universal_accuracy_qualified"):
        require(data.get(key) is False, "frozen science boundary: " + key)
    return data, hashlib.sha256(raw).hexdigest()


def hash_stream(stream):
    digest = hashlib.sha256()
    for block in iter(lambda: stream.read(128 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def verify(data):
    files = data.get("files")
    require(isinstance(files, list), "manifest file inventory required")
    expected, parents = {}, set()
    for row in files:
        require(isinstance(row, dict) and set(row) == {"relative_path", "bytes", "sha256"},
                "invalid manifest file entry")
        rel, size, digest = row["relative_path"], row["bytes"], row["sha256"]
        require(isinstance(rel, str) and rel and rel != MANIFEST and "\\" not in rel, "invalid manifest path")
        path = PurePosixPath(rel)
        require(not path.is_absolute() and path.as_posix() == rel and
                all(part not in (".", "..") for part in path.parts), "noncanonical manifest path: " + rel)
        require(rel not in expected, "duplicate manifest path: " + rel)
        require(type(size) is int and 0 <= size < FILE_LIMIT and isinstance(digest, str) and
                re.fullmatch(r"[0-9a-f]{64}", digest) is not None, "invalid extent or SHA256: " + rel)
        expected[rel] = row
        parents.update(p.as_posix() for p in path.parents if p != PurePosixPath("."))
    require(expected.get(ELF["relative_path"]) == ELF and "launch.py" in expected,
            "launcher or frozen ELF missing from manifest")

    actual, directories = {}, set()

    def walk_error(error):
        raise error

    for root, dirs, names in os.walk(str(RELEASE), followlinks=False, onerror=walk_error):
        base = Path(root)
        for name in dirs:
            path = base / name
            rel = path.relative_to(RELEASE).as_posix()
            require(stat.S_ISDIR(path.lstat().st_mode), "unexpected directory link: " + rel)
            directories.add(rel)
        for name in names:
            path = base / name
            rel = path.relative_to(RELEASE).as_posix()
            size = regular_file(path)
            if rel != MANIFEST:
                actual[rel] = size
    require(set(actual) == set(expected), "release extent set mismatch (missing: {}; extra: {})".format(
        ", ".join(sorted(set(expected) - set(actual))), ", ".join(sorted(set(actual) - set(expected)))))
    require(directories == parents, "release directory extent set mismatch")
    for rel, size in actual.items():
        row = expected[rel]
        require(size == row["bytes"], "byte extent mismatch: " + rel)
        with (RELEASE / rel).open("rb") as stream:
            require(hash_stream(stream) == row["sha256"], "SHA256 mismatch: " + rel)
    return len(actual)


def native_options(tokens):
    if tokens[:1] == ["--"]:
        tokens = tokens[1:]
    args = {}
    i = 0
    while i < len(tokens):
        key, sep, value = tokens[i].partition("=")
        require(re.fullmatch(r"--[A-Za-z0-9][A-Za-z0-9-]*", key) is not None, "invalid native option: " + key)
        require(key not in args, "duplicate native option: " + key)
        i += 1
        if not sep:
            require(i < len(tokens) and not tokens[i].startswith("--"), "missing value: " + key)
            value = tokens[i]
            i += 1
        require(bool(value), "empty native option: " + key)
        args[key] = value
    require(args.setdefault("--electron-ion-substep", "1") == "1", "electron-ion-substep is locked to 1")
    if "--configuration-only" in args:
        require(args["--configuration-only"] == "1", "configuration-only requires 1")
    require("--output" in args, "run requires --output")
    return args


def require_cpu():
    require(sys.platform == "linux" and os.uname().machine == "x86_64", "Linux x86_64 required")
    allowed = os.sched_getaffinity(0)
    available = {}
    for record in Path("/proc/cpuinfo").read_text(encoding="ascii").split("\n\n"):
        row = dict((key.strip(), body.strip()) for key, _, body in
                   (line.partition(":") for line in record.splitlines()) if key.strip())
        if "processor" in row and "flags" in row:
            available[int(row["processor"])] = set(row["flags"].split())
    require(bool(allowed) and allowed <= set(available), "could not verify all allowed CPU cores")
    missing = set().union(*(CPU_FLAGS - available[cpu] for cpu in allowed))
    require(not missing, "frozen ELF requires CPU flags: " + " ".join(sorted(missing)))


def open_output(value, configuration_only):
    runs = RELEASE.parent.parent / "mrpcsim_runs"
    target = Path(os.path.abspath(value))
    try:
        parts = target.relative_to(runs).parts
    except ValueError:
        raise ValueError("output must be below " + str(runs))
    approved = {NAME + "_runs"}
    if configuration_only:
        approved.add(NAME + "_freeze_audit")
    require(len(parts) >= 2 and parts[0] in approved, "output must use an isolated avalanche case directory")
    flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW
    fd = os.open(str(runs), flags)
    try:
        for part in parts:
            child = os.open(part, flags, dir_fd=fd)
            os.close(fd)
            fd = child
        require(os.fstat(fd).st_uid == os.geteuid() and os.access("/proc/self/fd/{}".format(fd),
                                                                 os.W_OK | os.X_OK),
                "output case directory must be owned and writable")
        require(not os.listdir(fd), "output case directory must be empty")
        return fd
    except BaseException:
        os.close(fd)
        raise


def run(args):
    require_cpu()
    out = open_output(args["--output"], "--configuration-only" in args)
    try:
        os.set_inheritable(out, True)
        args["--output"] = "/proc/self/fd/{}".format(out)
        engine = RELEASE / ELF["relative_path"]
        fd = os.open(str(engine), os.O_RDONLY | os.O_NOFOLLOW)
        try:
            with os.fdopen(os.dup(fd), "rb") as stream:
                require(os.fstat(fd).st_size == ELF["bytes"] and hash_stream(stream) == ELF["sha256"],
                        "executable changed before invocation")
            env = {key: value for key, value in os.environ.items()
                   if not key.startswith("LD_") and key not in ("GLIBC_TUNABLES", "GCONV_PATH")}
            env.update(THREAD_ENV)
            command = [str(engine)] + [key + "=" + value for key, value in args.items()]
            os.execve(fd, command, env)
        finally:
            os.close(fd)
    finally:
        os.close(out)


def main():
    args = sys.argv[1:]
    if args in (["-h"], ["--help"]):
        print(HELP)
        return 0
    require(tuple(sys.version_info[:3]) == PYTHON_VERSION and sys.flags.ignore_environment and
            sys.flags.no_site and sys.dont_write_bytecode, "use /usr/bin/python3 -E -S -B")
    require(args and args[0] in ("info", "verify", "run"), HELP)
    command = args[0]
    options = native_options(args[1:]) if command == "run" else None
    require(command == "run" or len(args) == 1, "info and verify accept no options")
    data, digest = load_manifest()
    receipt = {"release_root": str(RELEASE), "release_name": NAME, "manifest_sha256": digest,
               "executable": ELF, "runtime": data["runtime"]}
    if command == "info":
        receipt["benchmark"] = data.get("benchmark")
        receipt["science_complete"] = data["science_complete"]
    else:
        receipt["verified_file_count"] = verify(data)
        if command == "run":
            run(options)
    print(json.dumps(receipt, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError) as error:
        print("avalanche_3d_v2: " + str(error), file=sys.stderr)
        sys.exit(2)
