"""Inspect, validate or run the frozen P2-C v3 production engine."""
import argparse
import ctypes as ct
import json
import os
from pathlib import Path
import re
import stat
import sys

from runtime.engine import artifact, read_pinned
from runtime.records import require

RELEASE = Path(__file__).resolve().parent
PROJECT = RELEASE.parents[1]
RUNS = PROJECT / "mrpcsim_runs/p2c_large_v3_runs"
INPUTS = RELEASE.parent / "inputs"
ELF = "bin/libp2c_large_v3_s2b.so"
ELF_SHA = "847b5d7272e9f008fc388f1c2fdb598b638bd6f3775658e3b2ebbc69ba910ce7"
ELF_BYTES = 520264
FREEZE_SHA = "01558fa10e87fded40fa200a5838f97d078e0e5f998a1492f54eb22a3ea91239"
SCHEMA = "MRPCSIM_P2C_LARGE_V3_RELEASE_V1"
CONTROL = "P2C_LARGE_V3_RUN_CONTROL_V1"
CASES = ("R1_v3", "U6D_v3", "G8S_v3", "G10S_v3")
SYMBOLS = tuple("p2c_engine_" + name for name in (
    "create_epoch", "destroy", "error", "event", "advance", "recover_to",
    "save", "restore", "measure", "contact_count", "charges", "query",
    "strip_profile", "face_charges", "reservoir_info"))
CLAIMS = dict(independent_audit_receipt=None, science_complete=False,
              complete_four_canonical_body_reconstruction_qualified=False,
              physical_universal_accuracy_qualified=False)


def environment():
    require(sys.executable == "/usr/bin/python3" and sys.version_info[:3] == (3, 6, 8)
            and sys.flags.ignore_environment and sys.flags.no_site and sys.dont_write_bytecode
            and RELEASE.name == "p2c_large_v3", "use /usr/bin/python3 -E -S -B on the canonical release")


def print_json(value):
    print(json.dumps(value, sort_keys=True, indent=2, allow_nan=False), flush=True)


def safe_relative(value):
    require(type(value) is str and value and "\\" not in value, "invalid manifest relative path")
    p = Path(value)
    require(not p.is_absolute() and str(p) == value and all(k not in ("..", ".") for k in p.parts),
            "unexpected manifest path: " + value)
    return p


def check_release():
    path = RELEASE / "release_manifest.json"
    ref = artifact(path, 4_999_999)
    data = json.loads(read_pinned(ref))
    require(data["schema"] == SCHEMA and data["release_name"] == RELEASE.name and
            all(data[k] is v for k,v in CLAIMS.items()), "unexpected release schema or qualification flags")
    expected = dict(relative_path=ELF, bytes=ELF_BYTES, sha256=ELF_SHA)
    require(data["executable"] == expected, "release does not pin the validated S2b ELF")
    present = set()
    for entry in data["files"]:
        name = safe_relative(entry["relative_path"])
        require(name not in present and name != Path("release_manifest.json"), "duplicate or recursive inventory")
        stat_pin = artifact(RELEASE / name, 4_999_999)
        require(stat_pin["bytes"] == entry["bytes"] and stat_pin["sha256"] == entry["sha256"],
                "release member differs: " + str(name))
        present.add(name)
    observed = set()
    dirs = [RELEASE]
    for directory, children, files in os.walk(str(RELEASE), followlinks=False):
        for name in children:
            path = Path(directory) / name
            require(stat.S_ISDIR(path.lstat().st_mode) and path.resolve()==path, "linked release directory")
            dirs.append(path)
        observed.update((Path(directory)/name).relative_to(RELEASE) for name in files)
    require(observed == present | {Path("release_manifest.json")} and Path(ELF) in present
            and data["runtime"]["python_version"] == [3, 6, 8], "incomplete release inventory")
    require(next(entry for entry in data["files"] if entry["relative_path"] == ELF) == expected,
            "ELF inventory entry differs")
    readonly = all(stat.S_IMODE(p.stat().st_mode) == 0o555 for p in dirs)
    readonly = readonly and all(stat.S_IMODE((RELEASE / p).stat().st_mode) ==
                                (0o555 if p == Path(ELF) else 0o444) for p in observed)
    return data, ref, readonly


def load_abi(manifest):
    require(not any(os.getenv(k) for k in ("LD_PRELOAD", "LD_LIBRARY_PATH", "LD_AUDIT")),
            "dynamic loader override present")
    doc = json.loads((RELEASE / "runtime/providers.json").read_bytes())
    want = doc["required_cpu_flags"]
    require(set(manifest["runtime"]["required_cpu_flags"]) == set(want), "runtime ISA contract changed")
    inventory = [set(line.partition(":")[2].split()) for line in Path("/proc/cpuinfo").read_text().splitlines()
                 if line.partition(":")[0].strip() == "flags"]
    require(bool(inventory) and set(want) <= set.intersection(*inventory), "validated AVX-512/FMA ISA unavailable")
    for ref in doc["runtime_dependencies"]:
        fixed = Path(ref["path"]).resolve(strict=True)
        require(Path("/public/software") in fixed.parents and dict(artifact(fixed), path=ref["path"]) == ref,
                "sealed FFTW or Intel runtime provider changed")
    lib = ct.PyDLL(str(RELEASE / ELF))
    require(all(getattr(lib, sym, None) is not None for sym in SYMBOLS), "v3 native ABI symbols absent")
    return lib


def control_scope(args, manifest_ref):
    require(re.fullmatch("[0-9a-f]{64}", args.control_sha256), "expected a lowercase control SHA256")
    ref = artifact(Path(args.control), 4_999_999)
    require(ref["sha256"] == args.control_sha256, "run control SHA256 differs")
    value = json.loads(read_pinned(ref))
    require(set(value) == {"schema", "release_manifest_sha256", "authority", "case", "output_dir"}
            and value["schema"] == CONTROL and value["release_manifest_sha256"] == manifest_ref["sha256"]
            and value["case"] in CASES, "run control does not bind the release and a qualified case")
    authority = value["authority"]
    path = Path(authority["path"])
    require(path.parent == INPUTS and path.suffix == ".md" and authority["sha256"] != FREEZE_SHA
            and authority["bytes"] > 0, "a separate production authorization under mrpcsim_releases/inputs is required")
    read_pinned(authority)
    root = Path(value["output_dir"])
    require(RUNS.resolve() == RUNS and root.is_absolute() and root.parent == RUNS
            and root.resolve() == root and re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]{0,79}", root.name),
            "case output must be a direct canonical child of the isolated v3 run root")
    if args.resume:
        require(root.is_dir() and not (root / "TERMINAL.json").exists(), "no incomplete isolated case to resume")
    else:
        require(not root.exists(), "case directory already exists")
    policies = json.loads((RELEASE / "runtime/cases.json").read_bytes())
    fixed = policies[value["case"]]
    policy = fixed["policy"]
    require(policy["events"] == 80_000_000 and policy["horizon_s"] == 2. and policy["beamoff_s"] == 20.
            and policy["period"] == 10_000_000 and not policy["login_fixture"]
            and policy["mode"] == "RESERVOIR_AND_SUMMARY", "frozen physics policy differs")
    library = artifact(RELEASE / ELF, 4_999_999)
    scope = dict(schema="P2C_LARGE_V3_PRODUCTION_V1", authorization=authority, control_input=ref,
                 library=library, release_manifest=manifest_ref, trial_label=value["case"], **fixed)
    if args.resume:
        prior = json.loads(read_pinned(artifact(root/"CONTROL.json", 4_999_999)))
        require(prior == {"scope": scope}, "resume control or frozen inputs changed")
    return root, scope


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", metavar="COMMAND")
    for cmd in ("info", "verify", "abi"):
        commands.add_parser(cmd)
    for cmd in ("validate", "run"):
        p = commands.add_parser(cmd)
        p.add_argument("--control", required=True, help="absolute production control JSON path")
        p.add_argument("--control-sha256", required=True)
        p.add_argument("--resume", action="store_true")
    p = commands.add_parser("signals")
    p.add_argument("--case-dir", required=True)
    p.add_argument("--terminal-sha256")
    args = parser.parse_args()
    require(args.command is not None, "choose info, verify, abi, validate, run or signals")
    environment()
    manifest, manifest_ref, readonly = check_release()
    if args.command in ("info", "verify", "abi"):
        report = dict(release=RELEASE.name, command=args.command, manifest=manifest_ref,
                      executable=manifest["executable"], members_verified=len(manifest["files"]),
                      strictly_readonly=readonly, **CLAIMS)
        if args.command == "info":
            report.update(benchmark=manifest["benchmark"], case_labels=CASES, production_run_root=str(RUNS),
                          production_control_schema=CONTROL,
                          production_control_keys=("schema", "release_manifest_sha256", "authority", "case", "output_dir"))
        if args.command == "abi":
            load_abi(manifest)
            from runtime.engine import Config, Pair, Record, Stats, Palette
            report.update(dso_loaded=True, native_calls=0, symbols=SYMBOLS,
                          ctypes_sizes={c.__name__:ct.sizeof(c) for c in (Config, Pair, Record, Stats, Palette)})
        print_json(report)
    elif args.command == "signals":
        from runtime.signals_v2 import main as reader
        reader(["--case-dir", args.case_dir] +
               (["--terminal-sha256",args.terminal_sha256] if args.terminal_sha256 else []))
    else:
        root, scope = control_scope(args, manifest_ref)
        from runtime.execution import prepare, execute
        prepared = prepare(scope)
        if args.command == "validate":
            print_json(dict(control_valid=True, output_dir=str(root), resume=args.resume, scope=scope,
                            dso_loaded=False, native_calls=0, **CLAIMS))
        else:
            require(readonly, "the production release must be sealed read-only")
            execute(root, scope, args.resume, prepared, lambda: load_abi(manifest))


if __name__ == "__main__":
    try:
        main()
    except (KeyError, TypeError, RuntimeError, ValueError, OSError) as e:
        sys.exit(str(e))
