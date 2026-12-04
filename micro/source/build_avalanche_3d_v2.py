"""Build a separate CEE benchmark candidate from the frozen avalanche sources."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

SOURCE = Path(__file__).resolve().parent
RELEASE = SOURCE.parent
RUNS = RELEASE.parents[1] / "mrpcsim_runs"
BUILD_EVIDENCE = RELEASE / "evidence/BUILD_AND_ISA_V2C.json"
BUILD_EVIDENCE_SHA = "77e375a47687135de8f62334d48f951478a6bcebd99638b3677fc3cb54a8f226"
COMPILER = "/usr/bin/g++"
GCC_PINS = {
    COMPILER: "53330d8a2bbbd69ae55ba9f94442deb4e858b2915fc30029a2372485eece88a8",
    "/usr/libexec/gcc/x86_64-redhat-linux/8/cc1plus": "7aa75ebafb02745f68be1c19b46c93a1df01aa6f5c8e5b5dfa466216a386c4b3",
    "/usr/libexec/gcc/x86_64-redhat-linux/8/collect2": "befea375f529a03df8fed3747420dfde668d24a1f77b877547c390731a4574eb",
}
FFTW = Path("/public/software/mathlib/fftw/intelmpi/3.3.9_double")
INTEL = Path("/public/software/compiler/intel/2021.3.0/compiler/lib/intel64_lin")
ISA = {
    "avx512": ("-mavx512f", "-mavx512dq", "-mavx512bw", "-mavx512vl", "-mavx2"),
    "avx2": ("-mavx2",),
    "sse2": (),
}
TU = ("p1_numeric_core_v03.cpp", "electron_math_v01.cpp", "electron_population_v01.cpp",
      "grid_deposition_v01.cpp", "ion_policy_ruling01_v01.cpp", "ion_fv_transport_v01.cpp",
      "ion_fv_transport_gold_v01.cpp", "xyz_full_tensor_transport_v01.cpp",
      "sgrp_fast_engine_v01.cpp", "sgrp_fast_cli_v01.cpp")


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def artifact(path):
    size = 0
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            size += len(block)
            digest.update(block)
    return {"path": str(path), "bytes": size, "sha256": digest.hexdigest()}


def pinned_inputs():
    anchor = artifact(BUILD_EVIDENCE)
    require(anchor["sha256"] == BUILD_EVIDENCE_SHA, "Stage 1C evidence SHA256 changed")
    evidence = json.loads(BUILD_EVIDENCE.read_bytes())
    source_files = {}
    for fact in evidence["source_inputs"]:
        path = Path(fact["path"])
        root = next(p for p in path.parents if p.name == "v2c_source")
        relative = path.relative_to(root)
        source_files[relative] = dict(fact, path=str(SOURCE / relative))
    present = {p.relative_to(SOURCE) for p in SOURCE.rglob("*") if p.is_file()}
    require(present == set(source_files) | {Path(__file__).resolve().relative_to(SOURCE)},
            "frozen source file set changed")
    providers = evidence["dependencies"]
    inputs = list(source_files.values()) + providers
    require(all(artifact(f["path"]) == f for f in inputs), "frozen source or FFTW provider SHA256 changed")
    compiler = [artifact(name) for name in GCC_PINS]
    require(all(f["sha256"] == GCC_PINS[f["path"]] for f in compiler), "GCC 8.5.0 toolchain SHA256 changed")
    return anchor, inputs + compiler


def choose_isa(choice):
    offered = [set(line.partition(":")[2].split())
               for line in Path("/proc/cpuinfo").read_text().splitlines()
               if line.partition(":")[0].strip() == "flags"]
    require(bool(offered), "No usable x86 CPU feature inventory")
    supported = set.intersection(*offered)
    required = {name: {"sse2"} | {f[2:] for f in flags} for name, flags in ISA.items()}
    if choice == "auto":
        choice = next((name for name, flags in required.items() if flags <= supported), None)
    require(choice is not None and required[choice] <= supported, "Requested ISA is unavailable")
    fma = choice != "sse2" and "fma" in supported
    if fma:
        required[choice].add("fma")
    return choice, fma, sorted(required[choice])


def instruction_audit(binary, env):
    line_pattern = re.compile(r"^\s*[0-9a-f]+:\s+((?:[0-9a-f]{2}\s+)+)(\S.*)$")
    fma_pattern = re.compile(r"^vf(?:madd|msub|nmadd|nmsub)")
    counts = dict(decoded=0, x87=0, unknown=0, fma=0, avx512_evex=0)
    argv = ["/usr/bin/objdump", "-dw", "-Mintel", str(binary)]
    with subprocess.Popen(argv, stdout=subprocess.PIPE, universal_newlines=True, env=env) as proc:
        for line in proc.stdout:
            match = line_pattern.match(line)
            if not match:
                continue
            mnemonic = match[2].split()[0]
            counts["decoded"] += 1
            counts["x87"] += mnemonic.startswith("f") or mnemonic == "wait"
            counts["unknown"] += mnemonic in ("(bad)", ".byte", "[bad]")
            counts["fma"] += fma_pattern.match(mnemonic) is not None
            counts["avx512_evex"] += match[1].startswith("62 ")
        require(proc.wait() == 0, "objdump failed")
    symbols = subprocess.check_output(["/usr/bin/nm", "-C", str(binary)], env=env, universal_newlines=True)
    forbidden = re.compile(r"\blong double\b|\bstrtold\b|\b(?:exp|sqrt|log|pow)l@")
    require(counts["decoded"] and not counts["x87"] and not counts["unknown"] and not forbidden.search(symbols),
            "Unsupported x87, undecoded instruction or long-double symbol")
    return dict(counts, long_double_symbol_hits=[])


def build(output, choice):
    root = RUNS.resolve(strict=True)
    require(output.is_absolute() and output.resolve() == output and root in output.parents,
            "--output-dir must be an absolute new path under {}".format(root))
    require(output.parent.is_dir() and not output.exists(), "Output parent must exist and output must be new")
    selected, fma, required = choose_isa(choice)
    anchor, input_pins = pinned_inputs()
    output.mkdir(mode=0o700, exist_ok=False)
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    commands = []
    with tempfile.TemporaryDirectory(prefix="build-", dir=str(output)) as work:
        scratch = Path(work)
        env = {"PATH": "/usr/bin:/bin", "LC_ALL": "C", "TMPDIR": work}
        version = subprocess.check_output([COMPILER, "-dumpfullversion"], env=env, universal_newlines=True).strip()
        require(version == "8.5.0", "GCC 8.5.0 required")
        base = [COMPILER, "-std=c++17", "-O3", "-msse2", "-mfpmath=sse", *ISA[selected],
                "-fno-fast-math", "-pthread", "-DP1_V2B_FFT_BACKEND=2", "-I" + str(SOURCE),
                "-I" + str(FFTW / "include")]
        contract = ["-mfma", "-ffp-contract=fast"] if fma else ["-ffp-contract=off"]
        objects = []
        for unit in TU:
            obj = str(scratch / (unit + ".o"))
            cmd = base + contract + ["-c", str(SOURCE / unit), "-o", obj]
            subprocess.run(cmd, cwd=work, env=env, check=True)
            commands.append(cmd)
            objects.append(obj)
        native = scratch / "avalanche_3d_v2"
        rpath = str(FFTW / "lib") + ":" + str(INTEL)
        cmd = base + objects + ["-Wl,--disable-new-dtags", "-Wl,-rpath," + rpath, "-Wl,-rpath-link," + rpath,
                                str(FFTW / "lib/libfftw3.so"), "-ljson-c", "-lcrypto", "-o", str(native)]
        subprocess.run(cmd, cwd=work, env=env, check=True)
        commands.append(cmd)
        audit = instruction_audit(native, env)
        dynamic = subprocess.check_output(["/usr/bin/ldd", str(native)], env=env, universal_newlines=True)
        require("not found" not in dynamic and str(FFTW / "lib") in dynamic, "FFTW dynamic resolution changed")
        require(all(artifact(f["path"]) == f for f in input_pins), "A build input changed")
        identity = artifact(native)
        require(identity["bytes"] < 5_000_000, "Candidate ELF exceeds public file limit")
        final = output / native.name
        receipt = {"engine": dict(identity, path=str(final)), "anchor": anchor, "source_and_provider_inputs": input_pins,
                   "gcc_version": version, "isa": selected, "required_cpu_flags": required,
                   "fma_contraction": "fast" if fma else "off", "fft_backend": "pocketfft", "rpath": rpath,
                   "clean_ldd": dynamic, "commands": commands, "instruction_audit": audit,
                   "release_qualified": False, "science_complete": False}
        with (output / "BUILD_AND_ISA.json").open("x", encoding="utf-8") as stream:
            json.dump(receipt, stream, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n")
        os.link(str(native), str(final))
    print(str(final))


def main():
    parser = argparse.ArgumentParser(
        description="Optional benchmark build. The validated release ELF is never replaced.")
    parser.add_argument("--isa", choices=("auto", "avx512", "avx2", "sse2"), default="auto")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="a new absolute directory beneath {}".format(RUNS))
    args = parser.parse_args()
    try:
        require(sys.version_info[:3] == (3, 6, 8) and sys.flags.ignore_environment
                and sys.flags.no_site and sys.dont_write_bytecode, "Use /usr/bin/python3 -E -S -B")
        build(args.output_dir, args.isa)
    except (OSError, RuntimeError, subprocess.CalledProcessError) as exc:
        parser.exit(1, "{}\n".format(exc))


if __name__ == "__main__":
    main()
