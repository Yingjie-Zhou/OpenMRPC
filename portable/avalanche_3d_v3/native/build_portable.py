"""Local POSIX build with PocketFFT and stdlib-only native dependencies."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys
import tempfile

NATIVE=Path(__file__).resolve().parent
ANCESTRY="c6d97069f1c6cca384ad74afb41f9c1922432017077fd98609e23c509b75ad26"
SOURCES=("core/p1_numeric_core_v03.cpp","core/electron_math_v01.cpp","core/electron_population_v01.cpp",
         "core/grid_deposition_v01.cpp","core/ion_policy_ruling01_v01.cpp","core/ion_fv_transport_v01.cpp",
         "core/ion_fv_transport_gold_v01.cpp","core/xyz_full_tensor_transport_v01.cpp","driver.cpp","g2_field.cpp")
BASE_FLAGS={"avx512":["-mavx512f","-mavx512dq","-mavx512bw","-mavx512vl","-mavx2","-mfma"],
            "avx2":["-mavx2","-mfma"],"sse2":[],"portable":[]}
REQUIRED={"avx512":{"avx512f","avx512dq","avx512bw","avx512vl","avx2","fma","avx"},
          "avx2":{"avx","avx2","fma"},"sse2":set(),"portable":set()}


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda:f.read(1<<20),b""):
            h.update(data)
    return h.hexdigest()


def pin(path):
    return dict(bytes=path.stat().st_size,sha256=sha(path))


def cpu_flags():
    # An instruction is available only if every enumerated Linux CPU advertises
    # it. Linux exposes AVX only when the OS has enabled its register state.
    try:
        lines=Path("/proc/cpuinfo").read_text().splitlines()
    except OSError:
        return set()
    features=[set(line.split(":",1)[1].split()) for line in lines
              if ":" in line and line.split(":",1)[0].strip()=="flags"]
    return set.intersection(*features) if features else set()


def select_isa(want):
    flags=cpu_flags()
    if want=="auto":
        return next(x for x in ("avx512","avx2","sse2") if REQUIRED[x]<=flags)
    if not REQUIRED[want]<=flags:
        raise ValueError("CPU does not advertise all requested {} flags: {}".format(want,sorted(REQUIRED[want]-flags)))
    return want


def _compiler_macro(argv):
    output=subprocess.check_output(argv+["-dM","-E","-x","c++","-"],input=b"",stderr=subprocess.STDOUT,timeout=15)
    fields={row[1]:row[2] for row in (line.split() for line in output.decode().splitlines()) if len(row)>=3}
    if "__clang_major__" in fields:
        return "clang",int(fields["__clang_major__"])
    if "__GNUC__" in fields:
        return "gcc",int(fields["__GNUC__"])
    raise ValueError("CXX is not a recognized GCC-compatible or Clang-compatible C++ compiler")


def compiler():
    cxx=os.environ.get("CXX")
    selections=[shlex.split(cxx)] if cxx else [["g++"],["clang++"]]
    errors=[]
    for argv in selections:
        if not argv or not shutil.which(argv[0]):
            errors.append("missing "+(argv[0] if argv else "CXX"))
            continue
        try:
            family,major=_compiler_macro(argv)
            if major<7:
                raise ValueError("native build needs compiler major >=7")
            version=subprocess.check_output(argv+["--version"],stderr=subprocess.STDOUT,timeout=15).decode().splitlines()[0]
        except (OSError,ValueError,subprocess.SubprocessError) as e:
            errors.append(str(e))
            continue
        return argv,family,version
    raise RuntimeError("no usable C++17 compiler: "+", ".join(errors))


def fs_flags(cxx,tmp):
    p=tmp/"filesystem.cpp"
    out=tmp/"fs_probe"
    for header,namespace,extra in (
            ("filesystem","std::filesystem",[]),
            ("filesystem","std::filesystem",["-lstdc++fs"]),
            ("experimental/filesystem","std::experimental::filesystem",["-lstdc++fs"])):
        p.write_text('#include <'+header+'>\nint main(int c,char** v){return '+namespace+
                     '::exists('+namespace+'::path(v[0]))?0:c;}\n')
        cmd=cxx+["-std=c++17",str(p),"-o",str(out)]+extra
        if subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=30).returncode==0:
            macro=["-DMRPC_EXPERIMENTAL_FILESYSTEM=1"] if header.startswith("experimental") else []
            return macro,extra
    raise RuntimeError("C++17 filesystem unavailable; install GCC/Clang C++ standard library development files")


def spectral_flags(backend):
    if backend=="pocketfft":
        return ["-DP1_V2B_FFT_BACKEND=2"],[]
    option=0 if backend=="fftw-estimate" else 1
    try:
        include=shlex.split(subprocess.check_output(["pkg-config","--cflags","fftw3"],timeout=15).decode())
        libs=shlex.split(subprocess.check_output(["pkg-config","--libs","fftw3"],timeout=15).decode())
    except (OSError,subprocess.SubprocessError) as e:
        raise RuntimeError("optional FFTW needs installed fftw3 development files and pkg-config") from e
    return ["-DP1_V2B_FFT_BACKEND="+str(option)]+include,libs


def source_pins():
    paths=[p for p in NATIVE.rglob("*") if p.is_file() and p.suffix in (".cpp",".hpp",".h",".inc",".hh",".py")]
    return {p.relative_to(NATIVE).as_posix():pin(p) for p in sorted(paths)}


def build(output,want="auto",backend="pocketfft"):
    output=Path(output).absolute()
    if platform.system()!="Linux" or platform.machine() not in ("x86_64","amd64"):
        raise ValueError("this build targets x86_64 Linux")
    output.parent.mkdir(parents=True,exist_ok=True)
    if output.is_symlink():
        raise ValueError("build output cannot be a symlink")
    stamp=output.with_name(output.name+".build.json")
    if stamp.is_symlink():
        raise ValueError("build receipt cannot be a symlink")
    isa=select_isa(want)
    cxx,family,version=compiler()
    sources=source_pins()
    Recipe=dict(schema="MRPC_AVALANCHE_PORTABLE_BUILD_V1",ancestry_ELF_sha256=ANCESTRY,
                isa=isa,required_cpu_flags=sorted(REQUIRED[isa]),compiler=version,compiler_argv=cxx,
                fft_backend=backend,sources=sources)
    if output.exists() or stamp.exists():
        if not (output.is_file() and stamp.is_file()):
            raise ValueError("incomplete previous output; choose a new build path")
        before=json.loads(stamp.read_bytes())
        if before.get("recipe")!=Recipe or before.get("binary")!=pin(output):
            raise ValueError("existing build has a different source, ISA, compiler or SHA; choose a new output")
        return dict(status="ok",cached=True,output=str(output),receipt=str(stamp),**before)
    with tempfile.TemporaryDirectory(prefix="avalanche-build-") as loc:
        tmp=Path(loc)
        mac,fs_link=fs_flags(cxx,tmp)
        fft_inc,fft_link=spectral_flags(backend)
        flags=["-std=c++17","-O3","-pthread","-msse2","-mfpmath=sse","-fno-fast-math"]
        flags+=BASE_FLAGS[isa]+["-ffp-contract="+("fast" if isa in ("avx512","avx2") else "off")]
        flags+=mac+fft_inc+["-I"+str(NATIVE),"-I"+str(NATIVE/"core")]
        commands=[]
        for name in SOURCES:
            obj=tmp/(Path(name).name+".o")
            cmd=cxx+flags+["-c",str(NATIVE/name),"-o",str(obj)]
            commands.append(cmd)
            run_build(cmd,tmp)
        local=tmp/"avalanche_3d_v3"
        cmd=cxx+flags+[str(tmp/(Path(name).name+".o")) for name in SOURCES]+fs_link+fft_link+["-o",str(local)]
        commands.append(cmd)
        run_build(cmd,tmp)
        if local.stat().st_size>=4_000_000 or source_pins()!=sources:
            raise RuntimeError("ELF exceeds size limit or source changed during compile")
        libraries=None
        if shutil.which("ldd"):
            got=subprocess.run(["ldd",str(local)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15)
            if got.returncode:
                raise RuntimeError("dynamic library readback failed")
            libraries=got.stdout.decode(errors="replace")
            forbidden=("fftw","crypto","json-c","ssl")
            if "not found" in libraries or (backend=="pocketfft" and any(l in libraries for l in forbidden)):
                raise RuntimeError("unexpected dynamic dependency: "+libraries)
        receipt=dict(recipe=Recipe,binary=pin(local),compiler_family=family,ldd=libraries,commands=commands,
                     standard_filesystem="experimental" if mac else "c++17",
                     science_complete=False,independent_audit_receipt=None)
        with output.open("xb") as out:
            out.write(local.read_bytes())
            out.flush()
            os.fsync(out.fileno())
        output.chmod(0o755)
        with stamp.open("x",encoding="utf8") as f:
            json.dump(receipt,f,sort_keys=True,allow_nan=False)
            f.write("\n")
    return dict(status="ok",cached=False,output=str(output),receipt=str(stamp),**receipt)


def run_build(cmd,tmp):
    env=dict(os.environ,TMPDIR=str(tmp))
    result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,env=env,timeout=180)
    if result.returncode:
        raise RuntimeError("compiler rc={} {}".format(result.returncode,result.stderr.decode(errors="replace")[-16000:]))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--isa",choices=("auto","avx512","avx2","sse2","portable"),default="auto")
    p.add_argument("--backend",choices=("pocketfft","fftw-estimate","fftw-measure"),default="pocketfft")
    p.add_argument("--output",type=Path,default=NATIVE.parent/"build/avalanche_3d_v3")
    p.add_argument("--json",action="store_true",help="emit a single JSON object (the default)")
    args=p.parse_args()
    try:
        result=build(args.output,args.isa,args.backend)
    except (ValueError,OSError,RuntimeError,subprocess.SubprocessError) as e:
        print(json.dumps(dict(status="error",code="E_NATIVE_BUILD",cause=str(e),
                              remediation="Install GCC or Clang >=7 and the C++ standard library development files. Use a fresh output path for a different build."),
                         sort_keys=True))
        return 2
    print(json.dumps(result,sort_keys=True,allow_nan=False))
    return 0


if __name__=="__main__":
    raise SystemExit(main())
