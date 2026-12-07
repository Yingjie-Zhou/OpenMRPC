"""Validated Python and compiler discovery for the standalone Linux bundle."""
import hashlib
import importlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys

BUNDLE = Path(__file__).resolve().parent
CEE_REGISTRY = Path("mrpcsim_releases/p1_5_v1/registry/runtime.json")
CEE_REGISTRY_SHA256 = "870694a033cf8349d58d9b4701ec84ba6f0c9211b6e48c6c55b004ad1b94b0aa"


class AgentError(Exception):
    def __init__(self, code, cause, remediation):
        super().__init__(cause)
        self.code = code
        self.cause = str(cause)
        self.remediation = remediation

    def as_json(self):
        return dict(status="error",code=self.code,cause=self.cause,remediation=self.remediation)


def validate_platform():
    if platform.system()!="Linux" or platform.machine().lower() not in ("x86_64","amd64"):
        raise AgentError("UNSUPPORTED_PLATFORM","This bundle requires x86-64 Linux.",
                         "Run the commands in an x86-64 Linux environment.")
    if sys.version_info<(3,6,8):
        raise AgentError("PYTHON_TOO_OLD",sys.version.split()[0],
                         "Run with CPython 3.6.8 or newer.")


def compiler():
    requested = os.environ.get("CXX")
    candidates = [shlex.split(requested)] if requested else [["g++"],["clang++"]]
    failures = []
    for command in candidates:
        if not command or not shutil.which(command[0]):
            failures.append(" ".join(command) or "empty CXX")
            continue
        try:
            p = subprocess.run(command+["--version"],stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE,universal_newlines=True,timeout=12)
        except (OSError,subprocess.TimeoutExpired):
            failures.append(command[0])
            continue
        banner = (p.stdout or p.stderr).splitlines()
        clang = re.search(r"(?:Apple )?clang version\s+(\d+)\.",p.stdout)
        gcc = re.search(r"\b(\d+)\.\d+(?:\.\d+)?\b",p.stdout.split("\n",1)[0])
        version = clang or gcc
        if p.returncode==0 and version and int(version.group(1))>=7:
            return dict(command=command,version_line=banner[0],minimum_major=7)
        failures.append(command[0])
    raise AgentError("CXX_MISSING_OR_OLD","No supported C++17 compiler: {}".format(", ".join(failures)),
                     "Install g++ or clang++ 7 or newer. Set CXX to its command if necessary.")


def default_build_dir():
    configured = os.environ.get("XDG_CACHE_HOME")
    base = Path(configured).expanduser() if configured else Path.home()/".cache"
    inventory = BUNDLE/"BUNDLE_MANIFEST.json"
    marker = inventory if inventory.is_file() else BUNDLE/"launch.py"
    key = hashlib.sha256(marker.read_bytes()).hexdigest()[:12]
    return base.resolve()/"mrpcsim_portable_v1"/key


def read_sha(path,expected=None,size=None):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError("expected a regular pinned file: "+str(path))
    data = path.read_bytes()
    actual = hashlib.sha256(data).hexdigest()
    if (expected is not None and actual!=expected) or (size is not None and len(data)!=size):
        raise ValueError("SHA256 or byte count differs: "+str(path))
    return data,actual


def _pin(ref):
    return read_sha(ref["path"],ref["sha256"],ref["bytes"])[0]


def _cee_registry():
    supplied = os.environ.get("MRPCSIM_CEE_ROOT")
    candidates = [Path(supplied).expanduser().resolve()] if supplied else list(BUNDLE.parents)
    for base in candidates:
        p = base/CEE_REGISTRY
        if p.is_file():
            return p
    return None


def runtime_mode(requested="auto"):
    if requested not in ("auto","cee","generic"):
        raise AgentError("INVALID_ENV",requested,"Use --env auto, generic, or cee.")
    if requested=="generic":
        return "generic"
    flags = sys.flags.ignore_environment and sys.flags.no_site and sys.flags.dont_write_bytecode
    registered = _cee_registry() if flags else None
    if registered is not None:
        return "cee"
    if requested=="cee":
        raise AgentError("CEE_RUNTIME_UNAVAILABLE","No CEE registry under pinned -E -S -B startup.",
                         "Use --env generic, or set MRPCSIM_CEE_ROOT and run with -E -S -B on CEE.")
    return "generic"


def dependencies(mode="auto"):
    mode = runtime_mode(mode)
    try:
        if mode=="cee":
            registry = _cee_registry()
            contents,_ = read_sha(registry,CEE_REGISTRY_SHA256)
            root = json.loads(contents)
            pins = {k:v for k,v in root["runtime_required_members"].items() if k.startswith("numpy_")}
            for item in pins.values():
                _pin(item)
            scipy_ready = json.loads(_pin(root["scipy_runtime_ready"]))
            scipy_base = Path(scipy_ready["runtime_directory"])
            for row in scipy_ready["runtime_files"]:
                child = Path(row["path"]).relative_to(scipy_base).as_posix()
                if child in ("scipy/__init__.py","scipy/fftpack/__init__.py","scipy/linalg/__init__.py") or (
                        child.endswith(".so") and child.startswith(("scipy/fftpack/","scipy/linalg/"))):
                    _pin(row)
            for folder in (root["numpy_site"],str(scipy_base)):
                if folder not in sys.path:
                    sys.path.append(folder)
        numpy = importlib.import_module("numpy")
        scipy = importlib.import_module("scipy")
        if mode=="cee" and (numpy.__version__!="1.19.5" or scipy.__version__!="1.5.4" or
                Path(numpy.__file__).resolve()!=Path(pins["numpy_init"]["path"]).resolve() or
                Path(scipy.__file__).resolve()!=scipy_base/"scipy/__init__.py"):
            raise ValueError("loaded NumPy/SciPy do not match the registered binaries")
    except (OSError,ImportError,KeyError,ValueError) as exc:
        code = "CEE_PROVIDER_INVALID" if mode=="cee" else "PYTHON_DEPENDENCY_MISSING"
        raise AgentError(code,str(exc),"Run deploy --create-venv <new-dir>, or select a Python with NumPy and SciPy.") from None
    return dict(mode=mode,numpy=numpy.__version__,scipy=scipy.__version__,python=sys.executable)


def worker_environment(mode):
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
        env[key] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["MRPCSIM_ENV"] = mode
    if mode=="cee" and not env.get("MRPCSIM_CEE_ROOT"):
        registry = _cee_registry()
        if registry is not None:
            env["MRPCSIM_CEE_ROOT"] = str(registry.parents[3])
    return env


def interpreter(mode,python=None):
    return [python or sys.executable]+(["-E","-S","-B"] if mode=="cee" else ["-B"])


def cpu_flags():
    note = Path("/proc/cpuinfo")
    if not note.is_file():
        return set()
    with note.open(encoding="ascii",errors="replace") as fd:
        entries = [set(line.split(":",1)[-1].split()) for line in fd if line.partition(":")[0].strip()=="flags"]
    return set.intersection(*entries) if entries else set()
