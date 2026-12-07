#!/usr/bin/env python3
"""MRPCSim portable engineer and unattended-agent entry point."""
import argparse
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time

sys.dont_write_bytecode = True

from portable_runtime import (AgentError,BUNDLE,compiler,cpu_flags,default_build_dir,dependencies,
                              interpreter,read_sha,runtime_mode,validate_platform,worker_environment)

AVALANCHE = BUNDLE/"avalanche_3d_v3"
SIGNALS = BUNDLE/"signals_v3_4stack"
MANIFEST = BUNDLE/"BUNDLE_MANIFEST.json"
FLAGS = dict(independent_audit_receipt=None,science_complete=False,
             complete_four_canonical_body_reconstruction_qualified=False,
             physical_universal_accuracy_qualified=False)


class Parser(argparse.ArgumentParser):
    def error(self,message):
        raise AgentError("INVALID_ARGUMENT",message,"Run launch.py --help or the command's --help.")


def _json(obj):
    return (json.dumps(obj,ensure_ascii=True,allow_nan=False,sort_keys=True,separators=(",",":"))+"\n").encode("ascii")


def _write(path,body):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("xb") as fd:
        fd.write(_json(body))
        fd.flush()
        os.fsync(fd.fileno())


def _path(raw):
    return Path(raw).expanduser().resolve()


def _new(path):
    if path.exists():
        raise AgentError("OUTPUT_EXISTS",str(path),"Use a new output directory, or resume the avalanche campaign explicitly.")


def _call(args,mode,*,python=None,timeout=None,parse_json=True):
    cmd = interpreter(mode,python)+[str(a) for a in args]
    with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                          universal_newlines=True,env=worker_environment(mode),
                          start_new_session=True) as proc:
        try:
            stdout,stderr = proc.communicate(timeout=timeout)
        except (subprocess.TimeoutExpired,KeyboardInterrupt) as exc:
            try:
                # Stop the whole invocation, including an active single-core native worker.
                os.killpg(proc.pid,signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                proc.communicate(timeout=5)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.communicate()
            if isinstance(exc,KeyboardInterrupt):
                raise
            raise AgentError("EXECUTION_TIMEOUT","Timed out running "+str(args[0]),
                             "Inspect durable records and use resume when supported.") from None
    if parse_json:
        try:
            body = json.loads(stdout)
        except (ValueError,TypeError):
            body = {}
        if isinstance(body,dict) and body.get("status")=="error":
            if proc.returncode==130 and body.get("code")=="INTERRUPTED":
                raise KeyboardInterrupt
            raise AgentError(body["code"],body["cause"],body["remediation"])
    if proc.returncode:
        raise AgentError("CHILD_FAILED",(stderr or stdout or "exit "+str(proc.returncode))[-1400:],
                         "Check the indicated component, then rerun with a fresh output location.")
    if parse_json and not isinstance(body,dict):
        raise AgentError("OUTPUT_INVALID","Component emitted no single JSON object.","Verify that the component has not been altered.")
    if parse_json and not body:
        raise AgentError("OUTPUT_INVALID","Component emitted no single JSON object.","Verify that the component has not been altered.")
    return body if parse_json else stdout


def _inventory(require_manifest):
    if not MANIFEST.is_file():
        if require_manifest:
            raise AgentError("MANIFEST_MISSING",str(MANIFEST),"Extract the complete distributed tar archive.")
        return None
    ref = json.loads(MANIFEST.read_bytes())
    total = 0
    seen = set()
    for spec in ref["files"]:
        stem = spec["path"]
        p = BUNDLE/stem
        if (stem in seen or Path(stem).is_absolute() or p.resolve()!=p or BUNDLE not in p.parents):
            raise AgentError("MANIFEST_INVALID",stem,"Extract a fresh copy of the archive.")
        seen.add(stem)
        raw,_ = read_sha(p,spec["sha256"],spec["bytes"])
        total += len(raw)
    extras = {str(p.relative_to(BUNDLE)) for p in BUNDLE.rglob("*")
              if (p.is_file() or p.is_symlink()) and p!=MANIFEST}-seen
    if extras or not 0<total<5000000:
        raise AgentError("MANIFEST_INVALID","Untracked bundle members or size bound exceeded.",
                         "Keep builds and run outputs outside the extracted bundle.")
    return dict(files=len(seen),source_fixture_bytes=total,sha256=read_sha(MANIFEST)[1])


def _build_dir(raw):
    folder = _path(raw) if raw else default_build_dir()
    if folder==BUNDLE or BUNDLE in folder.parents:
        raise AgentError("BUILD_DIR_IN_BUNDLE",str(folder),"Choose a build directory outside the extracted bundle.")
    return folder


def _elf(folder):
    return folder/"avalanche_3d_v3"



def _check_engine(binary):
    if not binary.is_file() or not os.access(str(binary),os.X_OK):
        raise AgentError("ENGINE_NOT_DEPLOYED",str(binary),"Run launch.py deploy with the same --build-dir.")
    note = binary.with_suffix(".build.json")
    if not note.is_file():
        raise AgentError("ENGINE_BUILD_RECEIPT_MISSING",str(note),"Deploy the bundle into a new build directory.")
    metadata = json.loads(note.read_bytes())
    expected = metadata["binary"]
    required = set(metadata["recipe"]["required_cpu_flags"])
    missing = required-cpu_flags()
    if missing:
        raise AgentError("ENGINE_ISA_UNSUPPORTED","Missing CPU flags "+", ".join(sorted(missing)),
                         "Deploy with --isa auto in a new build directory on this host.")
    _,sha = read_sha(binary,expected["sha256"],expected["bytes"])
    return dict(path=str(binary),sha256=sha,bytes=expected["bytes"])


def _diagnostic(result, fallback):
    output = [chunk.decode("utf8","replace").strip()
              for chunk in (getattr(result,"stdout",None),getattr(result,"stderr",None)) if chunk]
    return ("\n".join(filter(None,output)) or fallback)[-1800:]


def _venv_remediation(path, packages):
    base = shlex.quote(sys.executable)
    target = shlex.quote(str(path))
    python = shlex.quote(str(path/"bin"/"python"))
    site = '"$(' + python + " -c " + shlex.quote('import sysconfig; print(sysconfig.get_path("purelib"))') + ')"'
    command = "{} -m venv --without-pip {} && {} -m pip install --target {} {}".format(
        base,target,base,site," ".join(packages))
    return ("Install venv/ensurepip support for this Python, or if this Python has venv and compatible pip run "
            + "\n"+command+"\nAn alternative is deploy --python with an existing scientific Python.")


def _run_setup(command, env, timeout):
    return subprocess.run(command,env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=timeout)


def _host_pip(env):
    # Only use pip installed for the originating interpreter or a PATH pip with its Python version.
    version = "{}.{}".format(*sys.version_info[:2]).encode("ascii")
    commands = [[sys.executable,"-m","pip"]]
    commands += [[path] for path in (shutil.which("pip3",path=env.get("PATH")),
                                     shutil.which("pip",path=env.get("PATH"))) if path]
    for command in commands:
        try:
            probe = _run_setup(command+["--version"],env,30)
        except (OSError,subprocess.TimeoutExpired):
            continue
        if probe.returncode==0 and re.search(rb"\(python "+re.escape(version)+rb"\)",probe.stdout):
            return command
    return None


def _install_with_host_pip(path, python, pip, packages, env):
    query = _run_setup([str(python),"-B","-c",
        'import sysconfig; print(sysconfig.get_path("purelib"))'],env,60)
    destination = Path(query.stdout.decode("utf8","replace").strip()).resolve()
    if query.returncode or not query.stdout.strip() or path not in destination.parents:
        raise AgentError("VENV_PATH_INVALID",_diagnostic(query,"Could not determine the venv site directory."),
                         "Choose a fresh venv path or use an existing scientific Python with --python.")
    return _run_setup(pip+["install","--target",str(destination)]+packages,env,900)


def _remove_owned_venv(path, identity):
    try:
        current = path.lstat()
    except FileNotFoundError:
        return
    if path.resolve()!=path or not path.is_dir() or (current.st_dev,current.st_ino)!=identity:
        raise AgentError("VENV_CLEANUP_CONFLICT",str(path),
                         "The new directory changed during setup. Inspect it or choose a different venv path.")
    shutil.rmtree(str(path))


def _venv(path):
    path = _path(path)
    if path==BUNDLE or BUNDLE in path.parents:
        raise AgentError("VENV_IN_BUNDLE",str(path),"Place the virtual environment outside the extracted bundle.")
    python = path/"bin"/"python"
    env = worker_environment("generic")
    env.pop("PYTHONPATH",None)
    env["PYTHONNOUSERSITE"] = "1"
    packages = ["numpy==1.19.5","scipy==1.5.4"] if sys.version_info<(3,7) else ["numpy","scipy"]
    remediation = _venv_remediation(path,packages)
    fresh = False
    try:
        path.mkdir(mode=0o700,parents=True)
    except FileExistsError:
        if not (path/"pyvenv.cfg").is_file() or not python.is_file():
            raise AgentError("VENV_PATH_INVALID",str(path),
                             "Choose a fresh directory or an existing venv with a working interpreter.")
    else:
        fresh = True
        stat = path.lstat()
        identity = (stat.st_dev,stat.st_ino)

    complete = False
    host_pip = None
    try:
        if fresh:
            command = [sys.executable,"-m","venv"]
            created = _run_setup(command+[str(path)],env,180)
            if created.returncode:
                cause = _diagnostic(created,"Python venv exited with code {}.".format(created.returncode))
                host_pip = _host_pip(env) if "ensurepip" in cause.lower() else None
                if host_pip is None:
                    raise AgentError("VENV_CREATION_FAILED",cause,remediation)
                repaired = _run_setup(command+["--without-pip",str(path)],env,180)
                if repaired.returncode:
                    fallback_error = "venv --without-pip exited with code {}.".format(repaired.returncode)
                    raise AgentError("VENV_CREATION_FAILED",cause+"\n"+_diagnostic(repaired,fallback_error),
                                     remediation)
        check_command = [str(python),"-B","-c","import numpy, scipy"]
        check = _run_setup(check_command,env,60)
        if check.returncode:
            if host_pip is not None:
                installed = _install_with_host_pip(path,python,host_pip,packages,env)
            else:
                installed = _run_setup([str(python),"-m","pip","install"]+packages,env,900)
            if installed.returncode:
                raise AgentError("PIP_INSTALL_FAILED",
                                 _diagnostic(installed,"pip exited with code {}.".format(installed.returncode)),
                                 "Check network or wheel availability, or use an existing scientific Python.")
            check = _run_setup(check_command,env,60)
            if check.returncode:
                raise AgentError("PYTHON_DEPENDENCY_MISSING",_diagnostic(check,"NumPy/SciPy import failed."),
                                 "Check wheel compatibility or use an existing scientific Python.")
        complete = True
        return str(python)
    except subprocess.TimeoutExpired as exc:
        raise AgentError("VENV_SETUP_TIMEOUT",_diagnostic(exc,"Environment setup exceeded its time limit."),
                         remediation) from None
    finally:
        if fresh and not complete:
            _remove_owned_venv(path,identity)


def _build(folder,isa,mode,python=None):
    platform_compiler = compiler()
    folder.mkdir(parents=True,exist_ok=True)
    result = _call([AVALANCHE/"native/build_portable.py","--isa",isa,"--output",_elf(folder)],
                   mode,python=python,timeout=240)
    if not _elf(folder).is_file() or not os.access(str(_elf(folder)),os.X_OK):
        raise AgentError("BUILD_OUTPUT_MISSING",str(_elf(folder)),"Run deploy and inspect the compiler report.")
    return result,platform_compiler


def _selected_python(args):
    mode = runtime_mode(args.env)
    python = getattr(args,"python",None)
    if python:
        python = str(Path(python).expanduser().absolute())
        if not os.access(python,os.X_OK):
            raise AgentError("PYTHON_NOT_EXECUTABLE",python,"Pass the absolute interpreter from deploy.")
        if args.env=="cee":
            raise AgentError("INVALID_ENV","--python and --env cee cannot be combined.",
                             "Use the current pinned CEE interpreter, or a generic venv.")
        mode = "generic"
        deps = _venv_dependencies(python)
    else:
        deps = dependencies(mode)
    return mode,python,deps


def _venv_dependencies(python):
    code = """import json, sys
sys.path.insert(0, {!r})
from portable_runtime import AgentError, dependencies, validate_platform
try:
    validate_platform()
    print(json.dumps(dependencies('generic')))
except AgentError as error:
    print(json.dumps(error.as_json()))
    sys.exit(2)
""".format(str(BUNDLE))
    return _call(["-c",code], "generic",python=python,timeout=60)


def doctor(args):
    problems = {}
    c = d = None
    env = "generic" if args.python and args.env!="cee" else args.env
    try:
        c = compiler()
    except (AgentError,ValueError) as exc:
        error = exc if isinstance(exc,AgentError) else AgentError(
            "CXX_INVALID",str(exc),"Set CXX to a valid command for a supported C++ compiler.")
        problems["compiler"] = error.as_json()
    try:
        env,_,d = _selected_python(args)
    except AgentError as exc:
        problems["python_dependencies"] = exc.as_json()
    flags = cpu_flags()
    return dict(status="ok",ready=not problems,python_version=sys.version.split()[0],
                python_executable=sys.executable,os=platform.system(),architecture=platform.machine(),
                runtime=env,cxx=c,dependencies=d,problems=problems,
                optional_tools={k:bool(shutil.which(k)) for k in ("sbatch","srun","root-config")},
                cpu_capabilities=dict(sse2="sse2" in flags,avx2="avx2" in flags,fma="fma" in flags,
                    avx512=all(k in flags for k in ("avx512f","avx512dq","avx512bw","avx512vl"))))


def deploy(args):
    _inventory(False)
    if args.create_venv:
        if args.python or args.env=="cee":
            raise AgentError("INVALID_ENV","--create-venv selects its own generic interpreter.",
                             "Use --create-venv by itself for deployment, or select an existing interpreter with --python.")
        python = _venv(args.create_venv)
        mode,env = "generic",_venv_dependencies(python)
    else:
        mode,python,env = _selected_python(args)
    folder = _build_dir(args.build_dir)
    built,cxx = _build(folder,args.isa,mode,python)
    return dict(status="ok",action="deploy",python=python or sys.executable,runtime=env,
                compiler=cxx,build_dir=str(folder),engine=str(_elf(folder)),
                build=built,**FLAGS)


def quickstart(args):
    _inventory(False)
    started = time.monotonic()
    mode,python,deps = _selected_python(args)
    folder = _build_dir(args.build_dir)
    binary = _elf(folder)
    engine = _check_engine(binary)
    root = _path(args.output)
    if root==BUNDLE or BUNDLE in root.parents:
        raise AgentError("OUTPUT_IN_BUNDLE",str(root),"Choose an output directory outside the extracted bundle.")
    _new(root)
    root.mkdir(parents=True)
    avalanche = _call([AVALANCHE/"launch.py","quickstart","--engine",binary,
                       "--output",root/"avalanche","--json"],mode,python=python,timeout=75)
    index_record = avalanche["library_index"]
    index = Path(index_record["path"])
    if not index.is_absolute():
        index = root/"avalanche"/index
    index = index.resolve()
    if root/"avalanche" not in index.parents:
        raise AgentError("OUTPUT_INVALID","Avalanche returned an index outside its own run.","Inspect the component receipt.")
    read_sha(index,index_record["sha256"],index_record["bytes"])
    signals = _call([SIGNALS/"launch.py","quickstart","--library-index",index,
                     "--output",root/"signals","--json"],mode,python=python,
                    timeout=max(1.,90.-(time.monotonic()-started)))
    if avalanche.get("status")!="ok" or signals.get("status")!="ok":
        raise AgentError("QUICKSTART_NOT_QUALIFIED","A component did not report status=ok.","Check the component receipts.")
    elapsed = time.monotonic()-started
    if elapsed>90.:
        raise AgentError("QUICKSTART_TOO_SLOW","End-to-end elapsed {:.3f} seconds exceeds 90.".format(elapsed),
                         "Check single-thread CPU limits and available memory.")
    result = dict(status="ok",action="quickstart",avalanche=avalanche,signals=signals,
                  seconds=elapsed,single_threaded=True,runtime=deps,engine=engine,
                  diagnostics_scope="portable bounded end-to-end quickstart",**FLAGS)
    _write(root/"QUICKSTART.json",result)
    return result


def verify(args):
    proof = _inventory(True)
    mode,python,deps = _selected_python(args)
    signals = _call([SIGNALS/"launch.py","verify","--json"],mode,python=python,timeout=30)
    result = dict(status="ok",action="verify",inventory=proof,runtime=deps,
                  signals=signals,**FLAGS)
    if args.build_dir:
        result["engine"] = _check_engine(_elf(_build_dir(args.build_dir)))
    if args.quickstart_output:
        p = _path(args.quickstart_output)/"QUICKSTART.json"
        report = json.loads(p.read_bytes())
        if (report.get("status")!="ok" or not 0.<report["seconds"]<=90. or
                report["avalanche"]["status"]!="ok" or report["signals"]["status"]!="ok"):
            raise AgentError("QUICKSTART_RECEIPT_INVALID",str(p),"Run quickstart again with a fresh output directory.")
        index_record = report["avalanche"]["library_index"]
        index_path = Path(index_record["path"])
        if not index_path.is_absolute():
            index_path = p.parent/"avalanche"/index_path
        read_sha(index_path,index_record["sha256"],index_record["bytes"])
        if "engine" in result and result["engine"]["sha256"]!=report["engine"]["sha256"]:
            raise AgentError("QUICKSTART_ENGINE_MISMATCH",str(p),"Select the build directory used to produce this receipt.")
        result["quickstart"] = dict(path=str(p),sha256=read_sha(p)[1],seconds=report["seconds"],
                                    library_index_sha256=index_record["sha256"])
    return result


def metadata(args):
    mode = runtime_mode(args.env)
    commands = (("avalanche",AVALANCHE),("signals",SIGNALS))
    return dict(status="ok",action=args.command,components={name:_call([folder/"launch.py",args.command,"--json"],
                mode,timeout=20) for name,folder in commands if args.component in ("all",name)})


def arguments():
    parser = Parser(description=__doc__)
    parser.add_argument("--env",choices=("auto","generic","cee"),default=os.environ.get("MRPCSIM_ENV","auto"))
    cmd = parser.add_subparsers(dest="command",parser_class=Parser)
    for name in ("doctor","deploy","quickstart","schema","presets","verify"):
        child = cmd.add_parser(name)
        child.add_argument("--json",action="store_true",help="emit one JSON object")
        child.add_argument("--env",choices=("auto","generic","cee"),default=argparse.SUPPRESS)
        if name not in ("schema","presets"):
            child.add_argument("--python",help="explicit generic interpreter")
        if name in ("deploy","quickstart","verify"):
            child.add_argument("--build-dir")
        if name=="deploy":
            child.add_argument("--create-venv")
            child.add_argument("--isa",choices=("auto","avx512","avx2","sse2","portable"),default="auto")
        if name=="quickstart":
            child.add_argument("--output",required=True)
        if name=="verify":
            child.add_argument("--quickstart-output")
        if name in ("schema","presets"):
            child.add_argument("--component",choices=("all","avalanche","signals"),default="all")
    args = parser.parse_args()
    if args.command is None:
        parser.error("select a subcommand")
    return args


def main():
    try:
        validate_platform()
        args = arguments()
        mode = "generic" if args.command=="doctor" else runtime_mode(args.env)
        os.environ.update(worker_environment(mode))
        functions = dict(doctor=doctor,deploy=deploy,quickstart=quickstart,verify=verify,
                         schema=metadata,presets=metadata)
        result = functions[args.command](args)
    except AgentError as exc:
        print(_json(exc.as_json()).decode("ascii"),end="")
        return 2
    except (KeyError,ValueError,TypeError,OSError,subprocess.TimeoutExpired) as exc:
        error = AgentError("INPUT_OR_RUNTIME_ERROR",str(exc),
                           "Check paths, file integrity and Python dependencies. Run doctor --json.")
        print(_json(error.as_json()).decode("ascii"),end="")
        return 2
    except KeyboardInterrupt:
        print(_json(AgentError("INTERRUPTED","Execution was interrupted.",
                   "Keep existing durable outputs and use resume where available.").as_json()).decode("ascii"),end="")
        return 130
    print(_json(result).decode("ascii"),end="")
    return 0


if __name__=="__main__":
    sys.exit(main())
