"""Portable avalanche CLI. Each action emits one JSON result."""
import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import platform
import shutil
import stat
import subprocess
import sys
import tempfile
import time

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import portable_runtime as rt
import avalanche_config as ac
import campaign_runner as run
import primary_pipeline as primary
from library_contract import FLAGS,file_pin,publish_library,write_json
from library_reader import AvalancheLibraryReader

REFERENCE=HERE/"native/core/planar_readout_reference_v01.hpp"
PRESETS=("portable_prompt_demo","itof_150um_symmetric_oblique","asymmetric_glass_mrpc",
         "asymmetric_epsilon_glass_mrpc","single_gap_metal_bakelite_rpc","single_gap_double_metal_rpc",
         "thick_250um_v_theta_grid")
ISA=("auto","avx512","avx2","sse2","portable")


def path(value):
    return Path(value).expanduser().resolve()


def example(name):
    if name=="portable_prompt_demo":
        cfg=ac.preset("itof_150um_symmetric_oblique",voltages=[1900.],angles=[0.,20.],events=2)
        return ac.AvalancheLibraryConfig(name,cfg.geometry,cfg.grid,cfg.gas,cfg.sweep,cfg.run)
    return ac.preset(name)


def schema():
    return dict(schema_id=ac.CONFIG_SCHEMA,config_example=example("portable_prompt_demo").to_dict(),
        primary_row_schema="P1_PRIMARY_BATCH_JSON_V03",units="SI except temperature_K and pressure_Torr as named",
        electrode_kinds={"resistive_plate":"positive thickness_m and er>=1","metal_dirichlet":"thickness_m=0 and er=1"},
        grid_bounds={"nx":[4,256],"ny":[4,256],"nz":[4,512],"max_field_nodes":4194304},
        optional_run_fields={"rep_cap":[2,65536,1024],"live_electron_cap":[0,2**53,50000000]},
        optional_gas_metadata={"penning_probability":"[0,1] provenance only",
                               "penning_source_version":"required with probability"},
        run_modes={"prompt_electron_clear":"post_clear_ion_s < max_time_s; prompt waveform only",
                   "full_ion_drift":"post_clear_ion_s=0; allow time to reach actual ion termination"},
        aperture="Lx >= gap*tan(max_angle)+2*lateral_guard_m; Ly >= 2*lateral_guard_m",
        primary_statuses=list(primary.STATES),backends=["local","slurm"],
        library={"index":"LIBRARY_INDEX.json","reader":"AvalancheLibraryReader",
                 "currents":"1 ps interval means, little-endian binary64 total/electron/ion with exact last bin"})


def engine_path(explicit=None):
    value=explicit or os.environ.get("MRPCSIM_AVALANCHE_ENGINE")
    return path(value) if value else rt.default_build_dir()/"avalanche_3d_v3"


def build(engine,isa,mode):
    engine=path(engine)
    cmd=rt.interpreter(mode)+[str(HERE/"native/build_portable.py"),"--isa="+isa,"--output",str(engine)]
    p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,env=rt.worker_environment(mode))
    if p.returncode:
        raise rt.AgentError("NATIVE_BUILD_FAILED",(p.stderr or p.stdout).decode("utf-8","replace")[-2400:],
                            "Select a C++17 compiler via CXX and rebuild.")
    return dict(engine=run.verified_engine(engine),build=file_pin(engine.with_name(engine.name+".build.json")))


def boundaries(engine,mode):
    pin=run.verified_engine(engine)
    p=subprocess.run([pin["path"],"--boundary-self-test"],stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                     env=rt.worker_environment(mode),timeout=20)
    if p.returncode or p.stderr:
        raise ValueError("Native G2 boundary check failed. "+(p.stderr or p.stdout).decode("utf-8","replace")[-1800:])
    expected={"G2-A_asymmetric_glass","G2-A_heterogeneous_dielectrics","G2-B_bottom_metal_bakelite",
              "G2-B_top_metal_bakelite","G2-B_both_metal"}
    rows=[json.loads(line) for line in p.stdout.splitlines()]
    if len(rows)!=5 or {q["case"] for q in rows}!=expected or not all(
           q["max_Gauss_residual"]<=1.e-11 and q["max_abs_metal_delta_or_bias_defect_V"]<=1.e-14 and
           q["max_planar_sheet_abs_error_V"]<=1.e-12 and q["max_fourier_green_abs_error_V"]<=1.e-12 and
           q["Ramo_gradients_exact_opposites"] is True for q in rows):
        raise ValueError("Native G2 denominator, exact metal boundary or residual gate differs")
    return rows


def same_directory(path,identity):
    try:
        current=path.lstat()
        return (stat.S_ISDIR(current.st_mode) and
                (current.st_dev,current.st_ino)==identity and path.resolve(strict=True)==path)
    except (OSError,RuntimeError):
        return False


@contextmanager
def new_plan_output(out):
    out=out.parent.resolve()/out.name
    missing=[out]
    while not missing[-1].parent.is_dir():
        parent=missing[-1].parent
        if parent.exists() or parent.is_symlink():
            raise NotADirectoryError(str(parent))
        missing.append(parent)
    created=[]
    try:
        for directory in reversed(missing):
            try:
                directory.mkdir()
            except FileExistsError:
                if directory==out:
                    raise rt.AgentError("OUTPUT_EXISTS",str(out),"Choose an unused --output path.")
                if not directory.is_dir():
                    raise
            else:
                entry=directory.lstat()
                created.append((directory,(entry.st_dev,entry.st_ino)))
        # Primary and campaign pins contain absolute paths. Build under their final name.
        yield out
    except BaseException:
        if created and created[-1][0]==out:
            directory,identity=created.pop()
            if same_directory(directory,identity):
                shutil.rmtree(directory)
        for directory,identity in reversed(created):
            if not same_directory(directory,identity):
                continue
            try:
                directory.rmdir()
            except OSError:
                # The parent may now contain work created by another invocation.
                pass
        raise


def create_plan(config,out,engine,ion=None,source=None,maxbatch=100,*,fresh_output=False,overrides=None):
    if not engine.is_file() or not os.access(str(engine),os.X_OK):
        raise rt.AgentError("ENGINE_NOT_DEPLOYED",str(engine),
                            "Run the bundle root launch.py deploy or pass --engine <deployed ELF>.")
    run.verified_engine(engine)
    config_spec=ac.load_config(config)
    if overrides:
        config_spec=ac.AvalancheLibraryConfig.from_dict(configured(config_spec,overrides))
    if not 1<=maxbatch<=100:
        raise ValueError("batch size must be 1..100")

    def write_plan(directory):
        primary_grid=primary.generate(config_spec,directory/"primaries",source)
        effective=config
        if overrides:
            effective=directory/"config.json"
            write_json(effective,config_spec.to_dict())
        campaign=run.plan(effective,Path(primary_grid["path"]),directory/"CAMPAIGN.json",engine=engine,
                          ion_coefficients=ion,max_batch=maxbatch)
        return dict(campaign=campaign,primary_grid=primary_grid)

    if fresh_output:
        with new_plan_output(out) as directory:
            return write_plan(directory)
    return write_plan(out)


def publish(campaign,work,out,ledger=None):
    c=json.loads(campaign.read_bytes())
    if (work/"slurm").is_dir():
        account,qualified=run.account_slurm(work)
        if not qualified:
            raise ValueError("Bare scheduler ledger recorded; latest batch or private cleanup is unqualified")
        if ledger and file_pin(ledger)!=account:
            raise ValueError("Supplied ledger differs from exact live Slurm accounting")
    else:
        account=file_pin(ledger) if ledger else None
    cells=run.packed_cells(campaign,work)
    ref=publish_library(out,cells,c["binary"],file_pin(REFERENCE),account)
    reader=AvalancheLibraryReader(ref["path"],ref["sha256"])
    return ref,reader


def configured(cfg, overrides):
    doc=cfg.to_dict()
    doc["run"].update(overrides)
    return ac.AvalancheLibraryConfig.from_dict(doc).to_dict()


def quickstart(output,engine,mode,isa,overrides):
    began=time.monotonic()
    output.mkdir(parents=True,exist_ok=False)
    if engine is None:
        engine=output/"runtime/avalanche_3d_v3"
        build(engine,isa,mode)
    g2=write_json(output/"G2_BOUNDARY.json",dict(passed=True,cases=boundaries(engine,mode),**FLAGS))
    config=write_json(output/"config.json",configured(example("portable_prompt_demo"),overrides))
    planned=create_plan(Path(config["path"]),output,engine)
    c=Path(planned["campaign"]["path"])
    work=output/"results"
    ledger=run.run_local(c,work)
    ref,reader=publish(c,work,output/"library",Path(ledger["path"]))
    rows=[]
    for cell,src in reader.cells.items():
        angle=src["angles_deg"][0]
        for event in reader.roster(cell,admitted_only=True):
            row,body=reader.waveform(cell,event["id"],1900.,angle)
            rows.append(dict(cell_id=cell,event_id=row["id"],angle_deg=angle,status=row["status"],
                             waveform_bytes=len(body),metrics=row["metrics"]))
    for status in ("COMPLETE","TRUE_ZERO_PRIMARY"):
        if sorted(q["angle_deg"] for q in rows if q["status"]==status)!=[0.,20.]:
            raise ValueError("Both angles require a complete native waveform and a genuine zero")
    result=dict(library_index=ref,primary_grid=planned["primary_grid"],analytic_boundary_check=g2,
                native_engine=run.verified_engine(engine),events=rows,local_attempt=ledger,
                wall_s=time.monotonic()-began,engineering_demo=True,slurm_jobs=0,**FLAGS)
    result["quickstart_receipt"]=write_json(output/"AVALANCHE_QUICKSTART.json",result)
    return result


class Parser(argparse.ArgumentParser):
    def error(self,message):
        raise rt.AgentError("INVALID_ARGUMENT",message,"See launch.py schema --json or launch.py <command> --help.")


def arguments():
    p=Parser(description=__doc__)
    standard=Parser(add_help=False)
    standard.add_argument("--json",action="store_true")
    standard.add_argument("--env",choices=("auto","generic","cee"),default="auto")
    actions=p.add_subparsers(dest="command")
    def action(name,defs=()):
        q=actions.add_parser(name,parents=[standard])
        for key in defs:
            q.add_argument("--"+key,type=path,required=True)
        return q
    action("doctor")
    action("schema")
    def caps(q):
        q.add_argument("--rep-cap",type=int,help="Weighted representatives (2..65536, default 1024)")
        q.add_argument("--live-electron-cap",type=int,help="Weighted population guard (default 50000000, 0 disables)")
    q=action("presets")
    caps(q)
    q.add_argument("--name",choices=PRESETS)
    q.add_argument("--output",type=path)
    q=action("build")
    q.add_argument("--output",type=path)
    q.add_argument("--isa",choices=ISA,default="auto")
    q=action("plan")
    caps(q)
    q.description="Plan an avalanche campaign from a configuration and exact TrackHeed primaries."
    q.add_argument("--config",type=path,required=True,
                   help="Avalanche configuration JSON. Whitespace and key order do not affect its binding.")
    q.add_argument("--output",type=lambda value:Path(os.path.abspath(os.path.expanduser(value))),
                   required=True,help="New campaign directory. Existing paths are refused.")
    q.add_argument("--engine",type=path,
                   help="Deployed ELF. Overrides MRPCSIM_AVALANCHE_ENGINE and the default deployment cache.")
    q.add_argument("--primary-jsonl",type=path,action="append",
                   help="Repeat per shard under 4,000,000 bytes. One LF-terminated "
                        "P1_PRIMARY_BATCH_JSON_V03 record per line. Supply every requested angle. "
                        "If omitted, use the bundled 0 and 20 degree primaries for the 150 um / 90/5/5 gas setup.")
    q.add_argument("--ion-coefficients",type=path,
                   help="Ion coefficient CSV. Required with a custom collision data directory.")
    q.add_argument("--batch-size",type=int,default=100,
                   help="Events per native batch, 1 through 100 (default 100).")
    q=action("primaries",("config","output"))
    q.add_argument("--primary-jsonl",type=path,action="append")
    q=action("_worker",("plan","output"))
    q.add_argument("--resume",action="store_true")
    q.add_argument("--cpu",type=int)
    for verb in ("run","resume"):
        q=action(verb,("campaign","output"))
        q.add_argument("--backend",choices=("local","slurm"),default="local")
        q.add_argument("--workers",type=int,default=1)
        q.add_argument("--partition")
        q.add_argument("--wall-s",type=int)
        q.add_argument("--max-tasks-per-node",type=int,default=4)
    q=action("publish",("campaign","work","output"))
    q.add_argument("--ledger",type=path)
    q=action("quickstart",("output",))
    caps(q)
    q.add_argument("--engine",type=path)
    q.add_argument("--isa",choices=ISA,default="auto")
    q=action("verify")
    q.add_argument("--engine",type=path)
    q.add_argument("--library",type=path)
    args=p.parse_args()
    if args.command is None:
        p.error("Choose a command")
    return args


def cli():
    a=arguments()
    mode=rt.runtime_mode(a.env)
    act=a.command
    if act=="doctor":
        rt.validate_platform()
        return dict(python=sys.executable,platform=platform.machine(),mode=mode,compiler=rt.compiler(),
                    garfield=primary.discover_garfield(),slurm=bool(shutil.which("sbatch")),backend_default="local")
    if act=="schema":
        return schema()
    overrides={k:getattr(a,k) for k in ("rep_cap","live_electron_cap") if getattr(a,k,None) is not None}
    if act=="presets":
        if a.output and not a.name:
            raise ValueError("--output needs one preset --name")
        if a.name is None:
            return dict(presets={name:configured(example(name),overrides) for name in PRESETS})
        c=configured(example(a.name),overrides)
        return dict(config=c,config_file=write_json(a.output,c) if a.output else None)
    if act=="build":
        return build(a.output or engine_path(),a.isa,mode)
    if act=="plan":
        return create_plan(a.config,a.output,engine_path(a.engine),a.ion_coefficients,a.primary_jsonl,
                           a.batch_size,fresh_output=True,overrides=overrides)
    if act=="primaries":
        return dict(primary_grid=primary.generate(ac.load_config(a.config),a.output,a.primary_jsonl))
    if act=="_worker":
        return dict(terminal=run.execute(a.plan,a.output,resume=a.resume,cpu=a.cpu))
    if act in ("run","resume"):
        if a.backend=="local":
            return dict(backend="local",ledger=run.run_local(a.campaign,a.output,
                        resume=act=="resume",workers=a.workers))
        if not a.partition or a.wall_s is None:
            raise ValueError("Slurm backend requires --partition and --wall-s")
        return dict(backend="slurm",submission=run.submit_slurm(a.campaign,a.output,partition=a.partition,
                wall_s=a.wall_s,resume=act=="resume",max_tasks_per_node=a.max_tasks_per_node))
    if act=="publish":
        p,r=publish(a.campaign,a.work,a.output,a.ledger)
        return dict(library_index=p,cells=len(r.cells))
    if act=="quickstart":
        return quickstart(a.output,a.engine,mode,a.isa,overrides)
    fields={}
    for name in PRESETS:
        cfg=example(name)
        g=cfg.geometry
        target=1./(g.gap_m+g.bottom.thickness_m/g.bottom.er+g.top.thickness_m/g.top.er)
        if g.E_ref!=target:
            raise ValueError("planar reference mismatch")
        fields[name]=target
    for cap in (1024,2048,4096):
        raw=configured(cfg,dict(rep_cap=cap,live_electron_cap=0))
        run_policy=ac.AvalancheLibraryConfig.from_dict(raw).run
        if run_policy.rep_cap!=cap or run_policy.live_electron_cap!=0:
            raise ValueError("population controls did not round trip")
    result=dict(passed=True,reference_fields_per_m=fields,**FLAGS)
    if a.engine:
        result["native_boundaries"]=boundaries(a.engine,mode)
    if a.library:
        r=AvalancheLibraryReader(a.library)
        result.update(library_index=r.pin,verified_cells=len(r.cells))
        for cell,src in r.cells.items():
            for row in r.roster(cell,admitted_only=True):
                r.waveform(cell,row["id"],src["voltage_nodes_V"][0],src["angles_deg"][0])
    if not (a.engine or a.library):
        with tempfile.TemporaryDirectory(prefix="mrpc_av_verify_") as temporary:
            q=primary.hydrate_transport(Path(temporary)/"gas")
            result["transport_manifest_sha256"]=q["collision_manifest_sha256"]
            result["primary_fixtures"]=file_pin(primary.FIXTURES/"PRIMARY_FIXTURES.json")
    return result


if __name__=="__main__":
    try:
        doc=dict(cli(),status="ok")
    except KeyboardInterrupt:
        print(json.dumps(dict(status="error",code="INTERRUPTED",cause="User interrupt",
                              remediation="Use resume with the same campaign and results paths."),sort_keys=True))
        sys.exit(130)
    except rt.AgentError as error:
        doc=error.as_json()
    except (OSError,ValueError,TypeError,KeyError,RuntimeError,subprocess.SubprocessError) as error:
        doc=dict(status="error",code="AVALANCHE_OPERATION_FAILED",cause=str(error),
                 remediation="Check schema, exact table and engine paths, and checkpoint SHA before resuming.")
    print(json.dumps(doc,sort_keys=True,allow_nan=False))
    sys.exit(0 if doc["status"]=="ok" else 2)
