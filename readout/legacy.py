"""Inherited v2 production and delivery commands with isolated output.

The archived v2 training inputs and qualification records are referenced by
hash. The local module closure performs any explicitly requested new run.
All new receipts live in signals_v3_4stack_v3_1_verify/legacy.
"""

import argparse
import json
from pathlib import Path, PurePosixPath, PureWindowsPath
import sys

RELEASE = Path(__file__).resolve().parent
BUNDLE = RELEASE/"legacy_v2"
PROJECT = RELEASE.parents[1]
OLD = PROJECT/"mrpcsim_runs/signals_v3_4stack_v2_cosmic"
RUN = PROJECT/"mrpcsim_runs/signals_v3_4stack_v3_1_verify/legacy"
OLD_AUTHOR_SHA = "dca08387c61397d3fa3069c981632b177b58eb46378d2da50b337a0c67a54f85"
OLD_WORKF_SHA = "82e2e2b3695c285fd341b77fb557235f9fa809402456c4fd57ea229d41770449"
OLD_PREFLIGHT_SHA = "bda6fb48b6018a87075db1e5d6ec61a526f858c13b40d491a2c398fac13ad36d"
BASELINE_PROOFS = ("track_index","tracks","electronics","copper","copper_independent",
                   "contour_integration","tuner_verification")
SHARED = ("launch.py","legacy.py","tune_stage2.py","tune_electronics.py",
          "electronics_reference.py","electronics_lp2.py")
BUNDLED = ("closeout.py","copper.py","cosmic_gen.py","delivery.py","em4.py",
           "inclined.py","io_v2.py","job.sh","mtl4.py","production.py","replay_inputs.py",
           "stage2_run.py","stage2_synthesis.py","tracks.py","v2bank.py","v2wave.py")


def _preflight(args):
    from io_v2 import FLAGS, document, publish_json, read
    from closeout import PREFLIGHT
    a, author = document(OLD/"V2_AUTHOR_SUMMARY.json")
    f, reviewed = document(OLD/"WORKF_SIGNALS_V3_4STACK_V2_AUDIT.json")
    if (author["sha256"]!=OLD_AUTHOR_SHA or reviewed["sha256"]!=OLD_WORKF_SHA
            or f["passed"] is not True or any(f["author_artifact"][k]!=v for k,v in author.items())
            or a["preflight"]["sha256"]!=OLD_PREFLIGHT_SHA):
        raise ValueError("prior independent v2 compatibility basis differs")
    q, old_gate = document(a["preflight"]["path"],a["preflight"])
    if q["production_gate_passed"] is not True or q["laplace_shift_per_s"]!=540000000.:
        raise ValueError("prior v2 numerical release differs")
    proofs = {name:q["proofs"][name] for name in BASELINE_PROOFS}
    proofs.update(qualified_v2_author=author,qualified_v2_independent=reviewed,qualified_v2_gate=old_gate)
    for name,pin in proofs.items():
        path = Path(pin["path"])
        if not path.is_absolute() or OLD not in path.resolve().parents:
            raise ValueError("invalid legacy proof origin: "+name)
        read(path,pin)
    for name,path in (("copper",args.copper),("tracks",args.tracks),("tuner_verification",args.tuner),
                      ("contour_integration",args.contour_check),("copper_independent",args.numeric_readback)):
        if path is not None and path.resolve() != Path(proofs[name]["path"]):
            raise ValueError("this compatibility command accepts only the previously validated "+name)
    if not 50<=args.slab<=144 or 1000%args.slab or not 0<args.wall_seconds<=10800:
        raise ValueError("slab must divide 1000 and be in [50,144]; wall time must be <=10800 seconds")
    import stage2_synthesis
    stage2_synthesis.model_origins()
    source_files = [RELEASE/name for name in SHARED]
    source_files.extend(BUNDLE/name for name in BUNDLED)
    pins = {str(p):read(p)[1] for p in source_files}
    state = dict(execution_root=str(RUN), production_gate_passed=True,
                 proofs=proofs, source_pins=pins, laplace_shift_per_s=540000000.,
                 event_slab=args.slab, slurm_wall_s=args.wall_seconds,slurm_memory_MiB=15200,
                 exact_group_count=4, inclined_events_per_group=5000, vertical_events_per_group=1250,
                 fresh_independent_audit_for_compatibility_rerun_required=True, **FLAGS)
    if args.check_only:
        print(json.dumps(dict(read_only_passed=True, directory=str(RELEASE), output_root=str(RUN),
                              checked_sources=len(pins), checked_read_only_proofs=len(proofs),
                              approved_contour_per_s=state["laplace_shift_per_s"],
                              slurm_submissions=0),sort_keys=True))
    else:
        print(publish_json(PREFLIGHT,state))


def main(mode,argv):
    if str(BUNDLE) not in sys.path:
        sys.path.insert(0,str(BUNDLE))
    if mode=="run":
        from production import main as worker
        return worker(argv)
    parser = argparse.ArgumentParser(prog="launch.py "+mode,description=__doc__)
    if mode=="preflight":
        parser.add_argument("--check-only",action="store_true",help="Verify closure and previous gates without writing.")
        parser.add_argument("--wall-seconds",type=int,default=10800)
        parser.add_argument("--slab",type=int,default=100)
        for option in ("--copper","--tracks","--tuner","--contour-check","--numeric-readback"):
            parser.add_argument(option,type=Path,help="Optional exact previously qualified v2 artifact.")
    elif mode=="mirror":
        parser.add_argument("--destination",required=True,help="Absolute final folder recorded in the portable mirror manifest.")
    args = parser.parse_args(argv)
    if mode=="preflight":
        return _preflight(args)
    if mode=="finalize":
        from delivery import finalize
        return finalize()
    if mode=="mirror":
        from delivery import mirror
        destination = args.destination
        declared = PureWindowsPath(destination) if PureWindowsPath(destination).is_absolute() else PurePosixPath(destination)
        if not declared.is_absolute() or ".." in declared.parts:
            parser.error("destination must be an explicit absolute folder without '..'")
        return mirror(str(declared))
    from closeout import SUBMISSIONS, accounts, status, submit
    if mode=="status" and not SUBMISSIONS.is_file():
        print("No registered v2 compatibility group in "+str(RUN))
        return
    return {"submit":submit,"status":status,"account":accounts}[mode]()
