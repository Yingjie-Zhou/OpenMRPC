"""Self-contained CEE entry point for the four-stack readout."""

import argparse
from pathlib import Path
import sys


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=("info","verify","run","tune-v2","tune-v3","verify-v3",
                                      "preflight","submit","status","account","finalize","mirror"))
    tokens=sys.argv[1:] if argv is None else argv
    mode=p.parse_args(tokens[:1]).command
    rest=tokens[1:]
    if mode=="tune-v2":
        if rest==["--regression"]:
            from regression_v2 import main as go
            go()
        else:
            from tune_stage2 import main as go
            go(rest)
    elif mode=="tune-v3":
        from tune_v3 import cli_main
        cli_main(rest)
    elif mode=="verify-v3":
        from verify_v3 import main as go
        go(rest)
    elif mode in ("info","verify"):
        from release_v3 import describe
        describe(Path(__file__).resolve().parent, verify=(mode=="verify"))
    else:
        from legacy import main as go
        go(mode,rest)


if __name__=="__main__":
    main()
