"""Run the method on inputs already prepared under the user's own permissions."""
import argparse
from pathlib import Path
from ppsc import analyze
from ppsc.input_io import load_inputs


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True,help='Private NPZ conforming to INPUT_SCHEMA.md')
    parser.add_argument('--output',type=Path,required=True,help='Private output directory outside this repository')
    parser.add_argument('--rscript',type=Path,help='Optional Rscript for the original Welch test backend')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    out = args.output.resolve()
    if out == root or root in out.parents:
        parser.error('Authorized-input outputs must be stored outside the public repository')
    print('Running authorized private inputs locally; do not upload inputs or outputs.',flush=True)
    analyze(load_inputs(args.input),out,rscript=args.rscript)
