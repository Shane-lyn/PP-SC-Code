"""Run only the included, independently generated synthetic example."""
import argparse
from pathlib import Path
from ppsc import analyze
from ppsc.input_io import load_inputs


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('outputs/synthetic'))
    parser.add_argument('--quick',action='store_true',
                        help='Use 20 instead of 1000 bootstrap resamples; algorithm demonstration only')
    parser.add_argument('--long',action='store_true',
                        help='Use 180 fictional items, seven scales and six latent dimensions')
    parser.add_argument('--rscript',type=Path,help='Optional Rscript for the original Welch test backend')
    args = parser.parse_args()
    filename = 'synthetic_long_data.npz' if args.long else 'synthetic_data.npz'
    study = load_inputs(Path(__file__).parent/'examples'/filename)
    print('SYNTHETIC EXAMPLE ONLY: does not reproduce the empirical paper results.',flush=True)
    analyze(study,args.output,bootstrap_reps=20 if args.quick else 1000,rscript=args.rscript)
    print('Finished synthetic example. Aggregate outputs:',args.output,flush=True)
