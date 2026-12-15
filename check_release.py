"""Check this fixed release allowlist, its hashes, and synthetic data provenance."""
from pathlib import Path
import hashlib
import json
import re
import sys
import tempfile
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from ppsc.synthetic import make_example
from ppsc.input_io import save_inputs

ALLOWED = {
    '.gitignore','README.md','METHOD_MAPPING.md','INPUT_SCHEMA.md',
    'LICENSE_NOTICE.md','REFERENCES.md','requirements.txt',
    'run_example.py','run_authorized_inputs.py','ppsc/__init__.py',
    'ppsc/analysis.py','ppsc/input_io.py','ppsc/synthetic.py',
    'tests/test_methods.py','examples/README.md','examples/synthetic_data.npz',
    'examples/synthetic_long_data.npz','examples/EXPECTED_RESULTS.md',
    'tools/check_release.py','SHA256SUMS.txt',
}


def main():
    errors = []
    patterns = [
        r'(?i)(?<![A-Z0-9])[A-Z]:[\\/]',        # absolute Windows paths, not https URLs
        r'(?i)Subject_ID|LogonName|criterion122|scl90_factors_source',
        r'(?i)THRESHOLDS\s*=\s*\{',           # removed normative configuration
        r'(?i)-----BEGIN .*PRIVATE KEY-----',
        r'\b(?:ghp_|github_pat_)[A-Za-z0-9_]{16,}',
        r'(?i)[A-Z0-9._%+-]+@[A-Z0-9.-]+\.[A-Z]{2,}',
    ]
    # The pattern strings above describe forbidden tokens; do not scan this
    # scanner's own source against itself.
    skip_parts = {'.git','__pycache__','.venv','venv','outputs'}
    present = set()
    for path in ROOT.rglob('*'):
        relative = path.relative_to(ROOT)
        if path.is_symlink():
            errors.append(f'Symlink not allowed: {relative.as_posix()}')
            continue
        if any(part in skip_parts for part in relative.parts) or not path.is_file():
            continue
        name = relative.as_posix()
        present.add(name)
        if name not in ALLOWED:
            errors.append(f'Unexpected file: {name}')
        if path.suffix != '.npz' and name != 'tools/check_release.py':
            text = path.read_text(encoding='utf-8')
            for pattern in patterns:
                if re.search(pattern,text):
                    errors.append(f'Potential sensitive content in: {name}')
                    break
    for name in ALLOWED-present:
        errors.append(f'Missing release file: {name}')

    with tempfile.TemporaryDirectory() as temporary:
        for profile,name in [('compact','synthetic_data.npz'),('long','synthetic_long_data.npz')]:
            reference = Path(temporary)/name
            save_inputs(reference,make_example(profile))
            with np.load(reference,allow_pickle=False) as expected, np.load(ROOT/'examples'/name,allow_pickle=False) as actual:
                if set(expected.files) != set(actual.files):
                    errors.append(f'Synthetic schema differs: {name}')
                for key in expected.files:
                    a,b = expected[key],actual[key]
                    same = np.array_equal(a,b,equal_nan=True) if a.dtype.kind in 'fc' else np.array_equal(a,b)
                    if not same:
                        errors.append(f'Synthetic generator mismatch: {name}:{key}')
                metadata = json.loads(str(actual['metadata']))
                if not all(re.fullmatch(r'toy_scale_\d+',s) for s in metadata['scale_names']):
                    errors.append(f'Non-toy labels in: {name}')

    checksums = ROOT/'SHA256SUMS.txt'
    if checksums.is_file():
        entries = {}
        for line in checksums.read_text(encoding='utf-8').splitlines():
            digest,name = line.split('  ',1)
            entries[name] = digest
        if set(entries) != ALLOWED-{'SHA256SUMS.txt'}:
            errors.append('Checksum manifest does not match the release allowlist')
        for name,digest in entries.items():
            if name not in ALLOWED or not (ROOT/name).is_file():
                errors.append(f'Invalid checksum entry: {name}')
            elif hashlib.sha256((ROOT/name).read_bytes()).hexdigest() != digest:
                errors.append(f'Checksum mismatch: {name}')
    if errors:
        print('\n'.join(errors))
        raise SystemExit(1)
    print(f'PASS: {len(ALLOWED)} allowed release files; both synthetic archives match their independent generators; hashes match.')
    print('No empirical input or instrument configuration is needed by this check.')


if __name__ == '__main__':
    main()
