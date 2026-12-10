"""Authenticate reference inputs and compare separately regenerated calibration tables."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def equivalent(reference, observed, name):
    if reference == observed:
        return True
    strict = {'design', 'delta', 'cc', 'structure', 'seed', 'historical', 'series', 'method',
              'n', 'rejected', 'rejected_strict', 'at_005', 'increment', 'decrement',
              'label', 'actual_model_n', 'partitions', 'assignments', 'complemented',
              'partition', 'orientations', 'complements'}
    if name in strict:
        return False
    try:
        return math.isclose(float(reference), float(observed), rel_tol=1e-10, abs_tol=1e-10)
    except (ValueError, TypeError):
        return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result_dir', type=Path)
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent
    root = folder.parents[1]
    pins = json.loads((folder/'source_hashes.json').read_text())
    for relative, expected in pins.items():
        if digest(root/relative) != expected:
            raise ValueError(f'Changed source or deposited result: {relative}')
    for ref in sorted((folder/'out').glob('*.csv')):
        with ref.open() as f, (args.result_dir/ref.name).open() as g:
            expected_reader, actual_reader = csv.DictReader(f), csv.DictReader(g)
            if expected_reader.fieldnames != actual_reader.fieldnames:
                raise ValueError(f'Changed header in {ref.name}')
            expected, actual = list(expected_reader), list(actual_reader)
        if len(actual) != len(expected):
            raise ValueError(f'Changed row count in {ref.name}')
        for i, (left, right) in enumerate(zip(expected, actual), 1):
            for name in left:
                if not equivalent(left[name], right[name], name):
                    raise ValueError(f'{ref.name} row {i}, {name}: {left[name]} vs {right[name]}')
        print(f'{ref.name}: {len(expected)} rows agree')


if __name__ == '__main__':
    main()
