"""Run the original and independently reconstructed soils on the same E10 masks."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from shutil import copy2, copytree
from tempfile import TemporaryDirectory
import sys

import numpy as np
import pandas as pd

ANALYSIS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ANALYSIS / 'plaps'))
from run_plaps import RES, prepare_master, simulate, weather_for


def assert_same_baseline(result, verified):
    with np.load(result) as new, np.load(verified) as old:
        for key in ('channels', 'dates', 'flow'):
            np.testing.assert_array_equal(new[key], old[key], err_msg=f'{result}: {key}')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--exe', type=Path, required=True)
    parser.add_argument('--reconstructed-soils', type=Path, required=True)
    parser.add_argument('--original-m511', type=Path, required=True)
    parser.add_argument('--reconstructed-m511', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--jobs', type=int, required=True)
    args = parser.parse_args()

    if args.jobs < 1:
        parser.error('--jobs must be positive')
    for path in (args.exe, args.reconstructed_soils, args.original_m511, args.reconstructed_m511):
        if not path.is_file():
            parser.error(f'Missing input: {path}')
    masks = pd.read_csv(ANALYSIS / 'e10_tread/e10_masks.csv')['mask'].astype(int).sort_values().tolist()
    if len(masks) != 72 or len(set(masks)) != 72 or masks[-1] != 511:
        raise ValueError('Expected 71 unique reduced networks and m511')
    assignment = pd.read_csv(RES / '06_雨量分配_442氣象點/最近站_442氣象點分配_511組.csv', index_col='氣象點')

    args.output.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory(prefix='rgns_soil_e10_') as root, ThreadPoolExecutor(args.jobs) as pool:
        root = Path(root)
        original = root / 'original'
        original.mkdir()
        prepare_master(original)
        weather = {mask: weather_for(original / 'weather-sta.cli', assignment, mask) for mask in masks}
        reconstructed = root / 'reconstructed'
        copytree(original, reconstructed)
        copy2(args.reconstructed_soils, reconstructed / 'soils.sol')
        modes = {'original': (original, args.original_m511),
                 'reconstructed': (reconstructed, args.reconstructed_m511)}
        for name in modes:
            (args.output / name).mkdir()

        def run_case(name, mask):
            master, _ = modes[name]
            simulate((args.exe.resolve(), master, args.output / name, 0.0, mask, weather[mask]))
            print(f'完成 {name} m{mask:03d}', flush=True)

        baseline_jobs = {name: pool.submit(run_case, name, 511) for name in modes}
        for name, job in baseline_jobs.items():
            job.result()
            assert_same_baseline(args.output / name / 'm511.npz', modes[name][1])
        print('兩次 m511 完全重現各自 295 河段 × 2,373 日核對檔，開始成對減站批次。', flush=True)

        jobs = [pool.submit(run_case, name, mask) for mask in masks[:-1] for name in modes]
        for job in jobs:
            job.result()


if __name__ == '__main__':
    main()
