"""Score measured biomarkers with the frozen manuscript NiaAge model."""
from pathlib import Path
import argparse

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

MODEL_DIR = Path(__file__).resolve().parent / 'model'


def score(values, sex, *, prepared=False, model_dir=MODEL_DIR):
    """Preserve row order. Renormalize over measured biomarkers with positive weight."""
    if sex not in ('male','female'):
        raise ValueError('sex must be male or female')
    age = pd.to_numeric(values['age'], errors='raise').to_numpy(dtype=float)
    output = pd.DataFrame(index=values.index)
    denominator = np.zeros(len(values))
    with np.load(Path(model_dir) / f'{sex}.npz', allow_pickle=False) as model:
        for feature, weight, log_transform in zip(model['features'], model['weights'], model['log']):
            if weight == 0 or feature not in values.columns:
                output[feature] = 0.
                continue
            x = pd.to_numeric(values[feature], errors='raise').to_numpy(dtype=float)
            if log_transform and not prepared:
                if (x <= 0).any():
                    raise ValueError(f'{feature} must be positive before log transformation')
                x = np.log(x)
            use = np.isfinite(x) & np.isfinite(age)
            x_grid, age_grid = model[f'{feature}_x'], model[f'{feature}_age']
            predict = RegularGridInterpolator((x_grid, age_grid), model[f'{feature}_delta'])
            contribution = np.zeros(len(values))
            contribution[use] = weight * predict((
                np.clip(x[use], x_grid.min(), x_grid.max()),
                np.clip(age[use], age_grid.min(), age_grid.max()),
            ))
            output[feature] = contribution
            denominator[use] += weight
        output = output.div(np.where(denominator>0, denominator, np.nan), axis=0) * float(model['years'])
    delta = output.sum(axis=1, min_count=1)
    return output.assign(delta_age=delta, bio_age=age+delta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sex', choices=['male','female'], required=True)
    parser.add_argument('--prepared', action='store_true',
                        help='Input values are already in the model transformations and units')
    parser.add_argument('--model-dir', type=Path, default=MODEL_DIR)
    parser.add_argument('input', type=Path, help='CSV with age in years and biomarker codes as headers')
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    values = pd.read_csv(args.input)
    result = score(values,args.sex,prepared=args.prepared,model_dir=args.model_dir)
    if 'SEQN' in values:
        result.insert(0,'SEQN',values.SEQN)
    result.to_csv(args.output,index=False)


if __name__=='__main__':
    main()
