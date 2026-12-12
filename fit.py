"""Fit the manuscript NiaAge model from a prepared training cohort."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

# Avoid nested BLAS parallelism when fitting both models together.
for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(variable,'1')

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from pygam import LinearGAM, s
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
DURATION, EVENT = 'follow_up', 'MORTSTAT'
MRDT = 7.55
PERFORMANCE_EXPONENT = .5
CORRELATION_CUTOFF = .30


def cox_coefficients(x, time, event, nonnegative_marker=False):
    """Maximize Breslow partial likelihood with an optional nonnegative marker effect."""
    x = np.asarray(x).reshape(len(time), -1)
    scale = x.std(axis=0)
    if scale[0] < 1e-12:
        raise ValueError('Chronological age is constant')
    if nonnegative_marker and scale[-1] < 1e-12:
        return np.r_[cox_coefficients(x[:,:-1], time, event), 0.]
    z = (x - x.mean(axis=0)) / scale
    order = np.argsort(-time, kind='stable')
    z, time, event = z[order], time[order], event[order].astype(bool)
    risk_end = (np.searchsorted(-time, -time, side='right') - 1)[event]

    def objective(beta):
        linear = z @ beta
        shift = linear.max()
        risk = np.exp(linear - shift)
        totals = np.cumsum(risk)[risk_end]
        loglik = (linear[event] - shift - np.log(totals)).mean()
        expected = np.cumsum(risk[:,None] * z, axis=0)[risk_end] / totals[:,None]
        gradient = (z[event] - expected).mean(axis=0)
        return -loglik, -gradient

    bounds = [(None,None)] * z.shape[1]
    if nonnegative_marker:
        bounds[-1] = (0,None)
    initial = np.zeros(z.shape[1])
    result = minimize(objective, initial, method='L-BFGS-B', jac=True, bounds=bounds,
                      options={'ftol':1e-13,'gtol':1e-9,'maxiter':200})
    if not result.success:
        gradient = objective(result.x)[1]
        if nonnegative_marker and result.x[-1] <= 1e-10:
            gradient[-1] = min(gradient[-1],0)
        if np.max(np.abs(gradient)) > 1e-7:
            result = minimize(objective, result.x, method='SLSQP', jac=True, bounds=bounds,
                              options={'ftol':1e-12,'maxiter':300})
            if not result.success:
                raise RuntimeError(result.message)
    return result.x / scale


def train_weights(training, delta):
    age, time, event = [training[key].to_numpy() for key in ('age', DURATION, EVENT)]
    age_only = age * cox_coefficients(age, time, event)[0]
    age_c = concordance_index(time, -age_only, event)
    gains = []
    for marker in delta.T:
        design = np.column_stack((age, marker))
        beta = cox_coefficients(design, time, event, nonnegative_marker=True)
        gain = concordance_index(time, -(design @ beta), event) - age_c if beta[-1] > 1e-10 else 0.
        gains.append(gain)

    gains = np.asarray(gains)
    keep = gains > 1e-12
    if not keep.any():
        raise ValueError('No biomarker improves training concordance beyond age')
    correlations = pd.DataFrame(delta[:,keep]).corr(method='spearman').fillna(0).to_numpy().copy()
    np.fill_diagonal(correlations, 0)
    divisor = 1 + np.where(correlations > CORRELATION_CUTOFF, correlations, 0).sum(axis=1)
    weights = np.zeros(len(gains))
    weights[keep] = gains[keep] ** PERFORMANCE_EXPONENT / divisor
    weights /= weights.sum()
    return weights, gains


def fit_sex(training, sex, info):
    features = info.index.to_list()
    columns = ['age', DURATION, EVENT, *features]
    training = training[columns].astype(float)
    if not np.isfinite(training.to_numpy()).all():
        raise ValueError(f'{sex}: the training cohort must have complete finite inputs')
    if training.empty or not training[EVENT].isin([0,1]).all() or training[EVENT].nunique() < 2:
        raise ValueError(f'{sex}: require both deaths and censoring and a binary MORTSTAT')
    if training[DURATION].lt(0).any() or not training[DURATION].gt(0).any():
        raise ValueError(f'{sex}: require nonnegative follow-up and at least one positive duration')

    with TemporaryDirectory(prefix=f'niaage-{sex}-') as tmp:
        tmp = Path(tmp)
        training.to_csv(tmp/'training.csv',index=False)
        (tmp/'features.txt').write_text('\n'.join(features)+'\n')
        subprocess.run([os.environ.get('RSCRIPT','Rscript'),str(ROOT/'scripts/fit_hazards.R'),
                        str(tmp/'training.csv'),str(tmp/'features.txt'),str(tmp)],check=True)
        grids, estimates = {}, []
        for feature in features:
            fitted = pd.read_csv(tmp/f'{feature}.csv')
            values, hazard = fitted.x.to_numpy(), fitted.h.to_numpy()
            observed = training.loc[training[DURATION].gt(0),['age', feature]]
            lo, hi = observed[feature].quantile([.025,.975])
            observed = observed[observed[feature].between(lo,hi)]
            ages = np.arange(observed.age.min(), observed.age.max(), 1.)
            expected = LinearGAM(s(0),lam=5000).fit(observed[['age']].to_numpy(),
                                                   observed[feature].to_numpy()).predict(ages)
            reference = np.interp(expected, values, hazard)
            grid = MRDT * np.log2(np.maximum(hazard[:,None],1e-9) / np.maximum(reference,1e-9))
            estimator = RegularGridInterpolator((values, ages),grid)
            estimates.append(estimator((
                np.clip(training[feature],values.min(),values.max()),
                np.clip(training.age,ages.min(),ages.max()),
            )))
            grids[feature] = values, ages, grid

    delta = np.column_stack(estimates)
    weights, gains = train_weights(training,delta)
    mean = delta @ weights
    fitted = CoxPHFitter().fit(training[[DURATION,EVENT]].assign(weighted_mean=mean),DURATION,EVENT)
    years = fitted.params_.weighted_mean * MRDT / np.log(2)
    if not np.isfinite(years) or years <= 0:
        raise ValueError(f'{sex}: conversion to years must be positive')
    fields = dict(features=info.index.to_numpy(dtype=str),weights=weights,
                  log=info.log_transform.to_numpy(dtype=bool),years=np.asarray(years))
    for feature, weight in zip(features,weights):
        if weight > 0:
            for name, data in zip(('x','age','delta'),grids[feature]):
                fields[f'{feature}_{name}'] = data
    table = pd.DataFrame(dict(sex=sex,feature=features,training_c_gain=gains,weight=weights))
    return fields, table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('training',type=Path,help='Prepared training-only CSV')
    parser.add_argument('--output-dir',type=Path,default=Path('fitted'))
    parser.add_argument('--jobs',type=int,choices=[1,2],default=2)
    args = parser.parse_args()
    data = pd.read_csv(args.training)
    if 'split' in data and not data.split.eq('train').all():
        raise ValueError('Provide training rows only')
    if not data.gender.isin(['male','female']).all():
        raise ValueError('The gender column must contain male or female')
    if 'SEQN' in data and not data.SEQN.is_unique:
        raise ValueError('Training participant identifiers must be unique')
    info = pd.read_csv(ROOT/'model/biomarker_info.csv').set_index('feature')
    sexes = ('male','female')
    with ThreadPoolExecutor(max_workers=args.jobs) as workers:
        jobs = [workers.submit(fit_sex,data[data.gender.eq(sex)],sex,info) for sex in sexes]
        results = [task.result() for task in jobs]

    args.output_dir.mkdir(parents=True,exist_ok=True)
    tables=[]
    for sex,(fields, table) in zip(sexes,results):
        destination = args.output_dir/f'{sex}.npz'
        temporary = destination.with_name(f'.{sex}.npz')
        np.savez_compressed(temporary,**fields)
        temporary.replace(destination)
        tables.append(table)
        print(f'{sex}: {table.weight.gt(0).sum()} biomarkers retained')
    pd.concat(tables,ignore_index=True).to_csv(args.output_dir/'weights.csv',index=False)


if __name__ == '__main__':
    main()
