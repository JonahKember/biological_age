"""Run the frozen scoring smoke test using synthetic rows and no NHANES data."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from score import score

values=pd.read_csv(ROOT/'model/example.csv')
for sex in ('male','female'):
    result=score(values,sex)
    assert not result.iloc[:2].isna().any().any()
    assert result.iloc[2].isna().all()
    np.testing.assert_allclose(result.iloc[:2].bio_age,values.iloc[:2].age+result.iloc[:2].delta_age)
    np.testing.assert_allclose(result.iloc[:2].drop(columns=['bio_age','delta_age']).sum(axis=1),
                               result.iloc[:2].delta_age)
print('Verified the frozen male and female scorers, partial panels and empty panels.')
