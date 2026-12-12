"""Prepare the published NHANES 1999–2000 training cohort for fit.py."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def build_cohort(folder):
    """Use LinAge2's public preparation through its complete-case selection."""
    original = (folder/'linAge2.R').read_text()
    age_setting = 'ageUpper <- paras[(paras[,"pName"]=="upperAgeLimit"),"pValue"]'
    normalization = '## III) NORMALIZATION  ##'
    if original.count(age_setting)!=1 or original.count(normalization)!=1:
        raise ValueError('Use the LinAge2 Supplementary Data 1 archive cited in README.md')
    code = original.split(normalization)[0].rsplit('#########################',1)[0]
    code = code.replace(age_setting, age_setting+'\nageLower <- 20\nageUpper <- 85')
    code += '\nwrite.csv(dataMat, file="niaage-complete.csv", row.names=FALSE)\n'
    (folder/'prepare_niaage.R').write_text(code)
    subprocess.run([os.environ.get('RSCRIPT','Rscript'),'prepare_niaage.R'],cwd=folder,
                   stdin=subprocess.DEVNULL,check=True)

    features = pd.read_csv(ROOT/'model/biomarker_info.csv')
    source = pd.read_csv(folder/'mergedDataNHANES9902.csv',index_col=0)
    original_outcomes = source.loc[source.yearsNHANES.eq(9900),
                                 ['SEQN','RIDAGEEX','RIAGENDR','PERMTH_EXM','MORTSTAT']]
    cleaned = pd.read_csv(folder/'niaage-complete.csv')
    data = original_outcomes.merge(cleaned,on='SEQN',validate='one_to_one').dropna()
    data = data.rename(columns={'RIDAGEEX':'age','RIAGENDR':'gender','PERMTH_EXM':'follow_up'})
    data[['age','follow_up']] = data[['age','follow_up']] / 12
    data['gender'] = data.gender.map({1:'male', 2:'female'})
    data = data.loc[data.age.between(40,85)].copy()
    transform = features.loc[features.log_transform,'feature'].to_list()
    data[transform] = np.log(data[transform])
    if data.gender.value_counts().to_dict() != {'male':1047,'female':1035}:
        raise RuntimeError('Training counts differ from the archived manuscript cohort')
    return data[['SEQN','gender','age','follow_up','MORTSTAT',*features.feature]].assign(split='train')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('linage2_archive',type=Path,help='Extracted archive directory containing linAge2.R')
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix='niaage-cohort-') as tmp:
        folder = Path(tmp)/'linage2'
        shutil.copytree(args.linage2_archive,folder)
        data = build_cohort(folder)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    data.to_csv(args.output,index=False)
    print(f'Prepared {len(data):,} training participants in {args.output}')


if __name__ == '__main__':
    main()
