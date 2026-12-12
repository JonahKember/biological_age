# NiaAge

Fit NiaAge from a training cohort with age, mortality follow-up and biomarker
measurements, or apply the frozen manuscript model to a new CSV. NiaAge combines
signed biomarker contributions in years with chronological age.

## Apply the fitted model

With Python 3.10:

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-score.txt
python score.py --sex male model/example.csv scores.csv
python scripts/check_score.py
```

The input needs an `age` column in years and one column per measured biomarker,
named by its code in [the biomarker dictionary](model/biomarker_info.csv).
Use the underlying measurement units before logs. The CLI applies the indicated
natural-log transformations. Use `--prepared` if the inputs already use the
model's transformations. Derived markers, including the comorbidity index and
surplus NT-proBNP, must use the definitions in the NHANES preparation source.

The result gives the individual signed contributions, `delta_age` (their sum),
and `bio_age` (age plus `delta_age`). The scorer renormalizes the weights over
measured markers with positive weight. If a row has no such marker, the score is
missing. The example rows are synthetic. The files under `model/` hold the
fitted parameters.

## Refit the manuscript model

The fit was developed separately for males and females in NHANES 1999–2000.
On macOS or Linux, create the Python/R environment with
[Miniforge](https://github.com/conda-forge/miniforge):

```sh
conda env create -f environment.yml
conda activate niaage
Rscript scripts/install_r.R
```

Download and extract Supplementary Data 1 from
[Fong et al. (2025), LinAge2](https://doi.org/10.1038/s41514-025-00221-4).
Use the directory containing `linAge2.R` and `mergedDataNHANES9902.csv`.

```sh
python prepare_nhanes.py /path/to/extracted/linage2_code data/nhanes_train.csv
python fit.py data/nhanes_train.csv --output-dir fitted
python score.py --sex male --model-dir fitted model/example.csv scores.csv
```

The preparation script uses the source archive's variable definitions and
cleaning, selects NHANES 1999–2000 and ages 40–85, converts months to years, and
applies the model's log transforms. It yields 2,082 training participants.
A fit with the archived study inputs retains 47 biomarkers for males and 46 for
females. The fit writes sex-specific model files and a weight table into
`fitted/`. Use `--jobs 1` to fit the two models sequentially.

To fit from your own prepared training cohort, supply `gender` (`male` or
`female`), `age` and `follow_up` in years, and `MORTSTAT` (1 for death and 0
for censoring), along with all 55 biomarker columns in their model units and
transformations. The fitter expects one complete training row per person and
rejects data carrying any `split` value other than `train`. An optional
`SEQN` column is checked for uniqueness.

The fitter estimates a penalized time-varying mortality association for each
marker. It compares cumulative hazards at observed and age-expected marker
values over the full modeled follow-up. Each marker gets a starting weight
equal to the square root of its positive training C-index gain over age alone.
We divide by one plus the sum of Spearman correlations above 0.30 with other
retained markers and normalize weights within sex. The weighted average is
converted to years using the training Cox coefficient and a 7.55-year mortality
doubling time.

The fitting scripts and CLI are for research use. The fitted model files hold
surfaces and weights without participant-level records.
