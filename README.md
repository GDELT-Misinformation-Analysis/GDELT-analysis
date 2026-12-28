# GDELT misinformation-related news coverage analysis

This repository contains the collected and validated GDELT 2.1 archive sample and reproducible quantitative analysis for October–December 2019, 2020 and 2022. The project examines news coverage about misinformation or disinformation in the selected periods. It does not identify verified false claims or perpetrators.

## Repository contents

- `COLLECTION.md`: data source, time-block sampling, archive fallback procedure, inclusion rules, data dictionary and collection limitations.
- `RESULTS.md`: research questions, hypotheses, methods, key results, robustness checks, limitations and method references.
- `data_final/`: validated datasets, coverage denominators, archive manifest, initial/effective sampling plans and collection audit.
- `data/`: official GDELT FIPS country name lookup and source URL.
- `collect_gdelt.py`, `repair_collection.py`, `validate_collection.py`: reproducible archive collection and data validation workflow. Re-fetching original data requires internet access and may take time; historical availability can change. The exact source URLs and archive checksums are retained, rather than bundling gigabytes of raw archives.
- `GDELT_Collection_Validation.ipynb`: executed collection validation notebook.
- `analysis.py`: full quantitative analysis and figure generation from the supplied data.
- `GDELT_Analysis.ipynb`: executed analysis notebook with results and figures, using `analysis.py`.
- `analysis_qa.py`: independent numerical and output checks.
- `outputs/`: detailed descriptive tables, hypothesis tests, coefficients, cluster-robust contrasts, sensitivity analyses, TF-IDF and NMF results, geographical and co-mention network tables and validation logs.
- `figures/`: 11 high-resolution research figures.
- `requirements.txt`: Python package versions used to run the statistical analysis.

## Reproduce analysis (no extra data download required)

```bash
python -m pip install -r requirements.txt
python analysis.py
python analysis_qa.py
```

Or open and execute `GDELT_Analysis.ipynb` in a Python 3 Jupyter kernel from the repository root. The code reads the supplied data files and regenerates tables and figures. All main estimators, contrasts, confidence intervals, network counts and NLP outputs are computed from the actual records. See `RESULTS.md` for interpretation, especially the weaker matched-date 2022 contrast, inconclusive primary tone/digital hypotheses and weak semantic coherence of short headline topics. The analysis uses no Kaggle data.

The original archive extraction can be rerun separately with `python collect_gdelt.py`, `python repair_collection.py`, and `python validate_collection.py`; the logs document missing historical archives. Do not treat unavailable archive slots as zero coverage. The full project uses the supplied aggregate coverage and candidate extracts, not all raw archives.

## Additional measurement sensitivity

The supplementary notebook `GDELT_Measurement_Sensitivity.ipynb` and script `additional_checks.py` compare the headline-only indicator, theme-only indicator among articles with theme metadata and combined indicator among articles with theme metadata. All three use the same adjusted logistic model as the primary analysis. The omnibus p-values are Holm-adjusted across the three supplementary models, separately from the primary hypotheses. The script also calculates country mention proportions among articles with location metadata by comparison year.

Run `python additional_checks.py` to reproduce the four supplementary CSV outputs in `outputs/`. The original three primary hypothesis tests and their results are unchanged.
