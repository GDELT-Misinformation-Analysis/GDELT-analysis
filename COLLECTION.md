# GDELT news coverage dataset: October–December 2019, 2020 and 2022

## Research scope and data source

This quantitative research dataset describes media coverage of misinformation and disinformation-related topics, not a catalogue of verified false claims or cyber incidents. GDELT Global Knowledge Graph (GKG 2.1) supplies structured article metadata. The original archives were downloaded directly using Python; Kaggle data are not used. The three comparison periods are 1 October–31 December 2019, 2020 and 2022 (92 calendar days per selected year; 276 days). October–December provides a common seasonal window after GDELT introduced headline metadata in September 2019. The selected years represent distinct historical comparison periods; 2021 is outside the study scope. They do not represent a continuous annual series or establish causal effects.

Official sources:
- GDELT Project data and access: https://www.gdeltproject.org/data.html
- GKG 2.1 data codebook: https://data.gdeltproject.org/documentation/GDELT-Global_Knowledge_Graph_Codebook-V2.1.pdf
- Archive base: https://data.gdeltproject.org/gdeltv2/
- Article title extraction: https://blog.gdeltproject.org/unescaping-article-titles-in-the-gkg-2-0/
- GKG theme lookup: https://blog.gdeltproject.org/new-november-2021-gkg-2-0-themes-lookup/

## Sampling and collection procedures

The potential calendar frame contains 276 × 96 = 26,496 15-minute UTC slots, but not every archive is published or available. The study uses a stratified temporal sample rather than a full census. Each day has four six-hour blocks (00:00–05:59, 06:00–11:59, 12:00–17:59, 18:00–23:59 UTC). One 15-minute slot was selected uniformly within each block with Python seed 1783, creating 1,104 planned requests. The same rule applies to each year. Sampling was not restricted to dates with known prominent news events.

A substantial difference in historical archive availability was identified during extraction, particularly in 2020. After the initial extraction, the availability-only fallback procedure tested up to eight deterministically shuffled unused slots in the same day and six-hour block for each unavailable initial archive, and retained the first HTTP HEAD 200 result. It did not inspect article content or match counts when selecting a replacement. Only affected days were reprocessed to preserve deduplication across all sampled batches. The initial and effective plans, full archive manifests, and all tested fallback requests are retained. Failed final requests are not treated as zero article observations. A day with no valid archive is missing, not a day with zero coverage. Day-level rates remain undefined where no eligible records exist. Complete-four-batch days are marked for sensitivity analysis. Even after fallback, coverage may differ across years; the findings represent sampled, accessible archive material only.

## Article screening and cleaning

An eligible observation is a title-bearing HTTP(S) web record from the standard GKG archive whose identifier has no translation marker `-T`. This operational restriction uses GDELT's marker, not independent language detection; it does not prove every record is written in English. The archive date is the GKG sampling date, not a verified event occurrence date. HTML entity encoding in the headline is decoded. URLs are normalised conservatively by lowercasing the URL scheme and host and removing fragments, retaining paths and query parameters. Multiple records with the same normalised URL on the same sampled UTC date are reduced to the first eligible record in time-block order. The unit used for coverage totals is therefore a unique URL within a sampled date (URL-day). A headline can change over time and a URL may reappear on another date. The distinct-URL candidate dataset retains the first observed match for headline or network analysis.

Main headline inclusion terms: misinformation, disinformation, fake news (case-insensitive, with hyphen/spaced variants). A secondary-only sensitivity set records deepfake(s), information manipulation, information warfare and online propaganda when the main terms are absent. A digital-context indicator is recorded when a headline contains a designated cyber/online/social-platform term or the article's GKG themes include `MEDIA_SOCIAL`, `WB_662_SOCIAL_MEDIA`, `CYBER_ATTACK` or `WB_2457_CYBER_CRIME`. The indicator represents an observable context signal, not proof of cyber-enabled fabrication, malicious intent, coordination or actual information diffusion. The candidate articles are not fact-checked or truth-labelled. The window and English-word-based title screening may omit relevant stories, including articles in other languages or those mentioning the subject only in body text. Country codes represent places mentioned, not the origin of a publisher. GKG tone refers to automatically computed document tone, not truthfulness. Network edges between entities would be co-mentions, not evidence of cooperation.

## Verified extraction and validation

| Year | Retrieved archives | Complete days | Eligible URL-days | Core headline matches | Digital-context core matches |
|---|---:|---:|---:|---:|---:|
| 2019 | 368/368 | 92/92 | 647,745 | 294 | 187 |
| 2020 | 318/368 | 60/92 | 485,071 | 424 | 296 |
| 2022 | 365/368 | 91/92 | 392,115 | 293 | 212 |
| Total | 1051/1,104 | 243/276 | 1,524,931 | 1,011 | 695 |

Initial archive retrieval succeeded for 995 slots. The fallback recovered 56 selected slots. The final dataset has 53 missing effective archives (HTTP 404), all 276 days represented by at least one retrieved archive, and 243 fully covered four-batch days. The raw row count was 1,529,675, yielding 1,524,931 eligible URL-day observations. The core matches contain 1,011 distinct URLs and 686 different source domains. The additional-only set contains 82 URL-days. All 13 automated structural/reconciliation checks passed. This is a coverage sample, not independent verification of headlines or a complete census. The observed rate per 10,000 eligible URL-days can be calculated for each year, with appropriate analysis of uneven archive coverage.


Every successfully downloaded ZIP was tested for integrity and recorded with its original URL, timestamp, compressed byte count and SHA-256. Null tone, themes, organisation and location fields remain missing; no invented values or silent imputations were applied. Downloaded raw archives are not distributed in this package because of their cumulative size. The scripts and manifests provide the exact source paths, selection plan and checksums needed to retrieve and audit them. Historical public archives may change or become unavailable, in which case a rerun can legitimately differ.

## Files and reproducibility

- `collect_gdelt.py`: original, seeded day/block sample collector and parser. Produces `data/` and per-day cache files.
- `repair_collection.py`: documented archive-availability fallback; preserves original manifest and produces revised `data_final/`.
- `validate_collection.py`: consistency checks and metadata/monthly descriptive audit of `data_final/`.
- `GDELT_Collection_Validation.ipynb`: executed descriptive validation notebook (not final hypothesis-testing analysis).
- `data_final/sampling_plan.csv`: initial 1,104 slots.
- `data_final/effective_sampling_plan.csv`: slots ultimately selected after availability-only fallback.
- `data_final/initial_archive_manifest.csv`: initial download audit, including 404s.
- `data_final/fallback_attempts.csv` and `fallback_mapping.csv`: availability tests and initial-to-effective slot mapping.
- `data_final/archive_manifest.csv`: final batch outcomes, counts and checksums.
- `data_final/daily_coverage.csv` and `source_day_coverage.csv`: matching denominators and counts by date and source; analysis baseline.
- `data_final/candidate_articles.csv`: main and secondary-only URL-day candidate records with headline, source, URL, theme, tone, location, organisation, and context flags.
- `data_final/unique_candidate_articles.csv`: first observed record per distinct URL for text/network analysis.
- `data_final/year_summary.csv`, `monthly_coverage.csv`, `metadata_coverage.csv`: validation summaries.
- `data_final/validation_checks.csv` and `validation_summary.json`: reconciliation and integrity audit.
- `data_final/data_dictionary.csv`: field definitions and units.

Run in order from the package folder:

```bash
python collect_gdelt.py --workers 10
python repair_collection.py
python validate_collection.py
```

The supplied CSV outputs can be analysed without re-downloading the several gigabytes of raw archives. Re-running collection can take several minutes and uses bandwidth. No BigQuery account or credentials are required. The collection and validation scripts use only the Python standard library. The validation notebook reads the supplied CSVs and summary (stdlib only). Final statistical inference and topic or network analysis are separate subsequent steps; the final inferential analysis is in the analysis files.
