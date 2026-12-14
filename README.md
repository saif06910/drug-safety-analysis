# Drug Safety Hypothesis Testing

A public edition of an older Python statistics exercise based on DataCamp’s [Hypothesis Testing in Healthcare](https://www.datacamp.com/projects/1792). The question is whether adverse effects, effect counts, and age distributions differ between two treatment groups.

## Run the example

```sh
python -m pip install -r requirements.txt
python src/analysis.py --demo
```

The example generates its own synthetic observations with a fixed seed. The two groups are deliberately given different probabilities of experiencing an effect so you can see what the analysis reports. The [captured output](results/demo.txt) illustrates the method and carries no clinical interpretation. The original exercise dataset stays out of this public repository.

## Read the analysis

In [`src/analysis.py`](src/analysis.py), `load_csv()` checks the treatment, age, and adverse-effect fields. `analyze()` calculates each arm’s event rate and compares them with a two-proportion z-test. Pearson’s chi-square tests the distribution of effect counts. Mann–Whitney U compares age ranks across the two groups. The code skips the large-sample tests when expected cells are too sparse.

For your own authorized participant-level CSV, run `python src/analysis.py --csv path/to/file.csv`. Use one independent record per participant and the columns `trx` (Drug or Placebo), `age`, `adverse_effects` (yes or no), and `num_effects` (nonnegative integer). For repeated visits, first define a participant-level endpoint appropriate to the study. The age comparison describes the observed groups and does not adjust the effect-rate comparison. The script reports exploratory p-values without a multiple-testing adjustment.
