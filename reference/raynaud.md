# Raynaud phenomenon series of N-of-1 trials: placebo vs sildenafil 40 mg

Daily Raynaud Condition Scores from the series of N-of-1 trials of
on-demand sildenafil by Roustit et al. (2018), restricted to the placebo
and sildenafil 40 mg weeks, as analysed in the accompanying paper. Each
of the 38 patients completed two to five blocks; each block contained
one week of placebo, one of 40 mg and one of 80 mg in random order, and
only the placebo and 40 mg weeks are kept here.

## Usage

``` r
raynaud
```

## Format

A data frame with 1,537 rows, sorted by patient, block, week and day:

- ID:

  patient (`id_total` in the original data)

- Y:

  Raynaud Condition Score, 0 to 10; lower values mean fewer symptoms
  (`rcs`)

- A:

  treatment: 1 = sildenafil 40 mg, 0 = placebo

- t:

  day of the week, 1 to 7 (`jour_semaine`)

- B:

  block (`cycle_patient`)

- P:

  position of the week among the two retained weeks of its block (1 =
  earlier)

- week:

  week number within the patient's trial (`semaine_patient`)

## Source

Roustit M, Giai J, Gaget O, et al. (2019). Data from: On-demand
sildenafil as a treatment for Raynaud phenomenon: a series of n-of-1
trials. Dryad Digital Repository,
[doi:10.5061/dryad.c670tq2](https://doi.org/10.5061/dryad.c670tq2) (CC0
1.0).

## References

Roustit M, Giai J, Gaget O, et al. (2018). On-demand sildenafil as a
treatment for Raynaud phenomenon: a series of n-of-1 trials. *Annals of
Internal Medicine*, 169, 694–703.

## Examples

``` r
head(raynaud)
#>   ID   Y A t B P week
#> 1  1 1.5 0 1 1 1    2
#> 2  1 2.9 0 2 1 1    2
#> 3  1 2.3 0 3 1 1    2
#> 4  1 0.0 0 4 1 1    2
#> 5  1 0.0 0 5 1 1    2
#> 6  1 2.4 0 6 1 1    2
length(unique(raynaud$ID))
#> [1] 38
```
