# Simulated series of N-of-1 trials with two responders

A series of 10 N-of-1 trials simulated with the data-generating model of
Simulation study 2 in the accompanying paper: 5 blocks, each with one
treatment period and one control period in random order, and 6 daily
outcomes per period (600 observations). Patients 3 and 7 have a
treatment effect of 1.5 and all other patients have no effect. Errors
follow an AR(1) process with \\\rho = 0.4\\ that restarts in every
period, and the time, block and period effects are non-zero.

## Usage

``` r
nof1_example
```

## Format

A data frame with 600 rows, sorted by patient and time, and columns

- ID:

  patient (1 to 10)

- Y:

  outcome

- A:

  treatment indicator (1 = active, 0 = control)

- t:

  day within the treatment period (0 to 5)

- B:

  block (1 to 5)

- P:

  position of the period within its block (1 or 2)

- beta_true:

  the true treatment effect of the patient

## Examples

``` r
head(nof1_example)
#>   ID        Y A t B P beta_true
#> 1  1 -12.9181 1 0 1 1         0
#> 2  1 -12.2363 1 1 1 1         0
#> 3  1 -13.5164 1 2 1 1         0
#> 4  1 -13.3212 1 3 1 1         0
#> 5  1 -12.0429 1 4 1 1         0
#> 6  1 -13.6661 1 5 1 1         0
tapply(nof1_example$beta_true, nof1_example$ID, unique)
#>   1   2   3   4   5   6   7   8   9  10 
#> 0.0 0.0 1.5 0.0 0.0 0.0 1.5 0.0 0.0 0.0 
```
