# Householder QR Numerical Study

## Overview

This project implements **QR decomposition using Householder reflections** in R and evaluates its numerical behavior against:

- Classical Gram-Schmidt (CGS)
- R built-in `qr()`

The study focuses on three main questions:

1. Does the custom Householder implementation correctly satisfy the QR decomposition properties?
2. How does orthogonality behave as the input matrix becomes increasingly ill-conditioned?
3. How do the three implementations compare in runtime for increasing matrix sizes?

The project was developed for the **Linear Algebra course project**, Topic 2: **QR Decomposition Using Householder Transformations**.

---

## Mathematical Background

For a matrix \(A\) with \(m \ge n\):

```math
A \in \mathbb{R}^{m\times n}
```

QR decomposition writes:

```math
A = QR
```

where the columns of \(Q\) are orthonormal and \(R\) is upper triangular.

Therefore:

```math
Q^TQ = I
```

The Householder reflector is defined as:

```math
H
=
I
-
2\frac{vv^T}{v^Tv}
```

At each step, a reflector is chosen so that the active part of a column is transformed into:

```math
Hx = \alpha e_1
```

which eliminates all entries below the diagonal.

Two numerical verification metrics are used.

### Orthogonality Error

```math
e_{\mathrm{orth}}
=
\left\lVert Q^TQ-I \right\rVert_F
```

### Relative Reconstruction Error

```math
e_{\mathrm{rec}}
=
\frac{
\left\lVert A-QR \right\rVert_F
}{
\left\lVert A \right\rVert_F
}
```

---

## Project Structure

```text
DSTT_Householder/
|
|-- main.R
|
|-- Code/
|   |-- householder_qr.R
|   |-- classical_gram_schmidt_qr.R
|   |-- verify_qr.R
|   |-- matrix_generators.R
|   |-- statistics_helpers.R
|   |-- experiments.R
|   `-- plots.R
|
|-- Results/
|   |-- experiment_configuration.csv
|   |-- small_example_results.csv
|   |-- random_accuracy_raw.csv
|   |-- random_accuracy_summary.csv
|   |-- condition_stability_raw.csv
|   |-- condition_stability_summary.csv
|   |-- runtime_raw.csv
|   `-- runtime_summary.csv
|
|-- Plots/
|   |-- random_orthogonality_summary.png
|   |-- random_reconstruction_summary.png
|   |-- condition_orthogonality_summary.png
|   `-- runtime_summary.png
|
|-- Logs/
|   |-- experiment_log.txt
|   `-- session_info.txt
|
|-- Archive/
|-- Report/
`-- README.md
```

### Main Files

| File | Purpose |
|---|---|
| `main.R` | Entry point of the project. Runs the complete numerical study and generates results, plots and logs. |
| `Code/householder_qr.R` | Custom implementation of Householder QR. |
| `Code/classical_gram_schmidt_qr.R` | Classical Gram-Schmidt implementation used for comparison. |
| `Code/verify_qr.R` | Computes orthogonality and reconstruction errors and provides the R built-in QR reference. |
| `Code/matrix_generators.R` | Generates Gaussian matrices and matrices with controlled condition numbers. |
| `Code/statistics_helpers.R` | Computes descriptive statistics and bootstrap confidence intervals. |
| `Code/experiments.R` | Runs the accuracy, condition-number and runtime experiments. |
| `Code/plots.R` | Generates figures from the experiment summaries. |

---

## Requirements

The project uses **base R only** and does not require additional R packages.

Tested environment:

- R 4.5.0
- Windows 11 x64
- LAPACK 3.12.1

---

## How to Run

Open RGui or another R environment and set the working directory to the project root:

```r
setwd("C:/path/to/DSTT_Householder")
```

Then run:

```r
source("main.R")
```

For the original local setup:

```r
setwd("C:/Users/kiman/Code/DSTT_Householder")
source("main.R")
```

`main.R` automatically:

1. loads all modules from `Code/`;
2. runs the small verification example;
3. runs the Gaussian accuracy experiment;
4. runs the controlled-condition experiment;
5. runs the runtime benchmark;
6. computes statistical summaries;
7. saves CSV results;
8. generates plots;
9. records execution logs.

Before a new complete run, previous files in `Results/`, `Plots/` and `Logs/` are moved to a timestamped folder under `Archive/`.

---

## Reproducibility

The master random seed is fixed as:

```r
set.seed(20261018)
```

The final experimental configuration is:

| Experiment | Configuration |
|---|---|
| Gaussian accuracy | 6 matrix sizes, 50 matrices per size |
| Controlled condition number | 100x50 matrices, 7 condition-number levels, 50 matrices per level |
| Runtime | 6 matrix sizes, 20 input matrices per size |
| Runtime timing | 5 timing batches |
| Bootstrap | 1000 resamples |

The tested matrix sizes are:

```text
10x5
20x10
50x25
100x50
200x100
300x150
```

The controlled condition numbers are:

```math
10^0,\;
10^2,\;
10^4,\;
10^6,\;
10^8,\;
10^{10},\;
10^{12}
```

---

## Experiments

### 1. Small Verification Example

The implementation is first verified on the matrix:

```math
A=
\begin{bmatrix}
4 & 1\\
3 & 2\\
0 & 2
\end{bmatrix}
```

The custom Householder implementation produces:

```text
Orthogonality error  : 4.172578e-16
Reconstruction error : 2.974169e-16
```

The resulting full Householder \(R\) is approximately:

```math
R=
\begin{bmatrix}
-5 & -2\\
0 & -2.236068\\
0 & 0
\end{bmatrix}
```

where:

```math
-2.236068 \approx -\sqrt{5}
```

The same input is evaluated using:

- Custom Householder QR
- Classical Gram-Schmidt
- R built-in QR

This example connects the hand calculation with the program implementation.

---

### 2. Random Gaussian Matrix Experiment

Random matrices are generated with entries sampled from a standard normal distribution:

```math
a_{ij}\sim N(0,1)
```

Six matrix sizes are evaluated:

```text
10x5
20x10
50x25
100x50
200x100
300x150
```

For each matrix size, 50 independent matrices are generated.

The experiment studies:

- orthogonality error;
- reconstruction error;
- the effect of increasing matrix size.

The same matrix is used for all three QR methods in each trial.

---

### 3. Controlled-Condition Stability Experiment

To study numerical stability on increasingly difficult matrices, the project generates matrices using an SVD-based construction:

```math
A = U\Sigma V^T
```

The singular values are chosen so that the 2-norm condition number is controlled:

```math
\kappa_2(A)
=
\frac{\sigma_{\max}}{\sigma_{\min}}
```

The matrix size is fixed at:

```math
100\times50
```

while the target condition number varies from:

```math
10^0
```

to:

```math
10^{12}
```

Keeping the matrix size fixed helps isolate the effect of conditioning from the effect of matrix dimension.

As the smallest singular value approaches zero, the matrix approaches a rank-deficient configuration and its columns become increasingly close to linear dependence.

This experiment is used primarily to study **loss of orthogonality**.

---

### 4. Runtime Scaling Experiment

The runtime experiment compares:

- Custom Householder QR
- Custom Classical Gram-Schmidt
- R built-in QR

The same input matrix is used for all three methods in each trial.

The input matrix is generated before timing begins, so matrix generation is not included in the measured QR runtime.

The benchmark uses:

- 20 input matrices per matrix size;
- warm-up executions;
- repeated timing batches;
- median runtime per function call.

---

## Statistical Analysis

Each experiment produces raw measurements and an aggregated summary.

The project reports:

- number of valid observations;
- mean;
- standard deviation;
- median;
- first quartile \(Q_1\);
- third quartile \(Q_3\);
- minimum;
- maximum;
- bootstrap 95% confidence interval for the median.

The interquartile range is:

```math
\mathrm{IQR}
=
Q_3-Q_1
```

The plot error bars represent:

```math
[Q_1,Q_3]
```

The bootstrap confidence interval is estimated using 1000 resamples with replacement.

---

## Main Numerical Results

### Small Verification Example

For the sample matrix, the custom Householder implementation gives:

```math
e_{\mathrm{orth}}
\approx
4.17\times10^{-16}
```

and:

```math
e_{\mathrm{rec}}
\approx
2.97\times10^{-16}
```

Both values are close to machine precision.

---

### Random Gaussian Matrices

For the Gaussian test matrices, all three methods produce small numerical errors.

The matrices in this experiment are relatively well-conditioned, so Householder QR, CGS and R built-in QR all perform accurately.

Therefore, this experiment is used primarily to confirm correct behavior on typical well-conditioned inputs rather than to establish a general stability ranking.

---

### Controlled Condition Number

The major difference between Householder and Classical Gram-Schmidt becomes visible as the condition number increases.

At:

```math
\kappa_2(A)=10^{12}
```

the median Householder orthogonality error remains approximately:

```math
5.77\times10^{-15}
```

while the median Classical Gram-Schmidt orthogonality error reaches approximately:

```math
1.74\times10^1
```

Thus, for the tested matrices, Classical Gram-Schmidt progressively loses orthogonality as the matrix becomes increasingly ill-conditioned, while the custom Householder implementation keeps the orthogonality error close to machine precision.

---

## Why Two Error Metrics Are Necessary

A small reconstruction error does not necessarily imply that \(Q\) is orthogonal.

The reconstruction metric checks:

```math
QR \approx A
```

while the orthogonality metric checks:

```math
Q^TQ \approx I
```

For highly ill-conditioned matrices, CGS may still produce a very small reconstruction error even when its orthogonality error becomes large.

Therefore, QR quality must be evaluated using both:

```math
e_{\mathrm{rec}}
```

and:

```math
e_{\mathrm{orth}}
```

rather than reconstruction error alone.

---

## Runtime Results

For the largest tested matrix size, 300x150, the recorded median runtimes are approximately:

| Method | Median Runtime |
|---|---:|
| Householder | 0.340 s |
| Classical Gram-Schmidt | 0.190 s |
| R built-in QR | 0.0263 s |

These values describe the **specific implementations used in this project**.

They should not be interpreted as a universal ranking of the underlying algorithms because:

- the custom Householder implementation explicitly accumulates the full \(Q\);
- the CGS implementation returns a reduced \(Q\);
- R built-in QR is implemented using optimized low-level numerical routines;
- runtime depends on the execution environment and implementation details.

Numerical stability and execution speed are therefore treated as separate evaluation criteria.

---

## Generated Outputs

After a successful run, the following outputs are generated.

### `Results/`

Raw measurements and aggregated statistics:

```text
experiment_configuration.csv
small_example_results.csv

random_accuracy_raw.csv
random_accuracy_summary.csv

condition_stability_raw.csv
condition_stability_summary.csv

runtime_raw.csv
runtime_summary.csv
```

### `Plots/`

```text
random_orthogonality_summary.png
random_reconstruction_summary.png
condition_orthogonality_summary.png
runtime_summary.png
```

### `Logs/`

```text
experiment_log.txt
session_info.txt
```

`experiment_log.txt` records experiment progress and the overall execution summary.

`session_info.txt` records the R version and execution environment used for the run.

---

## Typical Execution Flow

```text
main.R
  |
  +--> Load modules from Code/
  |
  +--> Small verification example
  |
  +--> Gaussian accuracy experiment
  |      |
  |      +--> Generate Gaussian matrix A
  |      +--> Run Householder QR
  |      +--> Run Classical Gram-Schmidt
  |      +--> Run R built-in QR
  |      `--> Compute e_orth and e_rec
  |
  +--> Controlled-condition experiment
  |      |
  |      +--> Generate A with target kappa_2
  |      +--> Run the same three QR methods
  |      `--> Measure numerical errors
  |
  +--> Runtime experiment
  |
  +--> Statistical summaries
  |
  +--> Save CSV files
  |
  +--> Generate plots
  |
  +--> Save execution logs
  |
  `--> Archive previous outputs on the next run
```

---

## Main Observations

For the tested configurations:

- The custom Householder implementation correctly reproduces the hand-calculated QR example.
- Householder QR, Classical Gram-Schmidt and R built-in QR all produce small errors on well-conditioned Gaussian matrices.
- Classical Gram-Schmidt progressively loses orthogonality as the condition number increases.
- Householder QR maintains an orthogonality error close to machine precision across the tested condition-number range.
- Reconstruction error alone is insufficient to evaluate the numerical quality of a QR decomposition.
- R built-in QR is the fastest implementation in the recorded benchmark.
- Runtime results describe the implementations used in this project and are not intended as a universal algorithmic ranking.

---

## Scope and Limitations

This project is an educational numerical study rather than an optimized numerical linear-algebra library.

The current implementation has several limitations:

- The custom Householder algorithm explicitly accumulates the full \(Q\) matrix.
- Runtime depends on the R implementation and the execution environment.
- The conclusions are limited to the matrix families, sizes and condition numbers tested in this study.
- The project focuses on Classical Gram-Schmidt as the comparison method.

Possible extensions include:

- Modified Gram-Schmidt
- Reorthogonalization
- Compact storage of Householder reflectors
- Blocked Householder QR
- Larger matrix sizes
- Additional matrix families
- More optimized implementations

---

## Authors

**Group 02 - Class L07 - Semester 261**

Linear Algebra Course Project  
Ho Chi Minh City University of Technology - VNU-HCM
