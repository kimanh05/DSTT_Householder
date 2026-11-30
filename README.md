# Householder QR Numerical Study

## Overview

This project implements **QR decomposition using Householder reflections** in R and evaluates its numerical behavior against:

- Classical Gram-Schmidt (CGS)
- R built-in `qr()`

The study focuses on three questions:

1. Does the custom Householder implementation correctly satisfy $A \approx QR$ and $Q^TQ \approx I$?
2. How does orthogonality behave when the matrix becomes increasingly ill-conditioned?
3. How do the three implementations compare in runtime for increasing matrix sizes?

The project was developed for the **Linear Algebra course project**, Topic 2: **QR decomposition using Householder transformations**.

---

## Mathematical Background

For a matrix

$$
A \in \mathbb{R}^{m\times n}, \qquad m \ge n,
$$

QR decomposition writes

$$
A = QR,
$$

where the columns of $Q$ are orthonormal and $R$ is upper triangular.

The Householder reflector is

$$
H = I - 2\frac{vv^T}{v^Tv}.
$$

At each step, a reflector is chosen so that the active part of a column is transformed to

$$
Hx = \alpha e_1,
$$

thereby eliminating all entries below the diagonal.

Two numerical verification metrics are used.

### Orthogonality error

$$
e_{\mathrm{orth}} = \|Q^TQ-I\|_F
$$

### Relative reconstruction error

$$
e_{\mathrm{rec}}
=
\frac{\|A-QR\|_F}{\|A\|_F}.
$$

---

## Project Structure

```text
DSTT_Householder/
|
|-- main.R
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
| `main.R` | Entry point. Runs the complete numerical study and generates results, plots and logs. |
| `Code/householder_qr.R` | Custom Householder QR implementation. |
| `Code/classical_gram_schmidt_qr.R` | Classical Gram-Schmidt QR implementation used for comparison. |
| `Code/verify_qr.R` | Computes orthogonality and reconstruction errors and provides the R built-in QR reference. |
| `Code/matrix_generators.R` | Generates Gaussian matrices and matrices with controlled condition numbers. |
| `Code/statistics_helpers.R` | Computes descriptive statistics and bootstrap confidence intervals. |
| `Code/experiments.R` | Runs accuracy, condition-number and runtime experiments. |
| `Code/plots.R` | Generates the figures from summary CSV files. |

---

## Requirements

The project uses **base R only** and does not require additional R packages.

Tested environment:

- R 4.5.0
- Windows 11 x64
- LAPACK 3.12.1

---

## How to Run

Open RGui or another R environment, set the working directory to the project root, and run:

```r
setwd("C:/path/to/DSTT_Householder")
source("main.R")
```

For the original local setup:

```r
setwd("C:/Users/kiman/Code/DSTT_Householder")
source("main.R")
```

`main.R` automatically loads all modules in `Code/`, runs the experiments, saves CSV results, generates figures and writes execution logs.

> **Note:** Before a new full run, previous files in `Results/`, `Plots/` and `Logs/` are moved to a timestamped folder under `Archive/`.

---

## Reproducibility

The master random seed is fixed as:

```r
set.seed(20261018)
```

The main experimental configuration is:

| Experiment | Configuration |
|---|---|
| Gaussian accuracy | 6 matrix sizes, 50 matrices per size |
| Controlled condition number | $100\times50$, 7 condition-number levels, 50 matrices per level |
| Runtime | 6 matrix sizes, 20 matrices per size |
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

$$
10^0,\ 10^2,\ 10^4,\ 10^6,\ 10^8,\ 10^{10},\ 10^{12}.
$$

---

## Experiments

### 1. Small Verification Example

The project first verifies the implementation on

$$
A=
\begin{bmatrix}
4 & 1\\
3 & 2\\
0 & 2
\end{bmatrix}.
$$

The Householder implementation produces very small numerical errors:

```text
Orthogonality error  : 4.172578e-16
Reconstruction error : 2.974169e-16
```

The same matrix is also evaluated using CGS and R built-in QR.

---

### 2. Random Gaussian Matrices

Random matrices with entries sampled from $N(0,1)$ are tested at six sizes.

The purpose is to study numerical accuracy on normally conditioned inputs and observe how the errors evolve with matrix size.

---

### 3. Controlled-Condition Matrices

Matrices are generated using an SVD-based construction

$$
A = U\Sigma V^T,
$$

where the singular values are selected so that the target 2-norm condition number is controlled.

The condition number is

$$
\kappa_2(A)
=
\frac{\sigma_{\max}}{\sigma_{\min}}.
$$

The matrix size is fixed at $100\times50$, while $\kappa_2(A)$ is increased from $10^0$ to $10^{12}$.

This experiment is used to study loss of orthogonality as the columns approach linear dependence.

---

### 4. Runtime Scaling

The runtime experiment compares:

- Custom Householder QR
- Custom Classical Gram-Schmidt
- R built-in QR

The same input matrix is used for all three methods in each trial.

---

## Statistical Summary

For repeated experiments, the project reports:

- Median
- Mean and standard deviation
- First and third quartiles $Q_1$ and $Q_3$
- Minimum and maximum
- Bootstrap 95% confidence interval for the median

The interquartile range is

$$
\mathrm{IQR}=Q_3-Q_1.
$$

The error bars in the plots represent the interval

$$
[Q_1,Q_3].
$$

---

## Main Observations

The experiments support the following observations for the tested configurations:

- On well-conditioned Gaussian matrices, Householder QR, CGS and R built-in QR all produce small reconstruction and orthogonality errors.
- As the condition number increases, Classical Gram-Schmidt progressively loses orthogonality.
- The custom Householder implementation keeps the orthogonality error close to machine precision across the tested condition-number range.
- A small reconstruction error alone is not sufficient to assess QR quality; orthogonality must also be checked.
- R built-in QR is the fastest implementation in the recorded runtime benchmark.
- Runtime results describe the specific implementations used in this project and should not be interpreted as a universal algorithmic ranking.

For example, at

$$
\kappa_2(A)=10^{12},
$$

the median orthogonality error of Householder remains approximately

$$
5.77\times10^{-15},
$$

while Classical Gram-Schmidt reaches approximately

$$
1.74\times10^1.
$$

This demonstrates the significant loss of orthogonality of CGS on highly ill-conditioned matrices in the tested configurations.

---

## Generated Outputs

After a successful run, the project generates the following outputs.

### `Results/`

Raw measurements and aggregated statistics in CSV format.

### `Plots/`

Four figures:

1. Orthogonality error on random Gaussian matrices
2. Reconstruction error on random Gaussian matrices
3. Loss of orthogonality versus condition number
4. Runtime scaling versus matrix size

### `Logs/`

- `experiment_log.txt`: experiment progress and run summary
- `session_info.txt`: R version and execution environment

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
  |      +--> Generate A
  |      +--> Run three QR methods
  |      `--> Compute e_orth and e_rec
  |
  +--> Controlled-condition experiment
  |      |
  |      +--> Generate A with target kappa_2
  |      +--> Run three QR methods
  |      `--> Compute numerical errors
  |
  +--> Runtime experiment
  |
  +--> Statistical summaries
  |
  +--> CSV files + plots + logs
  |
  `--> Archive previous outputs on the next run
```

---

## Scope and Limitations

This project is an educational numerical study rather than an optimized linear-algebra library.

In particular:

- The custom Householder implementation explicitly accumulates the full $Q$ matrix.
- Runtime comparisons depend on the R implementations and execution environment.
- Numerical conclusions are restricted to the tested matrix families and parameter ranges.
- R built-in QR is used as a numerical reference, not as a replacement for the custom Householder implementation.

Possible extensions include:

- Modified Gram-Schmidt
- Reorthogonalization
- Compact Householder storage
- Blocked Householder QR
- Larger benchmark sets

---

## Authors

**Group 02 - Class L07 - Semester 261**

Linear Algebra Course Project  
Ho Chi Minh City University of Technology - VNU-HCM
