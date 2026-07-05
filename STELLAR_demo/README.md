# STELLAR Seattle Demo

(2026 IEEE TITS) STELLAR: Spatio-temporal tensor completion via low-rankness and smoothness of difference features for traffic data imputation

This repository provides a minimal MATLAB demo for running **STELLAR** on the Seattle traffic dataset.

The demo fixes the dataset, missing pattern, random seed, and regularization parameters. It reports only the recovery **RMSE** and the number of **iterations**.

## Directory Structure

```text
.
├── run_demo_seattle_STELLAR.m
├── Seattle
│   ├── TrafficData.mat
│   ├── PriorMat_1.mat
│   └── Dist_2.mat
├── myAlg
│   └── STELLAR.m
└── myFunction
    ├── myPriorMat.m
    ├── myPriorMat_rev.m
    └── myPriorSet_kNN.m
```

## Data

The demo uses the Seattle traffic dataset:

```matlab
load(fullfile('Seattle', 'TrafficData.mat'));
```

The variable name should be:

```matlab
TrafficData
```

The expected data format is either:

```text
sensor × time
```

or:

```text
sensor × time × matrix_index
```

If `TrafficData` is two-dimensional, the demo automatically reshapes it into a three-dimensional tensor with one frontal slice.

## Prior Information

The demo uses two prior files:

```matlab
PriorMat_1.mat
Dist_2.mat
```

`PriorMat_1` is used to construct the prior matrix along the first dimension.

`Dist_2` is used to construct the prior matrix along the second dimension through K-nearest-neighbor selection:

```matlab
A2 = myPriorMat(myPriorSet_kNN(Dist_2, 1), dim(2));
```

Here, `knn = 1`.

The third-dimensional prior is set as the identity matrix:

```matlab
A3 = eye(dim(3));
```

## Missing Pattern

The demo considers random missing observations with a 50% sampling ratio:

```matlab
SR = 0.5;
rng(2025);
J = binornd(1, SR, dim);
M = J .* X_true;
```

where:

- `X_true` is the complete traffic data;
- `J` is the binary sampling mask;
- `M` is the observed incomplete data.

## Parameters

The STELLAR parameters are fixed as:

```matlab
epsilon = 0.1;
lambda  = 75;
```

The stopping parameters are:

```matlab
delta1  = 1e-6;
delta2  = 1e-2;
iterMax = 1e3;
```

## Running the Demo

Open MATLAB in the project root directory and run:

```matlab
run_demo_seattle_STELLAR
```

The demo calls:

```matlab
[X, iter, ~, ~] = STELLAR( ...
    X_true, J, M, lambda, P1, P2, P3, ...
    delta1, delta2, iterMax);
```

If the function name inside `STELLAR.m` is still `STELLAR_3D`, change the function name to `STELLAR`, or replace `STELLAR(...)` in the demo with `STELLAR_3D(...)`.

## Output

The demo prints:

```text
STELLAR  RMSE: ...  Iter: ...
```

The RMSE is computed only on the missing entries:

```matlab
RMSE = norm((1 - J) .* (X_true - X), 'fro') / sqrt(sum(1 - J, 'all'));
```

## Notes

This demo is intended as a lightweight GitHub example. It does not include parameter search, multiple missing patterns, Monte Carlo trials, or comparisons with other methods.

For full experimental reproduction, please use the complete experiment scripts and parameter settings from the original project.
