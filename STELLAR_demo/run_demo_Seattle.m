%% run_demo_Seattle.m
clear; clc;

%% Add paths
addpath('myAlg');
addpath('myFunction');
addpath('Seattle');

%% Load data
load(fullfile('Seattle', 'TrafficData.mat'));     % TrafficData
load(fullfile('Seattle', 'PriorMat_1.mat'));      % PriorMat_1
load(fullfile('Seattle', 'Dist_2.mat'));          % Dist_2

X_true = TrafficData;
dim = size(X_true);

%% Experimental setting
SR      = 0.5;
rng(2025);
J       = binornd(1, SR, dim);
M       = J .* X_true;

delta1  = 1e-6;
delta2  = 1e-2;
iterMax = 1e3;

%% STELLAR parameters
epsilon = 0.1;
lambda  = 75;

%% Construct prior matrices
A1 = PriorMat_1;
P1 = myPriorMat_rev(A1, epsilon);

A2 = myPriorMat(myPriorSet_kNN(Dist_2, 1), dim(2));
P2 = myPriorMat_rev(A2, epsilon);

A3 = eye(dim(3));
P3 = myPriorMat_rev(A3, 0);

%% Run STELLAR
[X, iter, ~, ~] = STELLAR( ...
    X_true, J, M, lambda, P1, P2, P3, ...
    delta1, delta2, iterMax);

%% Evaluation
RMSE = norm((1 - J) .* (X_true - X), 'fro') / sqrt(sum(1 - J, 'all'));

%% Output
fprintf('STELLAR  RMSE: %.6f  Iter: %d\n', RMSE, iter);