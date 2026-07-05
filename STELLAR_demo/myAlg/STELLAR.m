function [ X , iter , Err , Conv ]  =  STELLAR( X_true , J , M , lambda , P1 , P2 , P3 , delta1 , delta2 , iterMax )
%% STELLAR-3D (approx G2 via mySVT3) — optimized with same ideas as STELLAR_3D_temp_rec
% Key speedups:
%   - H_temp built by diagonal outer-products (no K-mode on ones)
%   - cache KX = P(X) once per outer iteration (avoid repeated myKModeProduct3)
%   - G1 update by indexing (avoid ones(size(J)) and full-tensor multiplications)
%   - RMSE/Tol computed only on missing entries
%   - residual norms avoid concatenation
% Necessary custom functions are inlined below as nested functions.
%
% NOTE: SVT uses svd(Y,'econ') only (same as your final preference)

Err        =  inf(1,iterMax); % RMSE (missing entries)
Tol        =  inf(1,iterMax); % tolerance (missing entries)
Conv       =  inf(3,iterMax); % convergence condition

%% Input ==================================================================
[U1,D1]    =  eig(P1'*P1); U1 = U1';
[U2,D2]    =  eig(P2'*P2); U2 = U2';
[U3,D3]    =  eig(P3'*P3); U3 = U3';

U1t = U1'; U2t = U2'; U3t = U3';
P1t = P1'; P2t = P2'; P3t = P3';

dim = size(M);

% ---- build H_temp fast since D1,D2,D3 are diagonal ----------------------
d1 = diag(D1); d2 = diag(D2); d3 = diag(D3);
H_temp = reshape(d1, [],1,1) .* reshape(d2, 1,[],1) .* reshape(d3, 1,1,[]);

% ---- indices for missing/observed --------------------------------------
idxObs  = (J ~= 0);
idxMiss = ~idxObs;
nMiss   = nnz(idxMiss); if nMiss==0, nMiss=1; end

%% Initialization =========================================================
X          =  M + (sum(M,'all')/sum(J,'all')) * (1-J);
G1         =  X;

KX         =  myKModeProduct3( X , P1,P2,P3 );  % cache P(X)
G2         =  KX;

Lambda1    =  0;
Lambda2    =  0;

zeta       =  norm(X(:)) / max(norm(KX(:)), eps);

rho1       =  1;
rho2       =  1;

%% Update =================================================================
iter       =  1;
while 1

    % update X ------------------------------------------------------------
    X_check = X;

    % C1 = rho1*G1 - Lambda1 + P^T(rho2*G2 - Lambda2)
    T  = rho2*G2 - Lambda2;
    PT = myKModeProduct3( T , P1t,P2t,P3t );

    C1 = rho1*G1 - Lambda1 + PT;
    H  = rho1 + rho2*H_temp;

    % X = U' * ((U*C1)./H) * U (tensor form)
    Y  = myKModeProduct3( C1 , U1,U2,U3 );
    Y  = Y ./ H;
    X  = myKModeProduct3( Y  , U1t,U2t,U3t );

    % update G1 (indexing version) ---------------------------------------
    G1_check = G1;
    C2 = rho1*X + Lambda1;

    % missing part: C2/rho1
    G1 = C2 / rho1;
    % observed part: (M + C2)/(1+rho1)
    G1(idxObs) = (M(idxObs) + C2(idxObs)) / (1 + rho1);

    % update G2 -----------------------------------------------------------
    G2_check = G2;

    % cache KX = P(X) once per outer iter (used multiple times)
    KX = myKModeProduct3( X , P1,P2,P3 );
    C3 = KX + Lambda2/rho2;

    % approx update (original STELLAR)
    G2 = mySVT3( C3 , 3*lambda/rho2 );

    % update multipliers --------------------------------------------------
    Lambda1 = Lambda1 + rho1*(X - G1);
    Lambda2 = Lambda2 + rho2*(KX - G2);

    % calculate RMSE & tolerance on missing entries only ------------------
    eMiss = X_true(idxMiss) - X(idxMiss);
    Err(1,iter) = norm(eMiss) / sqrt(nMiss);

    dMiss = X_check(idxMiss) - X(idxMiss);
    Tol(1,iter) = norm(dMiss) / sqrt(nMiss);

    % residuals (avoid concatenation) ------------------------------------
    res_pri1 = norm(X(:) - G1(:));
    res_pri2 = zeta * norm(KX(:) - G2(:));

    dG1 = norm(G1_check(:) - G1(:));
    dG2PT = myKModeProduct3( (G2_check - G2) , P1t,P2t,P3t );
    dG2 = norm(dG2PT(:));
    res_dual = sqrt( (rho1*dG1)^2 + (rho2*dG2)^2 );

    nM = max(norm(M(:)), eps);
    Conv(1,iter) = res_pri1 / nM;
    Conv(2,iter) = res_pri2 / nM;
    Conv(3,iter) = res_dual / nM;

    % check termination ---------------------------------------------------
    if ( max(Conv(:,iter)) < delta1  ||  Tol(1,iter) < delta2  ||  iter >= iterMax )  &&  ( iter > 1 )
        break;
    end

    % update zeta & rhos --------------------------------------------------
    zeta = norm(X(:)) / max(norm(KX(:)), eps);

    if res_pri1 > 10*res_dual
        rho1 = 2*rho1;
    elseif res_dual > 10*res_pri1
        rho1 = rho1/2;
    end

    if res_pri2 > 10*res_dual
        rho2 = 2*rho2;
    elseif res_dual > 10*res_pri2
        rho2 = rho2/2;
    end

    iter = iter + 1;

end

%% (optional) trim outputs (same behavior as your temp_rec) ---------------
% Err  = Err(1,1:iter);
% Tol  = Tol(1,1:iter);
% Conv = Conv(:,1:iter);

%% =======================================================================
%% ====================== Inlined Custom Functions ========================

function Result  =  myKModeProduct3( Tensor , Mat1 , Mat2 , Mat3 )
Result = myKModeProduct(myKModeProduct(myKModeProduct( Tensor ,Mat1,1),Mat2,2),Mat3,3);
end

function B = myKModeProduct(A,M,k)
% Your original shiftdim-based n-mode product
dimvec = size(A);
k = fix(k);
if (length(dimvec)<k || k<1)
    error('nmodeproduct: n is not within the order range of tensor A ');
end
if (size(M,2) ~= dimvec(k))
    error('nmodeproduct: dimension n of tensor A is not equal to dimension 2 of matrix M');
end

Ash = shiftdim(A,k-1);

dimvecB = size(Ash);
dimvecB(1) = size(M,1);

B = M*Ash(:,:);
B = reshape(B,dimvecB);

B = shiftdim(B,length(dimvecB)-k+1);
end

function X  =  mySVT3( Y , tau )
dimY  =  size(Y);
X     =  zeros(dimY, 'like', Y);
for kk = 1:3
    Yk  =  Unfold( Y, dimY, kk );
    Xk  =  mySVT( Yk, tau );
    X   =  X + Fold( Xk, dimY, kk ) / 3;
end
end

function X  =  mySVT( Y , tau )
% Enforce: SVD econ ONLY
[U, S, V] = svd(Y,'econ');
s = diag(S);

s_sh = max(s - tau, 0);
r = nnz(s_sh > 0);
if r == 0
    X = zeros(size(Y), 'like', Y);
    return;
end

X = U(:,1:r) * (diag(s_sh(1:r)) * V(:,1:r)');
end

function Xmat = Unfold( Xten, dimX, i )
% Your original: reshape(shiftdim(...))
Xmat = reshape(shiftdim(Xten, i-1), dimX(i), []);
end

function Xten = Fold( Xmat, dimX, i )
% Exact inverse of Unfold for 3D case (matches shiftdim-based Unfold)
% Unfold uses shiftdim(Xten,i-1), which reorders dims as:
%   i=1: [1 2 3]
%   i=2: [2 3 1]
%   i=3: [3 1 2]
switch i
    case 1
        Xten = reshape(Xmat, dimX);
    case 2
        tmp  = reshape(Xmat, [dimX(2), dimX(3), dimX(1)]); % [2 3 1]
        Xten = permute(tmp, [3 1 2]);                      % -> [1 2 3]
    case 3
        tmp  = reshape(Xmat, [dimX(3), dimX(1), dimX(2)]); % [3 1 2]
        Xten = permute(tmp, [2 3 1]);                      % -> [1 2 3]
    otherwise
        error('Fold: i must be 1,2,3');
end
end

end
