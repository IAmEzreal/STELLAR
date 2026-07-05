function  PrioriMat_rev  =  myPriorMat_rev( PriorMat , epsilon )

N                  =  size(PriorMat,2);
PriorMat_tilde     =  PriorMat ./ norm(PriorMat);
if epsilon == 0
    PrioriMat_rev  =  PriorMat_tilde;
else
    PrioriMat_rev  =  [ PriorMat_tilde ; sqrt(epsilon)*eye(N) ];
end