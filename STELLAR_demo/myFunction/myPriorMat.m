function  PrioriMat  =  myPriorMat( PriorSet , N )

L          =  size(PriorSet,1);
PrioriMat  =  zeros( L , N );

for i = 1:L
    PrioriMat( i , PriorSet(i,1) )  =   1/PriorSet(i,3);
    PrioriMat( i , PriorSet(i,2) )  =  -1/PriorSet(i,3);
end