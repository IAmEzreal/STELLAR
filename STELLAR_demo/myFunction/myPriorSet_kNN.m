function  PrioriSet  =  myPriorSet_kNN( Dist , knn )

N          =  size(Dist,1);
PrioriSet  =  [];

for row = 1:N
for k   = 1:knn
    rowSort        =  sort(unique(Dist(row,:)),'ascend');
    rowCor         =  find( Dist(row,:)==rowSort(k) );
    if row < rowCor(end)
        vec_temp   =  [ row , rowCor(end) , Dist(row,rowCor(end)) ];
        PrioriSet  =  [ PrioriSet ; vec_temp ];
    end
end
end