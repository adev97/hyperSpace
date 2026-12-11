function index=lowerBound(sorted,value)
% First element >= value; numel+1 if no such element.
lo=1; hi=numel(sorted)+1;
while lo<hi
    mid=floor((lo+hi)/2);
    if sorted(mid)<value, lo=mid+1; else, hi=mid; end
end
index=lo;
end