function [out, edits] = fill_short_gaps_rf(mask, maxGapSamples)
% Equivalent to rfmapping/Utils/ttl_utils.py fill_short_gaps.
% Fill only internal false runs with length in [1,maxGapSamples].
% Unlike a moving average, this preserves all remaining edge locations.
arguments
    mask (:,1) logical
    maxGapSamples (1,1) double {mustBeInteger,mustBeNonnegative}
end
out=mask;
starts=find(~mask & [true;mask(1:end-1)]);
stops=find(~mask & [mask(2:end);true]);
lengths=stops-starts+1;
selected=starts>1 & stops<numel(mask) & lengths<=maxGapSamples;
starts=starts(selected); stops=stops(selected); lengths=lengths(selected);
for k=1:numel(starts), out(starts(k):stops(k))=true; end
edits=table(starts-1,stops-1,lengths,'VariableNames', ...
    {'FirstSampleZeroBased','LastSampleZeroBased','LengthSamples'});
end
