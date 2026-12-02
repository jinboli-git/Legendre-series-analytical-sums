function [maxVal, minVal, meanVal] = sta_miss(x)
% Computes the maximum, minimum, and mean values of x, ignoring NaN values.
% Inputs:
%   x       - Data vector.
%
% Outputs:
%   maxVal  - Maximum value.
%   minVal  - Minimum value.
%   meanVal - Mean value.

[~, col] = size(x);
maxVal = zeros(1, col);
minVal = maxVal;
meanVal = maxVal;

for j = 1 : col
    xj = x(:, j);
    xj(isinf(xj)) = [];
    xj(isnan(xj)) = [];
    if isempty(xj)
        maxVal(j) = nan;
        minVal(j) = nan;
        meanVal(j) = nan;
    else
        maxVal(j) = max(xj);
        minVal(j) = min(xj);
        meanVal(j) = mean(xj);
    end
end

end
