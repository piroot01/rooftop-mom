function chunks = generateColumnChunks(rowCount, columnCount)
% generateColumnChunks: Splits the columns of an array into chunks of at most 2^16 elements, 1 MB of complex numbers, or
%   of one column if that is longer. The temporaries of a loop over the chunks fit the cache and do not grow with the
%   array.
%
%   Inputs:
%       rowCount: Positive integer specifying the number of rows.
%       columnCount: Positive integer specifying the number of columns.
%
%   Output:
%       chunks: 1xC cell of the ranges of the columns, the largest first.

    step = max(floor(2^16 / rowCount), 1);
    chunks = arrayfun(@(first) first:min(first + step - 1, columnCount), 1:step:columnCount, 'UniformOutput', false);
end
