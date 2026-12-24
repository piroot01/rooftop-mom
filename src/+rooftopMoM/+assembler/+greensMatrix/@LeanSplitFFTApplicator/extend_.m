function buffer = extend_(obj, buffer, input)
% extend_: Writes the rooftop coefficients into the grids of the buffer and fills the rest with zeros.
%
%   Inputs:
%       buffer: sizeX x sizeY x D array, one page per rooftop direction; its values are overwritten.
%       input: Nx1 vector of the rooftop coefficients.
%
%   Output:
%       buffer: The extended coefficients.

    offset = 0;

    for n = 1:numel(obj.directions_)
        [rowCount, columnCount] = obj.rooftops_.gridSize(obj.directions_(n));

        for chunk = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(rowCount, columnCount)
            count = rowCount * numel(chunk{1});
            buffer(1:rowCount, chunk{1}, n) = reshape(input(offset + (1:count)), rowCount, []);
            offset = offset + count;
        end

        buffer((rowCount + 1):end, :, n) = 0;
        buffer(:, (columnCount + 1):end, n) = 0;
    end
end
