function output = cut_(obj, total)
% cut_: Reads the rooftop coefficients from the grids, the reverse of extend_.
%
%   Input:
%       total: sizeX x sizeY x D array, one page per rooftop direction.
%
%   Output:
%       output: Nx1 vector of the rooftop coefficients.

    output = zeros(obj.rooftops_.count(), 1, 'like', 1i);
    offset = 0;

    for n = 1:numel(obj.directions_)
        [rowCount, columnCount] = obj.rooftops_.gridSize(obj.directions_(n));

        for chunk = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(rowCount, columnCount)
            count = rowCount * numel(chunk{1});
            output(offset + (1:count)) = total(1:rowCount, chunk{1}, n);
            offset = offset + count;
        end
    end
end
