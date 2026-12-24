function vector = join(obj, grids)
% join: Reads the rooftop coefficients from the grids, the reverse of split.
%
%   Input:
%       grids: 1xD cell of equal arrays with one element per face or more.
%
%   Output:
%       vector: Nx1 vector of the rooftop coefficients.

    vector = zeros(obj.rooftops_.count(), 1, 'like', 1i);
    offset = 0;

    for n = 1:numel(grids)
        [rowCount, columnCount] = obj.rooftops_.gridSize(obj.directions_(n));

        for chunk = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(rowCount, columnCount)
            count = rowCount * numel(chunk{1});
            vector((offset + 1):(offset + count)) = grids{n}(1:rowCount, chunk{1});
            offset = offset + count;
        end
    end
end
