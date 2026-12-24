function grids = extend_(obj, grids, input)
% extend_: Writes the rooftop coefficients into the grids and fills the rest of them with zeros.
%
%   Inputs:
%       grids: 1xD cell of equal arrays, one element per face or more; their values are overwritten.
%       input: Nx1 vector of the rooftop coefficients, or its grids from split.
%
%   Output:
%       grids: The extended coefficients.

    offset = 0;

    for n = 1:numel(grids)
        grid = grids{n};
        grids{n} = [];

        if iscell(input)
            grid = writeGrid_(grid, input{n});
        else
            [rowCount, columnCount] = obj.rooftops_.gridSize(obj.directions_(n));
            grid = writeVector_(grid, input, offset, rowCount, columnCount);
            offset = offset + rowCount * columnCount;
        end

        grids{n} = grid;
    end
end

function grid = writeGrid_(grid, source)
    if isequal(size(grid), size(source))
        % The sum writes a copy into the memory of the grid; a plain assignment would share the source.
        grid = source + 0;
    else
        [rowCount, columnCount] = size(source);
        grid(1:rowCount, 1:columnCount) = source;
        grid = clearRest_(grid, rowCount, columnCount);
    end
end

function grid = writeVector_(grid, vector, offset, rowCount, columnCount)
    for chunk = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(rowCount, columnCount)
        count = rowCount * numel(chunk{1});
        grid(1:rowCount, chunk{1}) = reshape(vector((offset + 1):(offset + count)), rowCount, []);
        offset = offset + count;
    end

    grid = clearRest_(grid, rowCount, columnCount);
end

function grid = clearRest_(grid, rowCount, columnCount)
    grid((rowCount + 1):end, 1:columnCount) = 0;
    grid(:, (columnCount + 1):end) = 0;
end
