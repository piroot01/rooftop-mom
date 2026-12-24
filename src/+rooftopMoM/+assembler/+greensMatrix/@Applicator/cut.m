function [output, grids] = cut(obj, grids)
% cut: Cuts the grids of a product to the form of split, one element per face and zeros where there is no rooftop.
%
%   Input:
%       grids: 1xD cell of equal arrays, one element per face or more.
%
%   Outputs:
%       output: 1xD cell of arrays with one element per face. Grids of this size are not copied, the output shares them.
%       grids: The grids with zeros where there is no rooftop.

    primitive = obj.rooftops_.primitive();
    [countX, countY] = deal(primitive.countX(), primitive.countY());

    for n = 1:numel(grids)
        [rowCount, columnCount] = obj.rooftops_.gridSize(obj.directions_(n));
        grid = grids{n};
        grids{n} = [];
        grid((rowCount + 1):countX, :) = 0;
        grid(:, (columnCount + 1):countY) = 0;
        grids{n} = grid;
    end

    output = grids;

    if ~isequal(size(grids{1}), [countX, countY])
        output = cellfun(@(grid) grid(1:countX, 1:countY), grids, 'UniformOutput', false);
    end
end
