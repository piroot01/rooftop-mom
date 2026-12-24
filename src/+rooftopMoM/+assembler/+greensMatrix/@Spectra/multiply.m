function [grids, work] = multiply(obj, grids, work)
% multiply: Multiplies grids of the frequencies by the spectra, by the 2x2 block at every frequency.
%
%   Inputs:
%       grids: 1x2 cell of the arrays of the x- and the y-directed rooftops, 1x1 for a strip.
%       work: Array that may be overwritten, empty for none.
%
%   Outputs:
%       grids: The products, in the memory of the inputs.
%       work: Array of the size of a grid for the next multiplication.

    if isscalar(grids)
        grids{1} = [obj.blockXX_, obj.blockYY_] .* grids{1};
        return;
    end

    [gridX, gridY] = grids{:};
    [blockXX, blockXY, blockYX, blockYY] = deal(obj.blockXX_, obj.blockXY_, obj.blockYX_, obj.blockYY_);
    clear grids;

    % The y-directed product still needs the old gridX, so the x-directed one is written into the work array.
    work = blockXX .* gridX + blockXY .* gridY;
    gridY = blockYX .* gridX + blockYY .* gridY;
    grids = {work, gridY};
    work = gridX;
end
