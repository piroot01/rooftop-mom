function [grids, work] = applySubband_(obj, grids, work, parityX, parityY)
% applySubband_: Transforms the grids along x, multiplies them by the spectra of one subband and transforms them back.
%
%   Inputs:
%       grids: 1xD cell of the grids, transformed along y and modulated along both directions already.
%       work: Array for the multiplication, empty for a new one.
%       parityX: 0 or 1, the parity of the frequencies in the x direction.
%       parityY: 0 or 1, the parity of the frequencies in the y direction.
%
%   Outputs:
%       grids: The products, in the memory of the inputs.
%       work: Array for the next multiplication.

    % The spectra of the parities along x come first, a single one if x is not split.
    index = 1 + parityX + (1 + (numel(obj.modulationX_) > 1)) * parityY;

    grids = obj.transform_(grids, 1);
    [grids, work] = obj.spectra_(index).multiply(grids, work);
    grids = obj.transformBack_(grids, 1);
end
