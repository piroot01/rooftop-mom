function bytes = estimateWorkingMemory(~, sizeX, sizeY, content)
% estimateWorkingMemory: Returns the bytes of the arrays alive at the peak of one product, for the subband spectra on a
%   sizeX x sizeY grid. The output is created after most of the buffers are freed and does not add to the peak.
%
%   Inputs:
%       ~: The rooftops, unused; the peak depends on the grid only.
%       sizeX, sizeY: Size of the fast FFT grid of the subbands.
%       content: rooftopMoM.basisFunctions.RooftopContent.
%
%   Output:
%       bytes: Peak memory of one product.

    directionCount = 1 + (content == rooftopMoM.basisFunctions.RooftopContent.BOTH);

    % The total, the spectrum and the subband of every direction, and the work array of the multiplication.
    bytes = 16 * sizeX * sizeY * (3 * directionCount + 1);
end
