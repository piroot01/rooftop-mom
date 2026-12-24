function bytes = estimateWorkingMemory(~, sizeX, sizeY, content)
% estimateWorkingMemory: Returns the bytes of the arrays alive at the peak of one product, for the compact spectra of
%   subbands on a sizeX x sizeY grid. The output is created after the subband is freed and does not add to the peak.
%
%   Inputs:
%       ~: The rooftops, unused; the peak depends on the grid only.
%       sizeX, sizeY: Size of the fast FFT grid of the subbands.
%       content: rooftopMoM.basisFunctions.RooftopContent.
%
%   Output:
%       bytes: Peak memory of one product.

    directionCount = 1 + (content == rooftopMoM.basisFunctions.RooftopContent.BOTH);
    chunks = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(sizeX, sizeY);

    % The subband, the total and up to 7 chunks at once while the spectrum is multiplied.
    bytes = 16 * sizeX * (2 * directionCount * sizeY + 7 * numel(chunks{1}));
end
