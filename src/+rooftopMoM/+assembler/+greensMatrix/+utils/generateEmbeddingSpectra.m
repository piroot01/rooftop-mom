function spectra = generateEmbeddingSpectra(generators, faceSizeX, faceSizeY)
% generateEmbeddingSpectra: Returns the block spectra of the Green's matrix on the grid of its circulant embedding,
%   for the FFTApplicator. In every direction with more than one face, the symmetric Toeplitz generator
%   t(0), ..., t(n - 1) is mirrored into the circulant t(0), ..., t(n - 1), 0, ..., 0, t(n - 1), ..., t(1). Its period
%   is the smallest fast FFT size not below 2n - 2; at 2n - 2 itself, the two copies of t(n - 1) coincide.
%   The magnetic generators are zero-padded to the size of the electric one first, so all blocks share one grid.
%
%   Inputs:
%       generators: rooftopMoM.assembler.greensMatrix.Generators.
%       faceSizeX: Face size in the x direction.
%       faceSizeY: Face size in the y direction.
%
%   Output:
%       spectra: rooftopMoM.assembler.greensMatrix.Spectra.

    start = tic;
    [countX, countY] = size(generators.electric());
    mirroredX = generateMirroredIndices_(countX);
    mirroredY = generateMirroredIndices_(countY);
    embed = @(generator) fft2(mirror_(rooftopMoM.assembler.utils.padWithZeros(generator, countX + 1, countY + 1), ...
        mirroredX, mirroredY));

    [shiftX, shiftY] = rooftopMoM.assembler.greensMatrix.utils.generateShiftPhases( ...
        numel(mirroredX), numel(mirroredY), 0, 0);

    spectra = rooftopMoM.assembler.greensMatrix.utils.generateBlockSpectra(embed(generators.magneticXX()), ...
        embed(generators.magneticYY()), embed(generators.electric()), generators.content(), faceSizeX, faceSizeY, ...
        shiftX, shiftY);

    rooftopMoM.logging.Logger.instance().info('Generated the embedding spectra in %.3f s (%.1f MB).', toc(start), ...
        spectra.memory() / 2^20);
end

function indices = generateMirroredIndices_(count)
    period = rooftopMoM.assembler.greensMatrix.utils.generateFastFFTSize(max(2 * count - 2, 1));
    offsets = 0:(period - 1);

    % The offset d stands for the distance min(d, period - d). The index count + 1 is the zero padding.
    indices = min(min(offsets, period - offsets), count) + 1;
end

function mirrored = mirror_(generator, mirroredX, mirroredY)
    if isempty(generator)
        mirrored = [];
        return;
    end

    mirrored = generator(mirroredX, mirroredY);
end
