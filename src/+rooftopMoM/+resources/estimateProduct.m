function [stored, working] = estimateProduct(rooftops, product)
% estimateProduct: Returns the memory of a product with the Green's matrix before it is built: the bytes of its
%   spectra and the bytes alive at the peak of one product.
%
%   Inputs:
%       rooftops: rooftopMoM.basisFunctions.UniformRooftops.
%       product: 'fft', 'splitFFT' or 'leanSplitFFT'.
%
%   Outputs:
%       stored: Bytes of the spectra.
%       working: Bytes of the arrays alive at the peak of one product.

    primitive = rooftops.primitive();
    counts = [primitive.countX(), primitive.countY()];
    content = rooftops.content();
    directionCount = 1 + (content == rooftopMoM.basisFunctions.RooftopContent.BOTH);

    if strcmp(product, 'fft')
        % The circulant embedding mirrors every direction with more than one face onto at least 2 * count - 2 points.
        sizes = arrayfun(@rooftopMoM.assembler.greensMatrix.utils.generateFastFFTSize, max(2 * counts - 2, 1));
        stored = 16 * directionCount^2 * prod(sizes);
    else
        % Every direction with more than one face splits into two subbands of a fast FFT size.
        sizes = [1, 1];

        for dimension = find(counts > 1)
            sizes(dimension) = rooftopMoM.assembler.greensMatrix.utils.generateFastFFTSize(counts(dimension));
        end

        if strcmp(product, 'splitFFT')
            stored = 16 * directionCount^2 * 2^nnz(counts > 1) * prod(sizes);
        else
            % The electric spectrum and a magnetic one per direction, at the frequencies 0, ..., size.
            stored = 16 * (1 + directionCount) * prod(sizes + (counts > 1));
        end
    end

    applicators = struct('fft', 'FFTApplicator', 'splitFFT', 'SplitFFTApplicator', ...
        'leanSplitFFT', 'LeanSplitFFTApplicator');
    working = feval(['rooftopMoM.assembler.greensMatrix.', applicators.(product), '.estimateWorkingMemory'], ...
        rooftops, sizes(1), sizes(2), content);
end
