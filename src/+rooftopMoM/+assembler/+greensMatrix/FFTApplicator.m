classdef FFTApplicator < rooftopMoM.assembler.greensMatrix.Applicator
% FFTApplicator: Applies a block circulant matrix, given by its 2x2 block spectra, by 2D FFTs. Each rooftop component
%   is zero-padded to the spectral grid, transformed, mixed by the blocks, transformed back and cut to its grid.
%   With the spectra of the circulant embedding (utils.generateEmbeddingSpectra) it applies the Green's matrix, with
%   inverted circulant spectra (Spectra.invert) a circulant preconditioner.

    methods
        function obj = FFTApplicator(rooftops, spectra, content)
            obj@rooftopMoM.assembler.greensMatrix.Applicator(rooftops, spectra, content);
        end
    end

    methods
        function buffers = createBuffers(obj)
        % createBuffers: Returns the grids of the product and an empty place for the work array of the multiplication.

            buffers = {obj.createGrids_(), []};
        end

        function buffers = compute(obj, input, buffers)
        % compute: Computes the product in the buffers, see rooftopMoM.assembler.greensMatrix.Applicator.

            [grids, work] = buffers{:};
            clear buffers;

            grids = obj.extend_(grids, input);
            grids = obj.transform_(grids, 1);
            grids = obj.transform_(grids, 2);
            [grids, work] = obj.spectra_.multiply(grids, work);
            grids = obj.transformBack_(grids, 2);
            grids = obj.transformBack_(grids, 1);

            buffers = {grids, work};
        end
    end

    methods (Static)
        function bytes = estimateWorkingMemory(rooftops, sizeX, sizeY, content)
        % estimateWorkingMemory: Returns the bytes of the arrays alive at the peak of one product, the output included,
        %   for the spectra on a sizeX x sizeY grid.

            gridBytes = 16 * sizeX * sizeY;

            if content == rooftopMoM.basisFunctions.RooftopContent.BOTH
                % The grids of both directions, and next to them the work array or the output.
                bytes = 2 * gridBytes + max(gridBytes, 16 * rooftops.count());
            else
                % The grid of the strip and its product with the spectrum.
                bytes = 2 * gridBytes;
            end
        end
    end
end
