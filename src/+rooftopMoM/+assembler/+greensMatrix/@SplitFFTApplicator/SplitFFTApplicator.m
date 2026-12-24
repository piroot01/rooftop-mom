classdef SplitFFTApplicator < rooftopMoM.assembler.greensMatrix.Applicator
% SplitFFTApplicator: Applies the Green's matrix by the split (subband) FFT with the fewest operations, from the
%   subband spectra of utils.generateSubbandSpectra.
%   Only arrays of the (fast FFT) grid size are transformed, with no zero-padding to the doubled circulant. In 2D the
%   transforms of the first split direction are shared by two subbands (24 FFTs in total), which keeps more arrays
%   alive than the LeanSplitFFTApplicator.

    properties (Access = private)
        % Odd subband modulations in the x (column) and the y (row) direction.
        modulationX_;
        modulationY_;
    end

    methods
        function obj = SplitFFTApplicator(rooftops, spectra, content)
            obj@rooftopMoM.assembler.greensMatrix.Applicator(rooftops, spectra, content);

            [sizeX, sizeY] = spectra(1).gridSize();
            obj.modulationX_ = rooftopMoM.assembler.greensMatrix.utils.generateSubbandModulation(sizeX, 1);
            obj.modulationY_ = rooftopMoM.assembler.greensMatrix.utils.generateSubbandModulation(sizeY, 2);
        end
    end

    methods
        function buffers = createBuffers(obj)
        % createBuffers: Returns the grids of the spectrum, and empty places for those of the total and of one subband
        %   and for the work array of the multiplication.

            empty = cell(1, numel(obj.directions_));
            buffers = {empty, obj.createGrids_(), empty, []};
        end

        buffers = compute(obj, input, buffers);
    end

    methods (Static)
        bytes = estimateWorkingMemory(rooftops, sizeX, sizeY, content);
    end

    methods (Access = private)
        [grids, work] = applySubband_(obj, grids, work, parityX, parityY);
    end
end
