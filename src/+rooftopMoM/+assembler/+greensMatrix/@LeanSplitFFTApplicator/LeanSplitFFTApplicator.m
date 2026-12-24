classdef LeanSplitFFTApplicator < rooftopMoM.assembler.greensMatrix.Applicator
% LeanSplitFFTApplicator: Applies the Green's matrix by the split FFT with the least memory, from the compact spectra of
%   utils.generateCompactSpectra.
%   The subbands are computed one after another in the same grids. The blocks of the matrix are never formed: at every
%   frequency the current gives the charge, the charge its potential and the potential its gradient. For a plate, the
%   spectra take 3 arrays of about the grid size and the product 4, together a quarter of the memory of the
%   FFTApplicator, at the price of 32 FFTs instead of the 24 of the SplitFFTApplicator and of more copies.

    properties (Access = private)
        % Odd subband modulations in the x (column) and the y (row) direction.
        modulationX_;
        modulationY_;
    end

    methods
        function obj = LeanSplitFFTApplicator(rooftops, spectra, content)
            obj@rooftopMoM.assembler.greensMatrix.Applicator(rooftops, spectra, content);

            [sizeX, sizeY] = spectra.gridSize();
            obj.modulationX_ = rooftopMoM.assembler.greensMatrix.utils.generateSubbandModulation(sizeX, 1);
            obj.modulationY_ = rooftopMoM.assembler.greensMatrix.utils.generateSubbandModulation(sizeY, 2);
        end
    end

    methods
        function buffers = createBuffers(obj)
        % createBuffers: Returns the grids of one subband and empty places for those of the total.

            buffers = {cell(1, numel(obj.directions_)), obj.createGrids_()};
        end

        buffers = compute(obj, input, buffers);
    end

    methods (Static)
        bytes = estimateWorkingMemory(rooftops, sizeX, sizeY, content);
    end

    methods (Access = private)
        grids = multiply_(obj, grids, parityX, parityY);
    end
end
