classdef LeanSplitFFTApplicator < rooftopMoM.assembler.greensMatrix.Applicator
% LeanSplitFFTApplicator: Applies the Green's matrix by the split FFT with the least memory, from the compact spectra of
%   utils.generateCompactSpectra.
%   The subbands are computed one after another in the same buffer. The blocks of the matrix are never formed: at every
%   frequency the current gives the charge, the charge its potential and the potential its gradient. For a plate, the
%   spectra take 3 arrays of about the grid size and the product 4, together a quarter of the memory of the
%   FFTApplicator, at the price of 32 FFTs instead of the 24 of the SplitFFTApplicator and of more copies.

    properties (Access = private)
        % Rooftop directions of the grid, 'xy' for a plate and 'x' or 'y' for a strip.
        directions_;

        % Odd subband modulations in the x (column) and the y (row) direction.
        modulationX_;
        modulationY_;
    end

    methods
        function obj = LeanSplitFFTApplicator(rooftops, spectra, content)
            obj@rooftopMoM.assembler.greensMatrix.Applicator(rooftops, spectra, content);

            directions = 'xy';
            obj.directions_ = directions([rooftops.countDir('x'), rooftops.countDir('y')] > 0);

            [sizeX, sizeY] = spectra.gridSize();
            obj.modulationX_ = rooftopMoM.assembler.greensMatrix.utils.generateSubbandModulation(sizeX, 1);
            obj.modulationY_ = rooftopMoM.assembler.greensMatrix.utils.generateSubbandModulation(sizeY, 2);
        end
    end

    methods
        output = apply(obj, input);
    end

    methods (Static)
        bytes = estimateWorkingMemory(rooftops, sizeX, sizeY, content);
    end

    methods (Access = private)
        buffer = extend_(obj, buffer, input);

        buffer = multiply_(obj, buffer, parityX, parityY);

        output = cut_(obj, total);
    end
end
