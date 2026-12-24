classdef CompactSpectra
% CompactSpectra: The spectra of the three generators of the Green's matrix for all subbands, every value stored once.
%   The circulant embedding of a direction with more than one face has the frequencies f = 0, ..., 2 * size - 1. The
%   generators are even in both offsets, so their spectra are even too, S(2 * size - f) = S(f), and the frequencies
%   0, ..., size are enough. For a plate this is a quarter of the grid: 3 arrays of about the grid size instead of the
%   16 in the Spectra of its subbands. The subband of a parity has the frequencies 2 * m + parity, m = 0, ..., size - 1.

    properties (Access = private)
        magneticXX_;
        magneticYY_;
        electric_;
    end

    methods
        function obj = CompactSpectra(magneticXX, magneticYY, electric)
            obj.magneticXX_ = magneticXX;
            obj.magneticYY_ = magneticYY;
            obj.electric_ = electric;
        end
    end

    methods
        function [sizeX, sizeY] = gridSize(obj)
        % gridSize: Returns the size of the frequency grid of one subband.

            sizeX = max(size(obj.electric_, 1) - 1, 1);
            sizeY = max(size(obj.electric_, 2) - 1, 1);
        end

        function [rows, columns] = subbandIndices(obj, parityX, parityY)
        % subbandIndices: Returns where the frequencies of a subband are stored: its spectrum of a generator is
        %   electric(rows, columns), and the same for the magnetic ones.
        %
        %   Inputs:
        %       parityX: 0 or 1, the parity of the frequencies in the x direction.
        %       parityY: 0 or 1, the parity of the frequencies in the y direction.
        %
        %   Outputs:
        %       rows: 1 x sizeX row indices.
        %       columns: 1 x sizeY column indices.

            [sizeX, sizeY] = obj.gridSize();
            rows = findStored_(sizeX, parityX);
            columns = findStored_(sizeY, parityY);
        end

        function bytes = memory(obj)
        % memory: Returns the bytes of the stored spectra.

            bytes = rooftopMoM.assembler.utils.generateByteCount(obj.magneticXX_, obj.magneticYY_, obj.electric_);
        end

        function magneticXX = magneticXX(obj)
            magneticXX = obj.magneticXX_;
        end

        function magneticYY = magneticYY(obj)
            magneticYY = obj.magneticYY_;
        end

        function electric = electric(obj)
            electric = obj.electric_;
        end
    end
end

function indices = findStored_(count, parity)
    frequencies = 2 * (0:(count - 1)) + parity;

    % A frequency above count is read at its mirror image.
    indices = min(frequencies, 2 * count - frequencies) + 1;
end
