function grids = multiply_(obj, grids, parityX, parityY)
% multiply_: Multiplies the spectrum of the current by the Green's matrix at the frequencies of one subband.
%
%   Inputs:
%       grids: 1xD cell of the spectra of the current, sizeX x sizeY arrays.
%       parityX: 0 or 1, the parity of the frequencies in the x direction.
%       parityY: 0 or 1, the parity of the frequencies in the y direction.
%
%   Output:
%       grids: Spectra of the product.
%
%   NOTE: The Green's matrix is M - D.' * E * D with the magnetic part M, the electric part E and the divergence D. At
%       one frequency, D is the difference d = (1 - conj(shift)) / faceSize of each direction and D.' its conjugate.

    [sizeX, sizeY] = obj.spectra_.gridSize();
    [shiftX, shiftY] = rooftopMoM.assembler.greensMatrix.utils.generateShiftPhases(sizeX, sizeY, parityX, parityY);
    differenceX = (1 - conj(shiftX)) / obj.rooftops_.primitive().sizeX();
    differenceY = (1 - conj(shiftY)) / obj.rooftops_.primitive().sizeY();

    electric = obj.spectra_.electric();
    magnetic = struct('x', obj.spectra_.magneticXX(), 'y', obj.spectra_.magneticYY());
    [rows, columns] = obj.spectra_.subbandIndices(parityX, parityY);

    for chunk = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(sizeX, sizeY)
        stored = columns(chunk{1});
        difference = struct('x', differenceX, 'y', differenceY(chunk{1}));

        charge = 0;

        for n = 1:numel(obj.directions_)
            direction = obj.directions_(n);
            current.(direction) = grids{n}(:, chunk{1});
            charge = charge + difference.(direction) .* current.(direction);
        end

        potential = electric(rows, stored) .* charge;

        for n = 1:numel(obj.directions_)
            direction = obj.directions_(n);
            grids{n}(:, chunk{1}) = magnetic.(direction)(rows, stored) .* current.(direction) ...
                - conj(difference.(direction)) .* potential;
        end
    end
end
