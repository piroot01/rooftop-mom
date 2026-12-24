function buffers = compute(obj, input, buffers)
% compute: Computes the product in the buffers, see rooftopMoM.assembler.greensMatrix.Applicator.
%
%   NOTE: The y direction is split first (2 FFTs per component) and the x direction second (4 FFTs per component along
%       the contiguous columns), which is the faster order. A direction with a single face has the even subband only.

    [total, spectrum, subband, work] = buffers{:};
    clear buffers;
    [sizeX, sizeY] = obj.spectra_(1).gridSize();

    for parityY = 0:double(sizeY > 1)
        spectrum = obj.extend_(spectrum, input);

        if parityY
            spectrum = obj.scale_(spectrum, obj.modulationY_);
        end

        spectrum = obj.transform_(spectrum, 2);

        % The even subband along x is computed in a copy of the spectrum, the odd one in the spectrum itself.
        subband = obj.copy_(subband, spectrum);
        [subband, work] = obj.applySubband_(subband, work, 0, parityY);

        if sizeX > 1
            spectrum = obj.scale_(spectrum, obj.modulationX_);
            [spectrum, work] = obj.applySubband_(spectrum, work, 1, parityY);
            subband = obj.add_(subband, spectrum, conj(obj.modulationX_));
        end

        subband = obj.transformBack_(subband, 2);

        if parityY
            total = obj.add_(total, subband, conj(obj.modulationY_));
        else
            [total, subband] = deal(subband, total);
        end
    end

    buffers = {total, spectrum, subband, work};
end
