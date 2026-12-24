function buffers = compute(obj, input, buffers)
% compute: Computes the product in the buffers, see rooftopMoM.assembler.greensMatrix.Applicator.
%
%   NOTE: A direction with a single face has the even subband only.

    [total, subband] = buffers{:};
    clear buffers;
    [sizeX, sizeY] = obj.spectra_.gridSize();

    for parityY = 0:double(sizeY > 1)
        for parityX = 0:double(sizeX > 1)
            subband = obj.extend_(subband, input);

            if parityX
                subband = obj.scale_(subband, obj.modulationX_);
            end

            if parityY
                subband = obj.scale_(subband, obj.modulationY_);
            end

            subband = obj.transform_(subband, 2);
            subband = obj.transform_(subband, 1);
            subband = obj.multiply_(subband, parityX, parityY);
            subband = obj.transformBack_(subband, 1);
            subband = obj.transformBack_(subband, 2);

            if parityX
                subband = obj.scale_(subband, conj(obj.modulationX_));
            end

            if parityX + parityY == 0
                total = obj.copy_(total, subband);
            else
                % The modulation of the even subband is one.
                total = obj.add_(total, subband, conj(obj.modulationY_ .^ parityY));
            end
        end
    end

    buffers = {total, subband};
end
