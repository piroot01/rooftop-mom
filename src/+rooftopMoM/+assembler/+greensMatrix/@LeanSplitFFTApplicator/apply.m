function output = apply(obj, input)
% apply: Returns the product of the Green's matrix with a vector of rooftop coefficients.
%
%   Input:
%       input: Nx1 vector of the rooftop coefficients, the x-directed rooftops first.
%
%   Output:
%       output: Nx1 vector of the product.
%
%   NOTE: The buffer and the total hold one grid per rooftop direction. Every step overwrites one of them, which MATLAB
%       does in place, so no other array of the grid size is created.

    [sizeX, sizeY] = obj.spectra_.gridSize();
    buffer = zeros(sizeX, sizeY, numel(obj.directions_), 'like', 1i);
    total = zeros(sizeX, sizeY, numel(obj.directions_), 'like', 1i);

    % A direction with a single face has the even subband only.
    for parityY = 0:double(sizeY > 1)
        for parityX = 0:double(sizeX > 1)
            buffer = obj.extend_(buffer, input);
            buffer = modulate_(buffer, parityX, parityY, obj.modulationX_, obj.modulationY_);

            buffer = fft(fft(buffer, [], 2), [], 1);
            buffer = obj.multiply_(buffer, parityX, parityY);
            buffer = ifft(ifft(buffer, [], 1), [], 2);

            buffer = modulate_(buffer, parityX, parityY, conj(obj.modulationX_), conj(obj.modulationY_));
            total = total + buffer;
        end
    end

    clear buffer;
    output = obj.cut_(total);
end

function buffer = modulate_(buffer, parityX, parityY, modulationX, modulationY)
    if parityX
        buffer = buffer .* modulationX;
    end

    if parityY
        buffer = buffer .* modulationY;
    end
end
