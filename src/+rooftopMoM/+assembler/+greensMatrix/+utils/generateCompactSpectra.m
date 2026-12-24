function spectra = generateCompactSpectra(generators)
% generateCompactSpectra: Returns the spectra of the generators for the lean split-FFT product.
%   In every direction with more than one face, a generator t(0), ..., t(n - 1) is even in its offset. It is embedded
%   into a circulant of the period 2 * size, with size the smallest fast FFT size not below n. The spectrum is the
%   cosine transform (DCT-I)
%       S(f) = t(0) + 2 * (t(1) * cos(pi * f / size) + ... + t(n - 1) * cos(pi * f * (n - 1) / size)),
%   and the frequencies f = 0, ..., size hold all its values. It is computed as the FFT of the mirrored generator.
%
%   Input:
%       generators: rooftopMoM.assembler.greensMatrix.Generators.
%
%   Output:
%       spectra: rooftopMoM.assembler.greensMatrix.CompactSpectra with the factor 1/2 per split direction included.

    start = tic;
    counts = size(generators.electric());
    frequencyCounts = [1, 1];

    for dimension = find(counts > 1)
        frequencyCounts(dimension) = ...
            rooftopMoM.assembler.greensMatrix.utils.generateFastFFTSize(counts(dimension)) + 1;
    end

    spectra = rooftopMoM.assembler.greensMatrix.CompactSpectra(transform_(generators.magneticXX(), frequencyCounts), ...
        transform_(generators.magneticYY(), frequencyCounts), transform_(generators.electric(), frequencyCounts));

    rooftopMoM.logging.Logger.instance().info('Generated the compact spectra in %.3f s (%.1f MB).', toc(start), ...
        spectra.memory() / 2^20);
end

function spectrum = transform_(generator, frequencyCounts)
    if isempty(generator)
        spectrum = [];
        return;
    end

    spectrum = zeros(frequencyCounts, 'like', generator);
    spectrum(1:size(generator, 1), 1:size(generator, 2)) = generator;

    for dimension = find(frequencyCounts > 1)
        spectrum = transformDirection_(spectrum, dimension);
    end
end

function values = transformDirection_(values, dimension)
    % The transform overwrites the values chunk by chunk, so it needs no second array of their size.
    count = size(values, dimension);
    mirrored = [1:count, (count - 1):(-1):2];
    otherCount = size(values, 3 - dimension);

    for chunk = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(numel(mirrored), otherCount)
        if dimension == 1
            part = fft(values(mirrored, chunk{1}), [], 1) / 2;
            part = part(1:count, :);
        else
            part = fft(values(chunk{1}, mirrored), [], 2) / 2;
            part = part(:, 1:count);
        end

        % The spectrum of a real even generator is real; drop the rounding in the imaginary part.
        if isreal(values)
            part = real(part);
        end

        if dimension == 1
            values(:, chunk{1}) = part;
        else
            values(chunk{1}, :) = part;
        end
    end
end
