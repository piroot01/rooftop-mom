classdef CompactSpectraTest < unit.Base
% CompactSpectraTest: Tests of rooftopMoM.assembler.greensMatrix.CompactSpectra as built by
%   utils.generateCompactSpectra.

    properties (TestParameter)
        % countX, countY: plates with even and odd FFT sizes, sizes rounded up to a fast FFT size, and strips.
        grid = {[6, 5], [5, 8], [11, 13], [2, 2], [9, 1], [1, 6]};
    end

    methods (Test)
        function testSubbandsMatchTheCirculantEmbedding(testCase, grid)
            generators = testCase.generators_(grid, 1i);
            spectra = rooftopMoM.assembler.greensMatrix.utils.generateCompactSpectra(generators);
            [sizeX, sizeY] = spectra.gridSize();
            pairs = {generators.electric(), spectra.electric(); generators.magneticXX(), spectra.magneticXX(); ...
                generators.magneticYY(), spectra.magneticYY()};

            % A strip has no magnetic generator across it.
            pairs = pairs(~cellfun(@isempty, pairs(:, 1)), :);
            testCase.verifySize(pairs, [1 + sum(grid > 1), 2]);

            % A direction with one face has the even subband only.
            for parityX = 0:double(grid(1) > 1)
                for parityY = 0:double(grid(2) > 1)
                    [rows, columns] = spectra.subbandIndices(parityX, parityY);

                    for n = 1:size(pairs, 1)
                        expected = embeddingSpectrum_(pairs{n, 1}, [sizeX, sizeY], grid > 1);
                        expected = expected((1 + parityX):(1 + (grid(1) > 1)):end, ...
                            (1 + parityY):(1 + (grid(2) > 1)):end);
                        testCase.verifyEqual(pairs{n, 2}(rows, columns), expected, 'AbsTol', 1e-12);
                    end
                end
            end
        end

        function testRealGeneratorsHaveRealSpectra(testCase)
            spectra = rooftopMoM.assembler.greensMatrix.utils.generateCompactSpectra(testCase.generators_([6, 5], 0));

            testCase.verifyTrue(isreal(spectra.electric()) && isreal(spectra.magneticXX()) ...
                && isreal(spectra.magneticYY()));
            testCase.verifyEqual(spectra.memory(), 8 * 3 * 7 * 6);
        end
    end

    methods (Access = private)
        function generators = generators_(testCase, grid, imaginaryUnit)
            rng(1);
            random = @(rows, columns) randn(rows, columns) + imaginaryUnit * randn(rows, columns);
            content = testCase.createRooftops(grid(1), grid(2), 0.1, 0.1, 1).content();
            generators = rooftopMoM.assembler.greensMatrix.Generators(random(grid(1) - 1, grid(2)), ...
                random(grid(1), grid(2) - 1), random(grid(1), grid(2)), content);
        end
    end
end

function spectrum = embeddingSpectrum_(generator, sizes, isSplit)
    % The even extension by the definition: the offset p sits at the row mod(p, 2 * size) + 1.
    periods = sizes .* (1 + isSplit);
    embedding = zeros(periods);
    [offsetsX, offsetsY] = ndgrid(-(size(generator, 1) - 1):(size(generator, 1) - 1), ...
        -(size(generator, 2) - 1):(size(generator, 2) - 1));
    positions = sub2ind(periods, mod(offsetsX, periods(1)) + 1, mod(offsetsY, periods(2)) + 1);
    embedding(positions) = generator(sub2ind(size(generator), abs(offsetsX) + 1, abs(offsetsY) + 1));
    spectrum = fft2(embedding) / 2^nnz(isSplit);
end
