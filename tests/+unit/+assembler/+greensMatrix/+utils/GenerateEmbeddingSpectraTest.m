classdef GenerateEmbeddingSpectraTest < unit.Base
% GenerateEmbeddingSpectraTest: Tests of rooftopMoM.assembler.greensMatrix.utils.generateEmbeddingSpectra.

    properties (TestParameter)
        % countX, countY and the expected periods: 2 * count - 2, or the next fast FFT size.
        grid = struct( ...
            'exactPeriods', [9, 5; 16, 8], ...
            'paddedPeriods', [12, 23; 24, 45], ...
            'strip', [12, 1; 24, 1] ...
        );
    end

    methods (Test)
        function testPeriodsAreFastFFTSizes(testCase, grid)
            context = testCase.createContext(grid(1, 1), grid(1, 2), 0.1, 0.15, 2, 2 * pi);
            generators = rooftopMoM.assembler.greensMatrix.MomentAssembler().generate(context);
            spectra = rooftopMoM.assembler.greensMatrix.utils.generateEmbeddingSpectra(generators, 0.1, 0.15);
            [sizeX, sizeY] = spectra.gridSize();

            testCase.verifyEqual([sizeX, sizeY], grid(2, :));
        end
    end
end
