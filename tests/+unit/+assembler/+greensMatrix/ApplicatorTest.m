classdef ApplicatorTest < unit.Base
% ApplicatorTest: Tests of the three products with the Green's matrix against the dense matrix of the generators.

    properties (TestParameter)
        applicator = {'FFTApplicator', 'SplitFFTApplicator', 'LeanSplitFFTApplicator'};

        % countX, countY, sizeX, sizeY
        grid = struct( ...
            'plate', [5, 4, 0.1, 0.15], ...
            'oddPlate', [11, 7, 0.1, 0.1], ...
            'paddedPlate', [12, 23, 0.1, 0.1], ...
            'twoFacesWide', [2, 5, 0.1, 0.1], ...
            'stripX', [9, 1, 0.1, 0.02], ...
            'stripY', [1, 6, 0.03, 0.1] ...
        );
    end

    methods (Test)
        function testMatchesTheDenseMatrix(testCase, applicator, grid)
            context = testCase.createContext(grid(1), grid(2), grid(3), grid(4), 3, 2 * pi);
            rooftops = context.rooftops();
            generators = rooftopMoM.assembler.greensMatrix.MomentAssembler().generate(context);
            product = testCase.createProduct(applicator, rooftops, generators);

            rng(1);
            input = complex(randn(rooftops.count(), 1), randn(rooftops.count(), 1));
            expected = testCase.generateDenseMatrix(generators, rooftops) * input;

            testCase.verifyLessThan(norm(product.apply(input) - expected) / norm(expected), 1e-12);
        end

        function testMemoryIsReported(testCase, applicator)
            context = testCase.createContext(5, 4, 0.1, 0.15, 3, 2 * pi);
            generators = rooftopMoM.assembler.greensMatrix.MomentAssembler().generate(context);
            product = testCase.createProduct(applicator, context.rooftops(), generators);

            testCase.verifyGreaterThan(product.memory(), 0);
            testCase.verifyGreaterThan(product.workingMemory(), 16 * context.rooftops().count());
        end

        function testPeakMemoryOfTheLeanProductMatchesTheEstimate(testCase)
            % Linux keeps the peak resident memory of the process and resets it on request.
            testCase.assumeTrue(isfile('/proc/self/clear_refs'), 'The peak memory is read from Linux /proc only.');

            % The product does not depend on the values of the generators. On this grid all its arrays exceed 32 MB, so
            % the C library returns them to the system when they are freed and the peak counts every one of them.
            [countX, countY] = deal(1024, 1080);
            rooftops = testCase.createRooftops(countX, countY, 0.1, 0.1, 1);
            random = @(rows, columns) complex(randn(rows, columns), randn(rows, columns));
            generators = rooftopMoM.assembler.greensMatrix.Generators(random(countX - 1, countY), ...
                random(countX, countY - 1), random(countX, countY), rooftops.content());
            product = testCase.createProduct('LeanSplitFFTApplicator', rooftops, generators);
            input = random(rooftops.count(), 1);

            % A first product loads the code and the plans of the FFTs, so only the arrays remain to be measured.
            product.apply(input);
            baseline = testCase.readProcessMemory('VmRSS');
            testCase.resetPeakMemory();
            product.apply(input);
            peak = testCase.readProcessMemory('VmHWM') - baseline;

            testCase.verifyLessThanOrEqual(peak, 1.02 * product.workingMemory());
            testCase.verifyGreaterThanOrEqual(peak, 0.85 * product.workingMemory());
        end
    end
end
