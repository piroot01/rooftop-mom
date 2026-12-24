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

        function testJoinReversesSplit(testCase, grid)
            rooftops = testCase.createRooftops(grid(1), grid(2), grid(3), grid(4), 1);
            product = testCase.createProduct('SplitFFTApplicator', rooftops, testCase.createRandomGenerators(rooftops));
            vector = complex((1:rooftops.count()).', 1);

            grids = product.split(vector);

            % One element per face, and only those of the rooftops are not zero.
            testCase.verifyEqual(cellfun(@numel, grids), repmat(prod(grid(1:2)), size(grids)));
            testCase.verifyEqual(sum(cellfun(@nnz, grids)), rooftops.count());
            testCase.verifyEqual(product.join(grids), vector);
        end

        function testPeakMemoryOfTheLeanProductMatchesTheEstimate(testCase)
            % Linux keeps the peak resident memory of the process and resets it on request.
            testCase.assumeTrue(isfile('/proc/self/clear_refs'), 'The peak memory is read from Linux /proc only.');

            % On this grid all arrays exceed 32 MB, so the C library returns them to the system when they are freed and
            % the peak counts every one of them.
            rooftops = testCase.createRooftops(1440, 1500, 0.1, 0.1, 1);
            generators = testCase.createRandomGenerators(rooftops);
            product = testCase.createProduct('LeanSplitFFTApplicator', rooftops, generators);
            input = complex(randn(rooftops.count(), 1), 1);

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
