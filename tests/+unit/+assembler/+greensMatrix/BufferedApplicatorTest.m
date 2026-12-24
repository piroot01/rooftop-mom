classdef BufferedApplicatorTest < unit.Base
% BufferedApplicatorTest: Tests of the repeated products of rooftopMoM.assembler.greensMatrix.BufferedApplicator.

    properties (TestParameter)
        applicator = {'FFTApplicator', 'SplitFFTApplicator', 'LeanSplitFFTApplicator'};

        % countX, countY: plates of a fast and of a slow FFT size, and strips.
        grid = struct('plate', [6, 5], 'paddedPlate', [11, 13], 'stripX', [9, 1], 'stripY', [1, 6]);
    end

    methods (Test)
        function testRepeatedProductsMatchTheDenseMatrix(testCase, applicator, grid)
            % A product must not depend on what the one before left in the buffers.
            [product, matrix, inputs] = testCase.assemble_(applicator, grid);
            buffered = rooftopMoM.assembler.greensMatrix.BufferedApplicator(product);

            for input = inputs
                expected = matrix * input;
                output = buffered.join(buffered.apply(buffered.split(input)));

                testCase.verifyLessThan(norm(buffered.apply(input) - expected) / norm(expected), 1e-12);
                testCase.verifyLessThan(norm(output - expected) / norm(expected), 1e-12);
            end
        end

        function testOutputHasTheFormOfSplit(testCase, applicator, grid)
            % The solver adds the grids of outputs and inputs, so both have zeros where there is no rooftop.
            [product, ~, inputs] = testCase.assemble_(applicator, grid);
            buffered = rooftopMoM.assembler.greensMatrix.BufferedApplicator(product);

            output = buffered.apply(buffered.split(inputs(:, 1)));

            testCase.verifyEqual(buffered.split(buffered.join(output)), output);
        end

        function testNextProductLeavesAnOutputInUse(testCase, applicator, grid)
            [product, ~, inputs] = testCase.assemble_(applicator, grid);
            buffered = rooftopMoM.assembler.greensMatrix.BufferedApplicator(product);

            first = buffered.apply(buffered.split(inputs(:, 1)));
            expected = cellfun(@(part) part + 0, first, 'UniformOutput', false);
            buffered.apply(buffered.split(inputs(:, 2)));

            testCase.verifyEqual(first, expected);
        end
    end

    methods (Access = private)
        function [product, matrix, inputs] = assemble_(testCase, applicator, grid)
        % assemble_: Returns a product, its dense matrix and three random vectors as columns.

            rng(1);
            rooftops = testCase.createRooftops(grid(1), grid(2), 0.1, 0.15, 1);
            generators = testCase.createRandomGenerators(rooftops);
            product = testCase.createProduct(applicator, rooftops, generators);
            matrix = testCase.generateDenseMatrix(generators, rooftops);
            inputs = complex(randn(rooftops.count(), 3), randn(rooftops.count(), 3));
        end
    end
end
