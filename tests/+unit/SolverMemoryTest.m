classdef (TestTags = {'Slow'}) SolverMemoryTest < unit.Base
% SolverMemoryTest: The memory of solves with the products of rooftopMoM. On the grid of the tests every array exceeds
%   32 MB, so the C library maps it on its own: new arrays show as page faults and freed ones leave the peak.

    properties (TestParameter)
        method = {'cg', 'gmres'};
        product = {'splitFFT', 'leanSplitFFT'};
    end

    methods (TestMethodSetup)
        function assumeLinux(testCase)
            testCase.assumeTrue(isfile('/proc/self/clear_refs'), 'The memory is read from Linux /proc only.');
        end
    end

    methods (Test)
        function testIterationsUseNoNewMemory(testCase, product)
            [operator, preconditioner, vector] = testCase.assemble_(product);
            countFaults = @(count) testCase.countFaults_(operator, preconditioner, vector, count);
            countFaults(2);

            % The first two iterations create the arrays, and the end of the solve is the same for both counts. A single
            % new array would be half of a vector; the lean product uses temporaries of 1 MB.
            perIteration = (countFaults(6) - countFaults(3)) / 3;

            testCase.verifyLessThan(perIteration, 0.1 * 16 * numel(vector) / 4096);
        end

        function testPeakMatchesTheEstimate(testCase, method, product)
            [operator, preconditioner, vector] = testCase.assemble_(product);
            solver = rooftopMoM.Solver('method', method, 'tolerance', 1e-14, 'maxIterationCount', 6, 'restart', 6);
            solve = @() solver.solve(operator, vector, 'preconditioner', preconditioner);

            % A first solve loads the code and the plans of the FFTs, so only the arrays remain to be measured.
            solve();
            baseline = testCase.readProcessMemory('VmRSS');
            testCase.resetPeakMemory();
            solve();
            peak = testCase.readProcessMemory('VmHWM') - baseline;

            estimate = rooftopMoM.resources.estimateSolver(numel(vector), method, true, 6, 6) ...
                + operator.workingMemory() + preconditioner.workingMemory();
            testCase.verifyLessThanOrEqual(peak, 1.02 * estimate);
            testCase.verifyGreaterThanOrEqual(peak, 0.7 * estimate);
        end
    end

    methods (Access = private)
        function [operator, preconditioner, vector] = assemble_(~, product)
            problem = rooftopMoM.Problem(rooftopMoM.Mesh(1440, 1500, 1 / 1440, 1 / 1500), 2 * pi, 'quadratureOrder', 1);
            operator = rooftopMoM.Operator(problem, 'product', product);
            preconditioner = rooftopMoM.Preconditioner(problem);
            vector = complex(ones(problem.rooftopCount(), 1), 1);
        end

        function count = countFaults_(testCase, operator, preconditioner, vector, iterationCount)
        % countFaults_: Returns the page faults of a solve with a fixed number of iterations.

            solver = rooftopMoM.Solver('tolerance', 1e-14, 'maxIterationCount', iterationCount);
            before = testCase.readPageFaults();
            solver.solve(operator, vector, 'preconditioner', preconditioner);
            count = testCase.readPageFaults() - before;
        end
    end
end
