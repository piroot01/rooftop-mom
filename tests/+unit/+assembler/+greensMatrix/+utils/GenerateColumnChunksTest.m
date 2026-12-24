classdef GenerateColumnChunksTest < unit.Base
% GenerateColumnChunksTest: Tests of rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks.

    properties (TestParameter)
        % rowCount, columnCount: one chunk, a last chunk with fewer columns, and columns longer than a chunk.
        grid = {[5, 4], [1000, 131], [70000, 3], [1, 200000]};
    end

    methods (Test)
        function testChunksCoverTheColumnsInOrder(testCase, grid)
            chunks = rooftopMoM.assembler.greensMatrix.utils.generateColumnChunks(grid(1), grid(2));

            testCase.verifyEqual([chunks{:}], 1:grid(2));
            testCase.verifyLessThanOrEqual(grid(1) * cellfun(@numel, chunks), max(2^16, grid(1)));
        end
    end
end
