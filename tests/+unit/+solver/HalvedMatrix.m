classdef HalvedMatrix
% HalvedMatrix: A matrix that offers its products on the two halves of a vector, for the tests of the solvers.

    properties (Access = private)
        matrix_;
    end

    methods
        function obj = HalvedMatrix(matrix)
            obj.matrix_ = matrix;
        end
    end

    methods
        function parts = split(~, vector)
            half = floor(numel(vector) / 2);
            parts = {vector(1:half), vector((half + 1):end)};
        end

        function vector = join(~, parts)
            vector = vertcat(parts{:});
        end

        function output = apply(obj, input)
        % apply: Returns the product with an Nx1 vector, or with its halves and then in halves as well.

            if iscell(input)
                output = obj.split(obj.matrix_ * obj.join(input));
            else
                output = obj.matrix_ * input;
            end
        end
    end
end
