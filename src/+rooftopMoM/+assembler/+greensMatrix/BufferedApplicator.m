classdef BufferedApplicator < handle
% BufferedApplicator: The product of an Applicator for the iterations of a solver. It keeps the buffers while it lives,
%   so only the first product writes into new memory.
%   A solver can also keep its vectors in the grids the product computes on, which saves the copies between the two
%   forms: split returns the grids of an Nx1 vector, apply takes and returns grids too, and join returns the Nx1 vector.

    properties (Access = private)
        % rooftopMoM.assembler.greensMatrix.Applicator.
        applicator_;

        buffers_;
    end

    methods
        function obj = BufferedApplicator(applicator)
            obj.applicator_ = applicator;
            obj.buffers_ = applicator.createBuffers();
        end
    end

    methods
        function output = apply(obj, input)
        % apply: Returns the product with a vector of rooftop coefficients.
        %
        %   Input:
        %       input: Nx1 vector of the rooftop coefficients, or its grids from split.
        %
        %   Output:
        %       output: The product in the form of the input.
        %
        %   NOTE: The grids of the output share the memory of the buffers. The next product leaves an output that is
        %       still in use as it is, but then it needs new memory, so a solver clears the output first.

            % Without the reference in the object, the buffers are overwritten in place.
            buffers = obj.buffers_;
            obj.buffers_ = [];
            buffers = obj.applicator_.compute(input, buffers);

            product = buffers{1};
            buffers{1} = [];

            if iscell(input)
                [output, product] = obj.applicator_.cut(product);
            else
                output = obj.applicator_.join(product);
            end

            buffers{1} = product;
            obj.buffers_ = buffers;
        end

        function grids = split(obj, vector)
        % split: Returns the grids of an Nx1 vector of rooftop coefficients.

            grids = obj.applicator_.split(vector);
        end

        function vector = join(obj, grids)
        % join: Returns the Nx1 vector of rooftop coefficients of the grids.

            vector = obj.applicator_.join(grids);
        end
    end
end
