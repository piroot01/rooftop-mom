classdef (Abstract) Applicator
% Applicator: Base of the matrix-free products with the Green's matrix of a uniform grid. The rooftop coefficients are
%   ordered as in rooftopMoM.basisFunctions.UniformRooftops: the x-directed rooftops first.
%   A product computes on grids, a 1xD cell of equal arrays with one array per rooftop direction, D = 2 for a plate and
%   1 for a strip. The rooftop (m, n) of a direction is the element (m, n) of its array, the other elements are zero.
%
%   NOTE: The first write into new memory is slow, because the system clears every page of it, and it can take longer
%       than the computation. A product therefore computes in buffers that the next product can use again. MATLAB
%       overwrites an array in place only if no other variable or cell refers to it, so the steps of a product take an
%       array out of its cell, change it and put it back.

    properties (Access = protected)
        rooftops_ rooftopMoM.basisFunctions.UniformRooftops;

        % Spectra, an array of them for the subbands, or CompactSpectra.
        spectra_;

        content_ rooftopMoM.basisFunctions.RooftopContent;

        % Rooftop directions of the grids, 'xy' for a plate and 'x' or 'y' for a strip.
        directions_ char;
    end

    methods
        function obj = Applicator(rooftops, spectra, content)
            obj.rooftops_ = rooftops;
            obj.spectra_ = spectra;
            obj.content_ = content;

            directions = 'xy';
            obj.directions_ = directions([rooftops.countDir('x'), rooftops.countDir('y')] > 0);
        end
    end

    methods
        function spectra = spectra(obj)
            spectra = obj.spectra_;
        end

        function bytes = memory(obj)
        % memory: Returns the bytes of the stored spectra.

            bytes = obj.spectra_.memory();
        end

        function bytes = workingMemory(obj)
        % workingMemory: Returns the bytes of the arrays alive at the peak of one product, the output included.

            [sizeX, sizeY] = obj.spectra_(1).gridSize();
            bytes = obj.estimateWorkingMemory(obj.rooftops_, sizeX, sizeY, obj.content_);
        end

        function output = apply(obj, input)
        % apply: Returns the product with a vector of rooftop coefficients.
        %
        %   Input:
        %       input: Nx1 vector of the rooftop coefficients.
        %
        %   Output:
        %       output: Nx1 vector of the product.

            buffers = obj.compute(input, obj.createBuffers());

            % The output is created after the other buffers are freed, so it does not add to the peak memory.
            product = buffers{1};
            clear buffers;
            output = obj.join(product);
        end

        function grids = split(obj, vector)
        % split: Returns the grids of an Nx1 vector of rooftop coefficients, with one element per face.

            primitive = obj.rooftops_.primitive();
            grids = obj.extend_(obj.createGrids_(primitive.countX(), primitive.countY()), vector);
        end

        vector = join(obj, grids);

        [output, grids] = cut(obj, grids);
    end

    methods (Abstract)
        % createBuffers: Returns the buffers of compute, a cell whose first element will be the grids of the product.
        %   Arrays that are first written as a whole may be left empty, so their creation costs nothing.
        buffers = createBuffers(obj);

        % compute: Returns the buffers with the product in the first of them. The input is an Nx1 vector of rooftop
        %   coefficients or its grids from split. The elements of the product without a rooftop are not cleared.
        buffers = compute(obj, input, buffers);
    end

    methods (Abstract, Static)
        % estimateWorkingMemory: Returns the bytes of the arrays alive at the peak of one product, the output included,
        %   for the spectra on a sizeX x sizeY grid, before any spectra exist.
        bytes = estimateWorkingMemory(rooftops, sizeX, sizeY, content);
    end

    methods (Access = protected)
        function grids = createGrids_(obj, sizeX, sizeY)
        % createGrids_: Returns grids of complex zeros, by default of the size of the spectra.

            if nargin < 3
                [sizeX, sizeY] = obj.spectra_(1).gridSize();
            end

            grids = cell(1, numel(obj.directions_));

            for n = 1:numel(grids)
                grids{n} = zeros(sizeX, sizeY, 'like', 1i);
            end
        end

        grids = extend_(obj, grids, input);
    end

    methods (Static, Access = protected)
        function target = copy_(target, grids)
        % copy_: Returns the grids in the memory of the target, whose arrays may be empty.

            for n = 1:numel(grids)
                source = grids{n};
                grid = target{n}; %#ok<NASGU> The sum below is written into this array.
                target{n} = [];
                grid = source + 0;
                target{n} = grid;
            end
        end

        function grids = scale_(grids, factor)
        % scale_: Returns the grids times a factor, a scalar or a vector along one direction.

            for n = 1:numel(grids)
                grid = grids{n};
                grids{n} = [];
                grid = grid .* factor;
                grids{n} = grid;
            end
        end

        function total = add_(total, grids, factor)
        % add_: Returns the total plus the grids times a factor.

            for n = 1:numel(total)
                source = grids{n};
                grid = total{n};
                total{n} = [];
                grid = grid + source .* factor;
                total{n} = grid;
            end
        end

        function grids = transform_(grids, dimension)
        % transform_: Returns the FFTs of the grids along the columns (dimension 1) or the rows (dimension 2).

            for n = 1:numel(grids)
                grid = grids{n};
                grids{n} = [];
                grid = fft(grid, [], dimension);
                grids{n} = grid;
            end
        end

        function grids = transformBack_(grids, dimension)
        % transformBack_: Returns the inverse FFTs of the grids along the columns (dimension 1) or the rows (2).

            for n = 1:numel(grids)
                grid = grids{n};
                grids{n} = [];
                grid = ifft(grid, [], dimension);
                grids{n} = grid;
            end
        end
    end
end
