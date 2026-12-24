classdef ConjugateGradient < rooftopMoM.solver.IterativeMethod
% ConjugateGradient: Conjugate gradient method for complex symmetric systems (COCG): the transpose replaces the
%   conjugate transpose in the inner products. It monitors the relative norm of the residual, norm(r) / norm(b).
%
%   NOTE: The iterations change the vectors in place, as the first write into new memory is slow. Every vector is a cell
%       of parts. An operator with the methods split and join chooses the parts, such as the arrays it computes on, and
%       its apply takes and returns them; so must the preconditioner. Otherwise a vector is its only part.

    properties (Access = protected)
        % Matrix, function handle or object with the method apply, empty for none.
        preconditioner_ = [];
    end

    methods
        function obj = ConjugateGradient(tolerance, maxIterationCount)
            obj@rooftopMoM.solver.IterativeMethod(tolerance, maxIterationCount);
        end
    end

    methods (Access = protected)
        function [solution, converged, residualNorms] = iterate_(obj, operator, rightHandSide, initialGuess)
        % iterate_: Runs the COCG iteration, see rooftopMoM.solver.IterativeMethod.

            logger = rooftopMoM.logging.Logger.instance();
            isTrace = logger.isEnabled(rooftopMoM.logging.LogLevel.TRACE);
            [apply, precondition, split, join] = chooseParts_(operator, obj.preconditioner_);

            residual = split(rightHandSide);
            rightHandSideNorm = norm_(residual);

            if isempty(initialGuess)
                solution = split(zeros(size(rightHandSide), 'like', rightHandSide));
            else
                solution = split(initialGuess);
                residual = addScaled_(residual, -1, apply(solution));
            end

            residualNorms = zeros(obj.maxIterationCount_ + 1, 1);
            residualNorms(1) = norm_(residual) / rightHandSideNorm;
            converged = residualNorms(1) < obj.tolerance_;
            iteration = 0;

            while ~converged && iteration < obj.maxIterationCount_
                iteration = iteration + 1;
                preconditioned = precondition(residual);
                rhoNext = multiply_(residual, preconditioned);

                if iteration == 1
                    direction = preconditioned;
                else
                    direction = scaleAndAdd_(direction, rhoNext / rho, preconditioned);
                end

                % An operator can write its output into the memory of its last one only when that is not in use.
                clear preconditioned;

                rho = rhoNext;
                appliedDirection = apply(direction);
                alpha = rho / multiply_(direction, appliedDirection);
                solution = addScaled_(solution, alpha, direction);
                residual = addScaled_(residual, -alpha, appliedDirection);
                clear appliedDirection;

                residualNorms(iteration + 1) = norm_(residual) / rightHandSideNorm;
                converged = residualNorms(iteration + 1) < obj.tolerance_;

                if isTrace
                    logger.trace('Iteration %d: relative residual %.3e.', iteration, residualNorms(iteration + 1));
                end

                % A breakdown (direction.' * A * direction = 0) leaves Inf or NaN, so further iterations are wasted.
                if ~isfinite(residualNorms(iteration + 1))
                    break;
                end
            end

            residualNorms = residualNorms(1:(iteration + 1));
            solution = join(solution);
        end
    end
end

function [apply, precondition, split, join] = chooseParts_(operator, preconditioner)
    % Returns the operator and the preconditioner as functions of the parts of a vector, and the functions that split a
    % vector into its parts and join them.
    apply = rooftopMoM.solver.utils.convertToHandle(operator);
    precondition = @(residual) residual;

    if ~isempty(preconditioner)
        precondition = rooftopMoM.solver.utils.convertToHandle(preconditioner);
    end

    if hasParts_(operator) && (isempty(preconditioner) || hasParts_(preconditioner))
        split = @(vector) operator.split(vector);
        join = @(parts) operator.join(parts);
    else
        apply = @(parts) {apply(parts{1})};
        precondition = @(parts) {precondition(parts{1})};
        split = @(vector) {vector};
        join = @(parts) parts{1};
    end
end

function result = hasParts_(operator)
    result = isobject(operator) && ismethod(operator, 'split') && ismethod(operator, 'join');
end

function x = addScaled_(x, factor, y)
    % Returns x + factor * y. MATLAB overwrites a part in place only if the cell does not refer to it as well.
    for n = 1:numel(x)
        part = x{n};
        x{n} = [];
        part = part + factor * y{n};
        x{n} = part;
    end
end

function x = scaleAndAdd_(x, factor, y)
    % Returns factor * x + y in the same way.
    for n = 1:numel(x)
        part = x{n};
        x{n} = [];
        part = factor * part + y{n};
        x{n} = part;
    end
end

function product = multiply_(x, y)
    product = 0;

    for n = 1:numel(x)
        product = product + x{n}(:).' * y{n}(:);
    end
end

function result = norm_(x)
    result = norm(cellfun(@(part) norm(part(:)), x));
end
