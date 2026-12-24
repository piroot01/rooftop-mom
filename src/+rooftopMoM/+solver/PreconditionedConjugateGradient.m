classdef PreconditionedConjugateGradient < rooftopMoM.solver.ConjugateGradient
% PreconditionedConjugateGradient: Conjugate gradient method for complex symmetric systems (COCG) with a preconditioner,
%   an approximate inverse of A applied to the residual in every iteration.

    methods
        function obj = PreconditionedConjugateGradient(preconditioner, tolerance, maxIterationCount)
            obj@rooftopMoM.solver.ConjugateGradient(tolerance, maxIterationCount);
            obj.preconditioner_ = preconditioner;
        end
    end
end
