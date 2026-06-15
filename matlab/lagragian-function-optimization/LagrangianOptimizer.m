classdef LagrangianOptimizer < handle
%% LagrangianOptimizer is an optimization engine that uses Lagrangian and Karush–Kuhn–Tucker conditions.
% reference: sunluelectric@github a-notebook-series
properties
    handleCostFunction
    handleEqualityConstraint = []
    handleInequalityConstraint = []
    finiteDifferenceStep = 1e-6
    tolerance = 1e-6
    maxIterations = 1000
    primalStepSize = 1e-2
    dualStepSize = 5e-2
    verbose = true
end
methods
    function obj = LagrangianOptimizer(handleCostFunction, handleEqualityConstraint, handleInequalityConstraint)
        if nargin < 1 || isempty(handleCostFunction)
            error('LagrangianOptimizer:InvalidInput', 'A cost function handle is required.');
        end
        if nargin < 2
            handleEqualityConstraint = [];
        end
        if nargin < 3
            handleInequalityConstraint = [];
        end
        obj.handleCostFunction = handleCostFunction;
        obj.handleEqualityConstraint = handleEqualityConstraint;
        obj.handleInequalityConstraint = handleInequalityConstraint;
    end

    function result = solve(obj, x0, options)
        if nargin < 3
            options = struct();
        end
        obj.applyOptions(options);
        
        x = x0(:);
        [cEq, ~] = obj.evaluateEqualityConstraint(x);
        [cIneq, ~] = obj.evaluateInequalityConstraint(x);

        lambda = zeros(numel(cEq), 1);
        mu = zeros(numel(cIneq), 1);

        history = repmat(struct( ...
            'iteration', 0, ...
            'x', [], ...
            'f', [], ...
            'stationarityNorm', [], ...
            'primalFeasibilityNorm', [], ...
            'complementarityNorm', [], ...
            'isFeasible', []), ...
            obj.maxIterations, 1);

        converged = false;
        kkt = struct();

        for k = 1:obj.maxIterations
            [fValue, gradF, hessF] = obj.evaluateCostFunction(x);
            [cEq, jacEq] = obj.evaluateEqualityConstraint(x);
            [cIneq, jacIneq] = obj.evaluateInequalityConstraint(x);

            stationarity = gradF + jacEq.' * lambda + jacIneq.' * mu;
            primalFeasibility = [cEq; max(cIneq, 0)];
            complementarity = mu .* cIneq;

            stationarityNorm = norm(stationarity, 2);
            primalFeasibilityNorm = norm(primalFeasibility, 2);
            complementarityNorm = norm(complementarity, 2);
            isDualFeasible = all(mu >= -obj.tolerance);
            isPrimalFeasible = all(cIneq <= obj.tolerance);

            history(k).iteration = k;
            history(k).x = x;
            history(k).f = fValue;
            history(k).stationarityNorm = stationarityNorm;
            history(k).primalFeasibilityNorm = primalFeasibilityNorm;
            history(k).complementarityNorm = complementarityNorm;
            history(k).isFeasible = isDualFeasible && isPrimalFeasible;

            if obj.verbose && (k == 1 || mod(k, 25) == 0)
                fprintf('[Iter %4d] f=% .6e | ||dL/dx||=% .3e | ||viol||=% .3e | ||mu.*g||=% .3e\n', ...
                    k, fValue, stationarityNorm, primalFeasibilityNorm, complementarityNorm);
            end

            if stationarityNorm <= obj.tolerance && ...
               primalFeasibilityNorm <= obj.tolerance && ...
               complementarityNorm <= obj.tolerance && ...
               isDualFeasible && isPrimalFeasible
                converged = true;
                kkt.stationarity = stationarity;
                kkt.primalFeasibility = primalFeasibility;
                kkt.complementarity = complementarity;
                kkt.hessianLagrangianApprox = hessF;
                break;
            end

            x = x - obj.primalStepSize * stationarity;
            lambda = lambda + obj.dualStepSize * cEq;
            mu = max(0, mu + obj.dualStepSize * cIneq);
        end

        iterations = k;
        history = history(1:iterations);

        [fValueFinal, ~, ~] = obj.evaluateCostFunction(x);
        [cEqFinal, ~] = obj.evaluateEqualityConstraint(x);
        [cIneqFinal, ~] = obj.evaluateInequalityConstraint(x);

        result = struct();
        result.x = x;
        result.fval = fValueFinal;
        result.lambda = lambda;
        result.mu = mu;
        result.iterations = iterations;
        result.converged = converged;
        result.history = history;
        result.kkt = kkt;
        result.finalEqualityConstraint = cEqFinal;
        result.finalInequalityConstraint = cIneqFinal;
        result.finalConstraintViolation = [cEqFinal; max(cIneqFinal, 0)];
    end

    function [LValue, gradL] = lagrangianAt(obj, x, lambda, mu)
        [fValue, gradF, ~] = obj.evaluateCostFunction(x);
        [cEq, jacEq] = obj.evaluateEqualityConstraint(x);
        [cIneq, jacIneq] = obj.evaluateInequalityConstraint(x);

        LValue = fValue + lambda.' * cEq + mu.' * cIneq;
        gradL = gradF + jacEq.' * lambda + jacIneq.' * mu;
    end

    function applyOptions(obj, options)
        if isfield(options, 'finiteDifferenceStep')
            obj.finiteDifferenceStep = options.finiteDifferenceStep;
        end
        if isfield(options, 'tolerance')
            obj.tolerance = options.tolerance;
        end
        if isfield(options, 'maxIterations')
            obj.maxIterations = options.maxIterations;
        end
        if isfield(options, 'primalStepSize')
            obj.primalStepSize = options.primalStepSize;
        end
        if isfield(options, 'dualStepSize')
            obj.dualStepSize = options.dualStepSize;
        end
        if isfield(options, 'verbose')
            obj.verbose = options.verbose;
        end
    end

    function [fValue, gradF, hessF] = evaluateCostFunction(obj, x)
        outCount = nargout(obj.handleCostFunction);

        if outCount >= 3
            [fValue, gradF, hessF] = obj.handleCostFunction(x);
            gradF = gradF(:);
            if isempty(hessF)
                hessF = eye(numel(x));
            end
        elseif outCount == 2
            [fValue, gradF] = obj.handleCostFunction(x);
            gradF = gradF(:);
            hessF = eye(numel(x));
        else
            fValue = obj.handleCostFunction(x);
            gradF = obj.approximateGradient(@(z) obj.handleCostFunction(z), x);
            hessF = eye(numel(x));
        end
    end

    function [cEq, jacEq] = evaluateEqualityConstraint(obj, x)
        if isempty(obj.handleEqualityConstraint)
            cEq = zeros(0, 1);
            jacEq = zeros(0, numel(x));
            return;
        end
        outCount = nargout(obj.handleEqualityConstraint);
        if outCount >= 2
            [cEq, jacEq] = obj.handleEqualityConstraint(x);
            cEq = cEq(:);
        else
            cEq = obj.handleEqualityConstraint(x);
            cEq = cEq(:);
            jacEq = obj.approximateJacobian(@(z) obj.handleEqualityConstraint(z), x);
        end
    end
    function [cIneq, jacIneq] = evaluateInequalityConstraint(obj, x)
        if isempty(obj.handleInequalityConstraint)
            cIneq = zeros(0, 1);
            jacIneq = zeros(0, numel(x));
            return;
        end
        outCount = nargout(obj.handleInequalityConstraint);
        if outCount >= 2
            [cIneq, jacIneq] = obj.handleInequalityConstraint(x);
            cIneq = cIneq(:);
        else
            cIneq = obj.handleInequalityConstraint(x);
            cIneq = cIneq(:);
            jacIneq = obj.approximateJacobian(@(z) obj.handleInequalityConstraint(z), x);
        end
    end

    function grad = approximateGradient(obj, handleScalarFunction, x)
        n = numel(x);
        grad = zeros(n, 1);
        h = obj.finiteDifferenceStep;

        for i = 1:n
            step = zeros(n, 1);
            step(i) = h;
            fPlus = handleScalarFunction(x + step);
            fMinus = handleScalarFunction(x - step);
            grad(i) = (fPlus - fMinus) / (2 * h);
        end
    end

    function J = approximateJacobian(obj, handleVectorFunction, x)
        n = numel(x);
        base = handleVectorFunction(x);
        base = base(:);
        m = numel(base);
        J = zeros(m, n);
        h = obj.finiteDifferenceStep;

        for i = 1:n
            step = zeros(n, 1);
            step(i) = h;
            cPlus = handleVectorFunction(x + step);
            cMinus = handleVectorFunction(x - step);
            J(:, i) = (cPlus(:) - cMinus(:)) / (2 * h);
        end
    end

end
end