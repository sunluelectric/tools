%% run_lagrangian_example
% Demo problem:
%   minimize f(x) = (x1-1)^2 + (x2-2)^2
%   subject to h(x) = x1 + x2 - 1 = 0
%              g(x) = -x1 <= 0   (i.e., x1 >= 0)

clear; clc;

costFn = @(x) localCost(x);
eqFn = @(x) localEqConstraint(x);
ineqFn = @(x) localIneqConstraint(x);

optimizer = LagrangianOptimizer(costFn, eqFn, ineqFn);

options = struct();
options.maxIterations = 3000;
options.primalStepSize = 0.03;
options.dualStepSize = 0.06;
options.tolerance = 1e-6;
options.verbose = false;

x0 = [2; 2];
result = optimizer.solve(x0, options);

fprintf('Converged: %d\n', result.converged);
fprintf('Iterations: %d\n', result.iterations);
fprintf('x*: [%f, %f]^T\n', result.x(1), result.x(2));
fprintf('f(x*): %f\n', result.fval);

if result.converged
    fprintf('KKT-style stopping criteria met.\n');
else
    fprintf('Did not fully converge. Try tuning step sizes and maxIterations.\n');
end

% Expected rough solution: x = [0; 1], f = 2
assert(norm(result.x - [0; 1], 2) < 1e-2, 'Solution is outside expected tolerance.');
assert(result.fval < 2.05, 'Objective value is unexpectedly high.');

fprintf('Example assertions passed.\n');

