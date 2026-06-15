function [g, jac] = localIneqConstraint(x)
    g = -x(1);
    jac = [-1 0];
end