function [h, jac] = localEqConstraint(x)
    h = x(1) + x(2) - 1;
    jac = [1 1];
end