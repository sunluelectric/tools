function [f, grad, hess] = localCost(x)
    x1 = x(1);
    x2 = x(2);
    
    f = (x1 - 1)^2 + (x2 - 2)^2;
    grad = [2*(x1 - 1); 2*(x2 - 2)];
    hess = [2 0; 0 2];
end