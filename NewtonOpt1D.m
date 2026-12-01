function [optimo, iter] = NewtonOpt1D(fn, x0)
    tol = 1e-6;
    MAXITER = 10000;
    
    x = x0;
    iter = 1;
    delta = inf;
    
    while (abs(delta) > tol) && (iter <= MAXITER)
        XX = DualE(x, 1, 0);
        YY = fn(XX);
        
        if abs(YY.DD) < eps
            warning('Segunda derivada cercana a cero en iter = %d.', iter);
            break;
        end
        
        delta = YY.D / YY.DD;
        x = x - delta;
        
        fprintf('iter = %d, x = %g, delta = %g\n', iter, x, delta);
        iter = iter + 1;
    end
    
    optimo = x;
end

%f1d = @(x) x^4 - 14*x^3 + 60*x^2 - 70*x;
%[optimo, iter] = NewtonOpt1D(f1d, 0)