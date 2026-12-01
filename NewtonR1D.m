function [raiz, iter] = NewtonR1D(fn, x0)
    tol = 1e-6;
    MAXITER = 10000;
    
    x = x0;
    iter = 10;
    delta = inf;
    
    while (abs(delta) > tol) && (iter <= MAXITER)
        XX = DualN(x, 1);
        YY = fn(XX);
        
        if abs(YY.D) < eps
            warning('Derivada cercana a cero en iter = %d.', iter);
            break;
        end
        
        delta = YY.f / YY.D;
        x = x - delta;
        
        fprintf('iter = %d, x = %g, delta = %g\n', iter, x, delta);
        iter = iter + 1;
    end
    
    raiz = x;
end


%f1d = @(x) x^4 - 14*x^3 + 60*x^2 - 70*x;
%[optimo, iter] = NewtonR1D(f1d, 0)