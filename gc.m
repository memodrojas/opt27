function [x, iter] = CG(Q, b, x0)
    tol = 1e-6;
    n = length(b);
    
    x = x0(:);
    b = b(:);
    g = Q * x - b; % Calcula el gradiente inicial g^(0) = grad f(x^(0)) = Q*x^(0) - b
    d = -g;
    iter = 0;
    
    while (norm(g) > tol) && (iter < n)
        Qd = Q * d;
        alfa = -(g' * d) / (d' * Qd);
        
        x = x + alfa * d;  % Da el paso óptimo a lo largo de d^(k): x^(k+1) = x^(k) + alfa_k * d^(k)
        g = Q * x - b;              % Recalcula el nuevo gradiente exacto g^(k+1) = Q*x^(k+1) - b
        
        if norm(g) <= tol
            iter = iter + 1;
            break;
        end
        
        beta = (g' * Qd) / (d' * Qd);
        d = -g + beta * d;
        iter = iter + 1;
    end
    
    x = x'; % Devuelve vector fila
end