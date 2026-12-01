% fn = @fn8_1
% x0 = [ 4 2 -1 ]

function [minimo, trayectoria] = BFGS(fn, x0)
    iterMax = 10000;
    tol = 1e-6;
    c1 = 1e-4;
    rho = 0.5;
    
    dim = length(x0);
    x = x0(:);           % Vector columna interno
    H = eye(dim);        % H_0 = I (simétrica definida positiva)
    
    [G, F] = gradiente(fn, x');
    G = G(:);
    trayectoria = [x', F];
    
    iter = 1;
    while (norm(G) > tol) && (iter <= iterMax)
        % 1. Dirección cuasi-Newton
        d = -H * G;
        
        % Resguardo: si d deja de ser de descenso, reiniciar H = I
        if G' * d >= 0
            H = eye(dim);
            d = -G;
        end
        
        % 2. Backtracking (Armijo) empezando en alfa = 1
        alfa = 1.0;
        while alfa > 1e-12
            x_nuevo = x + alfa * d;
            XX = num2cell(x_nuevo);
            if fn(XX) <= F + c1 * alfa * (G' * d)
                break;
            end
            alfa = rho * alfa;
        end
        
        % 3. Actualizar punto y evaluar nuevo gradiente
        x_nuevo = x + alfa * d;
        [G_nuevo, F_nuevo] = gradiente(fn, x_nuevo');
        G_nuevo = G_nuevo(:);
        
        % 4. Incrementos dx y dg
        dx = x_nuevo - x;
        dg = G_nuevo - G;
        
        % 5. Actualización BFGS (Chong & Zak, Sec. 11.4)
        denom = dg' * dx;
        if denom > 1e-12
            Hdg = H * dg;
            termino1 = (1 + (dg' * Hdg) / denom) * ((dx * dx') / denom);
            termino2 = (Hdg * dx' + dx * Hdg') / denom;
            H = H + termino1 - termino2;
        end
        
        x = x_nuevo;
        G = G_nuevo;
        F = F_nuevo;
        
        fprintf('iter = %5d, alfa = %g, ||G|| = %e, X = [ ', iter, alfa, norm(G));
        fprintf('%g ', x');
        fprintf(']\n');
        
        iter = iter + 1;
        trayectoria(iter, :) = [x', F];
    end
    
    minimo = x';
end