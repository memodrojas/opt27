% fn = @fn8_1
% x0 = [ 4 2 -1 ]

function [minimo, trayectoria] = BFGS_exacto(fn, x0)
    iterMax = 10000;
    tolP = 1e-6;                % Tolerancia para ||G||
    tolS = tolP / 10;           % Tolerancia para la búsqueda de línea 1D

    dim = length(x0);
    x = x0(:);                  % Vector columna [n x 1]
    H = eye(dim);               % Aproximación inicial de la inversa del Hessiano (H_0 = I)

    [G, F] = gradiente(fn, x'); % Evalúa gradiente y función
    G = G(:);
    trayectoria = [x', F];
    iterP = 1;

    while (norm(G) > tolP) && (iterP <= iterMax)

        % 1. Dirección cuasi-Newton
        d = -H * G;
        if G' * d >= 0          % Resguardo: si deja de ser de descenso, reinicia H
            H = eye(dim);
            d = -G;
        end

        % 2. Búsqueda de línea exacta: Newton 1D sobre phi(alfa) = f(x + alfa*d)
        alfa = 0;
        iterS = 1;
        delta = 1;
        while (abs(delta) > tolS) && (iterS <= iterMax)
            AA = DualE(alfa, 1, 0);
            XX = cell(dim, 1);
            for i = 1:dim
                XX{i} = x(i) + AA * d(i);
            end
            YY = fn(XX);

            if abs(YY.DD) < eps
                break;
            end
            delta = YY.D / YY.DD;
            alfa = alfa - delta;
            iterS = iterS + 1;
        end

        % 3. Nuevo punto y nuevo gradiente
        x_nuevo = x + alfa * d;
        [G_nuevo, F_nuevo] = gradiente(fn, x_nuevo');
        G_nuevo = G_nuevo(:);

        % 4. Incrementos para la ecuación de la secante
        dx = x_nuevo - x;
        dg = G_nuevo - G;

        % 5. Actualización BFGS
        denom = dg' * dx;
        if denom > 1e-12        % Condición de curvatura para mantener H definida positiva
            Hdg = H * dg;
            H = H + (1 + (dg' * Hdg) / denom) * ((dx * dx') / denom) ...
                  - (Hdg * dx' + dx * Hdg') / denom;
        end

        % 6. Avanzar iteración
        x = x_nuevo;
        G = G_nuevo;
        F = F_nuevo;

        fprintf('iterP = %5d, iterS = %5d, X = [ ', iterP, iterS);
        fprintf('%g ', x');
        fprintf(']\n');

        iterP = iterP + 1;
        trayectoria(iterP, :) = [x', F];
    end

    minimo = x';                % Devuelve vector fila
end