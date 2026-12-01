function [minimo, trayectoria] = SDM(fn, x0)
iterPmax = 10000;
iterSmax = 10000;
tolP = 1e-6;
tolS = tolP / 10;

dim = length(x0);
x = x0(:)'; % Vector fila
iterP = 1;
[G, F] = gradiente(fn, x);
trayectoria = [x, F];

while (norm(G) > tolP) && (iterP <= iterPmax)
    % Búsqueda de línea exacta: Newton 1D sobre phi(alfa) = f(x - alfa*G)
    alfa = 0;
    iterS = 1;
    delta = inf;
    while (abs(delta) > tolS) && (iterS <= iterSmax)
        AA = DualE(alfa, 1, 0);
        XX = cell(dim, 1);
        for i = 1:dim
            XX{i} = x(i) - AA * G(i);
        end
        YY = fn(XX);

        if abs(YY.DD) < eps
            break;
        end
        delta = YY.D / YY.DD;
        alfa = alfa - delta;
        iterS = iterS + 1;
    end

    % Actualización con el alfa final
    for i = 1:dim
        x(i) = x(i) - alfa * G(i);
    end

    fprintf('iterP = %5d, iterS = %5d, X = [ ', iterP, iterS);
    fprintf('%g ', x);
    fprintf(']\n');

    iterP = iterP + 1;
    [G, F] = gradiente(fn, x);
    trayectoria(iterP, :) = [x, F];
end

minimo = x;
end