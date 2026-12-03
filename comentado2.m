function [minimo, trayectoria] = Newton3D_LM(fn, x0)    % Define la función: recibe handle fn y punto inicial x0; devuelve mínimo e historial
    iterMax = 1000;                                     % Límite máximo de iteraciones para evitar bucles infinitos
    tol = 1e-6;                                         % Tolerancia de paro para la norma del gradiente ||g||
    c1 = 1e-4;                                          % Constante de Armijo (exige una fracción mínima de descenso)
    rho = 0.5;                                          % Factor de reducción del paso alfa en backtracking (se parte a la mitad)
    
    dim = length(x0);                                   % Obtiene la dimensión n del problema (en 3D, dim = 3)
    x = x0(:)';                                         % Asegura que x sea vector fila [1 x n] para compatibilidad con hessiano.m
    iter = 1;                                           % Inicializa el contador de iteraciones en 1
    
    [H, G, F] = hessiano(fn, x);                        % Calcula Hessiano H (n x n), gradiente G y valor F = f(x) con DualE/DualH
    G = G(:);                                           % Convierte G a vector columna [n x 1] para resolver sistemas lineales con '\'
    trayectoria = [x, F];                               % Guarda el punto inicial y su valor f(x0) en la primera fila del historial
    
    while (norm(G) > tol) && (iter <= iterMax)          % Repite mientras el gradiente no sea ~0 y no se supere iterMax
        
        % --- Paso 1: Verificar positividad del Hessiano (Chong & Zak, Sec. 9.3) ---
        mu = 0;                                         % Inicia con mu = 0 (esto corresponde al método de Newton puro)
        [~, flag] = chol(H);                            % Intenta factorización de Cholesky; flag == 0 si y solo si H es definida positiva
        if flag ~= 0                                    % Si H NO es definida positiva (singular o con curvatura negativa/silla):
            mu = 1e-3;                                  % Arranca con una regularización pequeña mu > 0
            while true                                  % Busca el menor mu tal que (H + mu*I) sea definida positiva
                [~, flag] = chol(H + mu * eye(dim));    % Prueba Cholesky sobre la matriz regularizada H + mu*I
                if flag == 0                            % Si flag == 0, ya es definida positiva y garantiza dirección de descenso
                    break;                              % Sale del ciclo de búsqueda de mu
                end                                     % Cierra el condicional interno
                mu = 10 * mu;                           % Si aún falla, aumenta mu en un orden de magnitud (x10)
            end                                         % Cierra el while de regularización
        end                                             % Cierra el if de verificación de Cholesky
        
        % --- Paso 2: Dirección de búsqueda (H + mu*I)*d = -G ---
        d = -(H + mu * eye(dim)) \ G;                   % Resuelve el sistema lineal sin invertir la matriz explícitamente (vector columna)
        
        % --- Paso 3: Búsqueda de línea por Backtracking / Armijo ---
        alfa = 1.0;                                     % Empieza siempre en alfa = 1 (paso completo de Newton)
        while alfa > 1e-12                              % Evita que alfa colapse numéricamente a cero
            x_nuevo = x + alfa * d';                    % Calcula el punto candidato (transpone d a fila para sumar con x)
            XX = num2cell(x_nuevo(:));                  % Convierte el candidato en arreglo de celdas {x1; x2; x3} para evaluar fn(XX)
            if fn(XX) <= F + c1 * alfa * (G' * d)       % Verifica la condición de descenso suficiente de Armijo
                break;                                  % Si cumple Armijo, acepta este alfa y sale del backtracking
            end                                         % Cierra el if de Armijo
            alfa = rho * alfa;                          % Si no cumple, reduce el tamaño de paso multiplicando por rho = 0.5
        end                                             % Cierra el while de backtracking
        
        % --- Paso 4: Actualización del punto y reevaluación ---
        x = x + alfa * d';                              % Actualiza x con el paso aceptado
        
        fprintf('iter = %5d, mu = %g, alfa = %g, X = [ ', iter, mu, alfa); % Imprime progreso de la iteración actual
        fprintf('%g ', x);                              % Imprime las coordenadas del nuevo vector x
        fprintf(']\n');                                 % Cierra el corchete y hace salto de línea
        
        iter = iter + 1;                                % Incrementa el contador de iteraciones
        [H, G, F] = hessiano(fn, x);                    % Recalcula Hessiano, gradiente y valor de la función en el nuevo punto x
        G = G(:);                                       % Vuelve a asegurar que G sea vector columna [n x 1]
        trayectoria(iter, :) = [x, F];                  % Añade el nuevo punto y su valor f(x) al historial de convergencia
    end                                                 % Cierra el ciclo principal de Newton
    
    minimo = x;                                         % Asigna el último punto x como la solución mínima encontrada
end                                                     % Fin de la función Newton3D_LM