function [minimo, trayectoria] = BFGS(fn, x0)           % Define la función BFGS: recibe fn y x0; devuelve mínimo y trayectoria
    iterMax = 10000;                                    % Límite máximo de iteraciones permitidas
    tol = 1e-6;                                         % Tolerancia de paro para la norma del gradiente ||g||
    c1 = 1e-4;                                          % Constante de Armijo para la búsqueda de línea
    rho = 0.5;                                          % Factor de reducción de alfa en backtracking
    
    dim = length(x0);                                   % Obtiene la dimensión n del problema
    x = x0(:);                                          % Fuerza x como vector columna [n x 1] para facilitar productos matriciales
    H = eye(dim);                                       % Inicializa H_0 = I (aproximación inicial de la inversa del Hessiano)
    
    [G, F] = gradiente(fn, x');                         % Evalúa gradiente G y valor F = f(x) pasando x' como fila a gradiente.m
    G = G(:);                                           % Convierte G a vector columna [n x 1]
    trayectoria = [x', F];                              % Guarda el punto inicial (en fila) y f(x0) en el historial
    
    iter = 1;                                           % Inicializa el contador de iteraciones
    while (norm(G) > tol) && (iter <= iterMax)          % Repite mientras ||G|| > tol y no se alcance iterMax
        
        % --- Paso 1: Dirección cuasi-Newton d = -H_k * g_k ---
        d = -H * G;                                     % Multiplica la inversa aproximada H por -G (en iter 1 equivale a SDM)
        
        if G' * d >= 0                                  % Comprueba si d dejó de ser dirección de descenso por error numérico
            H = eye(dim);                               % Si ocurrió, reinicia H a la matriz identidad
            d = -G;                                     % Y toma la dirección de máximo descenso -G
        end                                             % Cierra el resguardo de dirección de descenso
        
        % --- Paso 2: Búsqueda de línea por Backtracking / Armijo ---
        alfa = 1.0;                                     % Arranca en alfa = 1 (paso natural de métodos cuasi-Newton)
        while alfa > 1e-12                              % Evita que alfa se reduzca indefinidamente
            x_nuevo = x + alfa * d;                     % Calcula el punto candidato x + alfa*d (vector columna)
            XX = num2cell(x_nuevo);                     % Convierte a arreglo de celdas para que fn(XX) lea X{1}, X{2}, X{3}
            if fn(XX) <= F + c1 * alfa * (G' * d)       % Evalúa la condición de Armijo
                break;                                  % Si hay descenso suficiente, acepta alfa y termina backtracking
            end                                         % Cierra el if de Armijo
            alfa = rho * alfa;                          % Reduce alfa a la mitad si no cumplió Armijo
        end                                             % Cierra el while de backtracking
        
        % --- Paso 3: Nuevo punto y nuevo gradiente ---
        x_nuevo = x + alfa * d;                         % Fija el nuevo punto x^(k+1) con el alfa aceptado
        [G_nuevo, F_nuevo] = gradiente(fn, x_nuevo');   % Calcula el nuevo gradiente g^(k+1) y valor f(x^(k+1))
        G_nuevo = G_nuevo(:);                           % Asegura que G_nuevo sea vector columna [n x 1]
        
        % --- Paso 4: Vectores de incremento para la ecuación de la secante ---
        dx = x_nuevo - x;                               % Calcula el cambio en la posición: Delta x = x^(k+1) - x^(k)
        dg = G_nuevo - G;                               % Calcula el cambio en el gradiente: Delta g = g^(k+1) - g^(k)
        
        % --- Paso 5: Actualización BFGS de H_k (Chong & Zak, Sec. 11.4) ---
        denom = dg' * dx;                               % Calcula el escalar (Delta g)^T * (Delta x), denominador de la fórmula
        if denom > 1e-12                                % Solo actualiza si se cumple la condición de curvatura dg'*dx > 0
            Hdg = H * dg;                               % Precalcula el vector H_k * Delta g para no repetir el producto
            termino1 = (1 + (dg' * Hdg) / denom) * ((dx * dx') / denom); % Primer término de rango 1 (escalado por curvatura)
            termino2 = (Hdg * dx' + dx * Hdg') / denom; % Segundo término simétrico que corrige la acción de H sobre dg
            H = H + termino1 - termino2;                % Obtiene H_(k+1), garantizada simétrica y definida positiva
        end                                             % Cierra el condicional de curvatura
        
        % --- Paso 6: Avanzar estado a la siguiente iteración ---
        x = x_nuevo;                                    % Actualiza el punto actual x <- x^(k+1)
        G = G_nuevo;                                    % Actualiza el gradiente actual G <- g^(k+1)
        F = F_nuevo;                                    % Actualiza el valor de la función F <- f(x^(k+1))
        
        fprintf('iter = %5d, alfa = %g, ||G|| = %e, X = [ ', iter, alfa, norm(G)); % Imprime métricas de la iteración
        fprintf('%g ', x');                             % Imprime las coordenadas de x como fila
        fprintf(']\n');                                 % Cierra corchete y salta de línea
        
        iter = iter + 1;                                % Incrementa contador de iteraciones
        trayectoria(iter, :) = [x', F];                 % Agrega el nuevo estado [x1, x2, x3, f(x)] a la matriz de trayectoria
    end                                                 % Cierra el ciclo principal de BFGS
    
    minimo = x';                                        % Devuelve el mínimo como vector fila para mantener consistencia con x0
end                                                     % Fin de la función BFGS