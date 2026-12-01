%% Mandelbrot con técnica de granja en paralelo
%27-oct-2026

clear; clc; close all;

%% Parámetros de la imagen y del plano complejo
xmin = -2.0;   xmax =  0.5;   % parte real
ymin = -1.25;  ymax =  1.25;  % parte imaginativa

nx = 1000;   % resolución horizontal (píxeles)
ny = 1000;   % resolución vertical   (píxeles)

maxIter = 15;   % número máximo de iteraciones
escapeRadius = 2; % radio de escape (|z| > 2 => no pertenece)

%% Crear grilla del plano complejo
x = linspace(xmin, xmax, nx);
y = linspace(ymin, ymax, ny);
[X, Y] = meshgrid(x, y);
C = X + 1i*Y;

% Matriz que guarda el número de iteraciones de escape de cada punto
iteraciones = zeros(ny, nx, 'uint16');

%% Iniciar la granja de workers (parpool)
try
    % Abre un pool con tantos workers como núcleos disponibles
    parpool('local');   % o parpool('Processes', n) para fijar n
catch
    % Si ya hay un pool abierto no hace nada
end

%% Cálculo en paralelo (técnica granja: parfor sobre filas)
fprintf('Calculando Mandelbrot en paralelo (%d x %d, maxIter = %d)...\n', ...
    nx, ny, maxIter);

tic;

parfor j = 1:ny          % cada worker procesa filas independientes
    for i = 1:nx
        c = C(j, i);
        z = 0;
        k = 0;
        while k < maxIter && abs(z) <= escapeRadius
            z = z^2 + c;
            k = k + 1;
        end
        iteraciones(j, i) = k;
    end
end

t = toc;
fprintf('Tiempo de cálculo: %.2f s\n', t);

%% Cerrar el pool (opcional; descomentar si se quiere liberar workers)
% delete(gcp('nocreate'));

%% Visualizar la imagen
figure('Name', 'Conjunto de Mandelbrot - Técnica Granja (parfor)', ...
       'Color', 'w');
imagesc(x, y, iteraciones);
axis xy;                     % eje Y hacia arriba como el plano complejo
axis tight;
colormap([parula(256); 0 0 0]); % los puntos que no escapan (maxIter) en negro
colorbar;
ylabel('Parte imaginativa');
xlabel('Parte real');
title(sprintf('Conjunto de Mandelbrot - res. %dx%d, maxIter = %d (paralelo)', ...
              nx, ny, maxIter));

%% Opcional: guardar la imagen
% imwrite(iteraciones, 'mandelbrot_granja.png');

fprintf('Listo. Imagen generada.\n');
