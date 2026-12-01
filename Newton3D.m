function [H, G, F] = hessiana(fn, x)
dim = length(x);
H = zeros(dim, dim);
G = zeros(dim, 1);
F = 0;

% 1. Diagonal del Hessiano, gradiente y valor de la función
for i = 1:dim
    XX = cell(dim, 1);
    for k = 1:dim
        if k == i
            XX{k} = DualE(x(k), 1, 0);
        else
            XX{k} = DualE(x(k), 0, 0);
        end
    end
    YY = fn(XX);
    if i == 1
        F = YY.f;
    end
    G(i) = YY.D;
    H(i, i) = YY.DD;
end

% 2. Elementos fuera de la diagonal (simetría de Schwarz)
for i = 1:dim-1
    for j = i+1:dim
        XX = cell(dim, 1);
        for k = 1:dim
            if k == i || k == j
                XX{k} = DualE(x(k), 1, 0);
            else
                XX{k} = DualE(x(k), 0, 0);
            end
        end
        YY = fn(XX);
        H(i, j) = 0.5 * (YY.DD - H(i, i) - H(j, j));
        H(j, i) = H(i, j);
    end
end
end

fn = @(X) (X{1} - 4)^4 + (X{2} - 3)^2 + 4*(X{3} + 5)^4;
[min_n3d, traj_n3d] = Newton3D(fn, [3 2 -1])
% ... código de hessiana y otras funciones ...
