function [S] = discreteSLP(G)
%discreteSLP Nystrom discretization of SLP for Laplace equation
    % Init discretized Single Layer Operator matrix
    S = zeros(G.N);
    
    % -------------------------------------------
    % Constants from Hao et al
    nu = [1.825748064736159, -1.325748064736159];
    % -------------------------------------------
    
    m = 2;
    for i = 1:G.N
        for j = 1:G.N
            l = min(mod(abs(i-j), G.N), mod(i-j, G.N));
            if i == j
                S(i,j) = 0;
            elseif l <= m
                S(i,j) = (1+nu(l)) * G.h * singleLayerKernel([G.x(i), G.y(i)], [G.x(j), G.y(j)]) .* norm([G.px(j), G.py(j)]);
            else
                S(i,j) = singleLayerKernel([G.x(i), G.y(i)], [G.x(j), G.y(j)]) .* G.h .* norm([G.px(j), G.py(j)]);
            end
        end
    end

end