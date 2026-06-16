function [D] = discreteDLP(G)
%discreteDLP Discretize the double layer potential using Nystrom
% discretization
%
% On the diagonal, the 2D Laplace kernel has a removable singularity and we have an
% exact expression for its value
%
% Parameters:
% G     : boundary curve object
    D = zeros(G.N);

    for i = 1:G.N
        for j = 1:G.N
            if i == j
                D(i,j) = -1 *((G.py(i)*G.ppx(i) - G.px(i)*G.ppy(i))/(4*pi*norm([G.px(i), G.py(i)]).^3) .* G.w(i));
            else
                D(i,j) = doubleLayerKernel(G.z(i), G.z(j), G.n(1,j) + 1i*G.n(2,j)) .* G.w(j);
            end
        end
    end

    D = real(D);
end
