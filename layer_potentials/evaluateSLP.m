function [u] = evaluateSLP(G, xx, yy, sigma)
%evaluateSLP Evaluate SLP at target points given a known sigma

u = zeros(length(xx));

    for j = 1:length(yy)
        for i = 1:length(xx)
            for k = 1:length(sigma)
                u(i,j) = u(i,j) + singleLayerKernel([xx(i,j), yy(i,j)], [G.x(k), G.y(k)]) .* sigma(k,1) .* G.h .* norm([G.px(k), G.py(k)]);
            end
        end
    end

end