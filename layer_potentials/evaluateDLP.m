function [u] = evaluateDLP(G, zz, sigma)
%evaluateDLP Evaluate DLP at provided points given a known density layer
%
% Uses quadrature scheme defined on curve G to evaluate the layer potential
%
% Parameters:
% G     : boundary curve object
% zz    : target points (complex valued)
% sigma : resolved density layer vector
% ---------------------------------------------------------------------------------------
    [xdim, ydim] = size(zz);
    u = zeros(xdim, ydim);

    n = G.n(1,:) + 1i.*G.n(2,:);

    for k = 1:numel(sigma)
        d = zz - G.z(k);
        num = n(k) .* sigma(k,1) * G.w(k);
        denom = 2*pi .* d;
        u = u + num./denom;
    end

    % The value of the density layer is the real part of the result. See "Adaptive
    % Quadrature by Expansion" (https://epubs.siam.org/doi/abs/10.1137/17M1121615)
    u = real(u);
end
