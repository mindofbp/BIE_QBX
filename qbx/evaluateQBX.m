function [u] = evaluateQBX(G, z, p, s, z0)
%evaluateQBX Evaluate the layer potential defined by geometry G
%   G  : parameterized boundary
%   z  : target(s)
%   p  : order of expansion
%   s  : resolved density layer
%   z0 : expansion center
[xdim, ydim] = size(z);
u = zeros(xdim, ydim);

d = z - z0;     % Distance between targets and expansion center

for m = 0:p
    am = 0;
    % Compute the expansion coefficient for the current term of
    % order m using a smooth quadrature rule. Here it is PTR
    for l = 1:length(s)
        nl = G.n(1,l) + 1i*G.n(2,l);
        num = G.w(l) * s(l) * nl;
        denom = (G.z(l) - z0)^(m+1);
        am = am + (num/denom);
    end

    am = am * -G.r.^m / (2.*pi);

    bm = (d).^m ./ G.r.^m;

    u = u + am.*bm;
end

u = real(u);

end
