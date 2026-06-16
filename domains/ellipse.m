function [G] = ellipse(a, b, mu, nu, N)
%ellipse Struct of ellipse on interval [0,2pi]
%
% Parameters:
% a     : x-axis width
% b     : y-axis width
% mu    : amplification factor for boundary variations
% nu    : period of boundary variations
% N     : number of quadrature points
% ---------------------------------------------------------------------------------------
%
% Object properties
% G.N   : number of quadrature nodes
% G.h   : step size
% G.x   : x-coordinates of boundary (real valued)
% G.y   : y-coordinates of boundary (real valued)
% G.px  : first derivative values in x-direction
% G.py  : first derivative values in y-direction
% G.ppx : second derivative values in x-direction
% G.ppy : second derivative values in y-direction
% G.z   : complex valued coordinates of boundary
% G.n   : normal vector at each boundary coordinate
% G.w   : quadrature weight for each boundary node
% ---------------------------------------------------------------------------------------
    t = linspace(0, 2.*pi, N+1);
    t = t(1:end-1);

    G.N = N;

    G.h = (2*pi)/N;

    G.x = (a + mu.*sin(nu*t)).*cos(t);
    G.y = (b + mu.*sin(nu*t)).*sin(t);

    G.z = G.x + 1i.*G.y;

    G.px = nu*mu.*cos(nu*t).*cos(t) - (a + mu.*sin(nu*t)).*sin(t);
    G.py = nu*mu.*cos(nu*t).*sin(t) + (b + mu.*sin(nu*t)).*cos(t);

    G.ppx = -nu.^2*mu*sin(nu*t).*cos(t) - nu*mu*cos(nu*t).*sin(t) ...
        - nu*mu*cos(nu*t).*sin(t) - (a+mu*sin(nu*t)).*cos(t);
    G.ppy = -nu.^2*mu*sin(nu*t).*sin(t) + nu*mu*cos(nu*t).*cos(t) ...
        + nu*mu*cos(nu*t).*cos(t) - (b + mu*sin(nu*t)).*sin(t);

    G.nx = G.py;
    G.ny = -G.px;

    G.n = [-G.py ; G.px];

    for i = 1:G.N
        G.n(:,i) = G.n(:,i) / norm(G.n(:,i));
    end

    G.w = G.h .* sqrt(G.px.^2 + G.py.^2);
    % G.w = G.h * ones(N,1);

    G.zp = G.px + 1i*G.py;

    G.sp = abs(G.zp);

    G.nz = -1i*G.zp./G.sp;
end
