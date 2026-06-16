function [G] = ellipseGL(a, b, mu, nu, p, n)
%ellipse Struct of ellipse on interval [0,2pi]
% Build Gauss-Legendre quadrature with p panels and n quadrature
% nodes per panel
    [pts, wts] = legpts(n);

    pts = pts';

    G.p = p;
    G.n = n;
    G.N = p*n;

    G.h = (2*pi)/G.p;

    panel_endpoints = 0 + (0:G.p).*G.h;

    % ----------------------------------------------------------
    % What I want to fill in with entry in the loop
    % i.e. each index in the loop is a panel
    % ----------------------------------------------------------
    G.x = [];
    G.y = [];

    G.px = [];
    G.py = [];

    G.ppx = [];
    G.ppy = [];

    G.nx = G.py;
    G.ny = -G.px;

    G.n = [G.py ; -G.px];

    G.w = [];
    % ----------------------------------------------------------

    for j = 2:G.p+1
        G.w = [G.w , wts.*(panel_endpoints(j) - panel_endpoints(j-1))/2];
        t = pts.*(panel_endpoints(j) - panel_endpoints(j-1))/2 ...
            + (panel_endpoints(j) + panel_endpoints(j-1))/2;

        G.x = [G.x, (a + mu.*sin(nu*t)).*cos(t)];
        G.y = [G.y, (b + mu.*sin(nu*t)).*sin(t)];

        G.px = [G.px, nu*mu.*cos(nu*t).*cos(t) - (a + mu.*sin(nu*t)).*sin(t)];
        G.py = [G.py, nu*mu.*cos(nu*t).*sin(t) + (b + mu.*sin(nu*t)).*cos(t)];

        G.ppx = [G.ppx, -nu.^2*mu*sin(nu*t).*cos(t) - nu*mu*cos(nu*t).*sin(t) ...
        - nu*mu*cos(nu*t).*sin(t) - (a+mu*sin(nu*t)).*cos(t)];
        G.ppy = [G.ppy, -nu.^2*mu*sin(nu*t).*sin(t) + nu*mu*cos(nu*t).*cos(t) ...
        + nu*mu*cos(nu*t).*cos(t) - (b + mu*sin(nu*t)).*sin(t)];
    end

    G.nx = -G.py;
    G.ny = G.px;

    G.z = G.x + 1i*G.y;
    G.zp = G.px + 1i*G.py;

    G.n = [G.nx ; G.ny];

    for i = 1:G.N
        G.n(:,i) = G.n(:,i) / norm(G.n(:,i));
    end

    G.sp = abs(G.zp);

    G.nz = -1i*G.zp./G.sp;
end
