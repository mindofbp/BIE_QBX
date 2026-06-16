% This code solves the interior Laplace problem with Dirichlet boundary
% data inside the unit square. The square is partitioned into four panels
% and Gauss-Legendre quadrature is used on each panel.

N = [16, 32, 64];   % Quadrature nodes per panel

tiledlayout(1,3);

for n = N
    G = unitSquareGL(n);

    D = discreteDLP(G);

    % Pick boundary data
    f = @(x,y) 0.5 * log((x-1).^2 + (y-1.5).^2);

    % Solve for sigma
    rhs = f(G.x, G.y);

    sigma_double = (0.5 * eye(G.N) + D) \ rhs.';

    xspan = -0.6:0.005:0.6;
    [xx, yy] = meshgrid(xspan);
    sol_true = f(xx, yy);
    zz = xx + 1i*yy;

    % Evaluate the DLP via quadrature
    sol_comp = evaluateDLP(G, zz, sigma_double);

    nexttile;
    imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
    clim([-16 0]);
    colorbar;
    axis xy equal
    hold on;
    scatter(G.x, G.y, "red", ".")
    title("N=" + n)

end

