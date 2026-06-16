% Interior Lapalce problem

% import domain functions
addpath("BIE_QBX/domains")

% Basic ellipse, not too narrow

% problem parameters
N = 100;                                    % Quadrature nodes
G = ellipse(1.3, 0.6, 0, 0, N);             % Domain parameterization

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for the density layer
sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.01:1.7;
[xx, yy] = meshgrid(xspan);
zz = xx + 1i*yy;
sol_true = f(zz);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
title("ellipse(1.3, 0.6, 0, 0, 200)")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, "red", ".")
axis xy equal
%%

% ----------------------------------------------------
% New domain

% Flatten the ellipse along the vertical axis
% Increase quadrature nodes

N = 200;

G = ellipse(1.3, 0.3, 0, 0, N);

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer
sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluate DLP for all points in domain
% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.01:1.7;
[xx, yy] = meshgrid(xspan);
zz = xx + 1i*yy;
sol_true = f(zz);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
title("ellipse(1.3, 0.3, 0, 0, 200);")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, "red", ".")
axis xy equal
%%
% ----------------------------------------------------
% New domain

% Circle, but with a slightly wave-like boundary.

N = 200;

G = ellipse(1, 1, 0.05, 6, N);

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer
sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluate DLP for all points in domain
% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.001:1.7;
yspan = -1.7:0.001:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
% title("ellipse(1, 1, 0.05, 6, 200)")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, "red", ".")
axis xy equal
xticks([]);
yticks([]);
fig = gcf;
fontsize(fig, 24, "points")
%%
% ----------------------------------------------------
% New domain

% Increase the number of waves on the boundary

N = 400;

G = ellipse(1, 1, 0.05, 16, N);

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));

% Solve for sigma
rhs = f(G.z);

sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluate DLP for all points in domain
% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.001:1.7;
yspan = -1.7:0.001:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
% title("ellipse(1, 1, 0.05, 6, 200)")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, "red", ".")
axis xy equal
xticks([]);
yticks([]);
fig = gcf;
fontsize(fig, 24, "points")
%%

% ----------------------------------------------------
% New domain

% Few waves on the boundary but increase their amplitude

N = 200;

G = ellipse(1, 1, 0.2, 6, N);

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(x,y) 0.5 * log((x-1).^2 + (y-1.5).^2);

% Solve for sigma
rhs = f(G.x, G.y);

sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluate DLP for all points in domain
% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.01:1.7;
[xx, yy] = meshgrid(xspan);
zz = xx + 1i*yy;
sol_true = f(xx, yy);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
title("ellipse(1, 1, 0.2, 6, 200)")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, "red", ".")
axis xy equal
%%
% ----------------------------------------------------
% New domain

% Keep cranking up the amplitude

N = 200;

G = ellipse(1, 1, 0.4, 6, N);

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(x,y) 0.5 * log((x-1).^2 + (y-1.5).^2);

% Solve for sigma
rhs = f(G.x, G.y);

sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluate DLP for all points in domain
% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.01:1.7;
[xx, yy] = meshgrid(xspan);
zz = xx + 1i*yy;
sol_true = f(xx, yy);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
title("ellipse(1, 1, 0.4, 6, 200)")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, "red", ".")
axis xy equal
%%

% ----------------------------------------------------
% More quadrature nodes

% Keep cranking up the amplitude

N = 300;

G = ellipse(1, 1, 0.4, 6, N);

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(x,y) 0.5 * log((x-1).^2 + (y-1.5).^2);

% Solve for sigma
rhs = f(G.x, G.y);

sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluate DLP for all points in domain
% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.01:1.7;
[xx, yy] = meshgrid(xspan);
zz = xx + 1i*yy;
sol_true = f(xx, yy);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
title("ellipse(1, 1, 0.4, 6, 300)")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, 'red', '.')
axis xy equal
%%
% ----------------------------------------------------
% New domain

% Flatten the ellipse along the vertical axis and add
% some waves - trying to get boundary to self-interact

N = 500;

G = ellipse(1.3, 0.3, 0.2, 6, 0.5, N);

D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));

% Solve for sigma
rhs = f(G.z);

sigma_double = (0.5 * eye(N) + D) \ rhs.';

% Evaluate DLP for all points in domain
% Evaluation of actual solution for domain of interest (plus some)
xspan = -1.7:0.001:1.7;
yspan = -1.7:0.001:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

% Evaluate the DLP via quadrature
sol_comp = evaluateDLP(G, zz, sigma_double);

figure;
imagesc(xspan, xspan, log10(abs(sol_true-sol_comp)));
% title("ellipse(1, 1, 0.05, 6, 200)")
clim([-16 0]);
colorbar;
hold on;
scatter(G.x, G.y, "red", ".")
axis xy equal
xticks([]);
yticks([]);
fig = gcf;
fontsize(fig, 24, "points")

%%

% N = 500;
% G = ellipse(1.5, 1.5, 0.1, 5, N);
%
% f = @(x,y) 0.5 * log((x-1).^2 + (y-1.5).^2);
%
% S = discreteSLP(G);
%
% rhs = f(G.x, G.y);
%
% sigma_single = S \ rhs.';
%
% xspan = -1.7:0.01:1.7;
% [xx, yy] = meshgrid(xspan);
% sol_true = f(xx, yy);
%
% sol_comp_single = evaluateSLP(G, xx, yy, sigma_single);
%
% figure;
% imagesc(xspan, xspan, log10(abs(sol_true-sol_comp_single)));
% clim([-16 0]);
% colorbar;
% axis xy equal

