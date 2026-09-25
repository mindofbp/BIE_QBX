% Imports
addpath("BIE_QBX/layer_potentials")
addpath("BIE_QBX/qbx")

%%

% Example QBX usage
%
% Loop over the expansion centers. For each one, evaluate the whole
% domain. Then find the points within the radius of convergence for the
% center and replace the global PTR solution at those points with the QBX
% solution

N = 200;
r = 0.25;
G = ellipse(1.3, 0.6, 0, 0, N);
G = qbx_boundary(G, r);

D_akt = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(N) + D_akt) \ rhs.';

xspan = -1.7:0.0025:1.7;
yspan = -1.7:0.0025:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

p = 7;      % Order of expansion

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    dist_to_curve = min(abs(zz - reshape(G.z, 1, 1, [])), [], 3);

    % This line takes a while...
    interior = abs(zz - z0) <= G.r & dist_to_curve <= G.r/2;

    sol_comp_copy(interior) = qbx_sol(interior);
end

%%

% Plot of the PTR solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the expansion centers
% scatter(G.xc(1,:), G.xc(2,:))
clim([-12 0]);
% colorbar;
hold on;
% title(" p=" + p + " r=" + r)
axis xy equal
xticks([]);
yticks([]);
fig = gcf;
fontsize(fig, 24, "points")

% Plot the PTR solution for comparison
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
% colorbar;
hold on;
% title("N=" + N)
axis xy equal
xticks([]);
yticks([]);
fig = gcf;
fontsize(fig, 24, "points")
%%
% New geometry
N = 200;        % Quadrature nodes
p = 5;          % Expansion order
r = 0.1;        % Expansion radius

G = ellipse(1.3, 0.3, 0, 0, N);
G = qbx_boundary(G, r);

D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(N) + D) \ rhs.';

% Build the target point mesh
xspan = -1.7:0.005:1.7;
yspan = -1.7:0.005:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the PTR solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

% Plot the PTR solution for comparison
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Global PTR N=" + N)
axis xy equal

%%
% New geometry
N = 200;        % Quadrature nodes
p = 3;          % Expansion order
r = 0.12;        % Expansion radius

G = ellipse(1, 1, 0.05, 16, N);
G = qbx_boundary(G, r);

D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(N) + D) \ rhs.';

xspan = -1.7:0.005:1.7;
yspan = -1.7:0.005:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the PTR solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

% Plot the PTR solution for comparison
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Global PTR N=" + N)
axis xy equal
%%
% Same geometry, increase expansion order to show coefficient error

% New geometry
N = 200;        % Quadrature nodes
p = 9;          % Expansion order
r = 0.12;       % Expansion radius

G = ellipse(1, 1, 0.05, 16, N);
G = qbx_boundary(G, r);

D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(N) + D) \ rhs.';

xspan = -1.7:0.005:1.7;
yspan = -1.7:0.005:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the PTR solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the expansion centers
scatter(G.xc(1,:), G.xc(2,:))
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

% Plot the PTR solution for comparison
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Global PTR N=" + N)
axis xy equal
%%
% Keep cranking the amplitude
N = 250;        % Quadrature nodes
p = 4;          % Expansion order
r = 0.16;       % Expansion radius

G = ellipse(1, 1, 0.4, 6, N);
G = qbx_boundary(G, r);

D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(N) + D) \ rhs.';

xspan = -1.7:0.005:1.7;
yspan = -1.7:0.005:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the PTR solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the expansion centers
scatter(G.xc(1,:), G.xc(2,:))
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

% Plot the PTR solution for comparison
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Global PTR N=" + N)
axis xy equal
%%

N = 500;        % Quadrature nodes
p = 4;          % Expansion order
r = 0.05;       % Expansion radius

G = ellipse(1.3, 0.3, 0.2, 6, N);
G = qbx_boundary(G, r);

D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(N) + D) \ rhs.';

xspan = -1.7:0.005:1.7;
yspan = -1.7:0.005:1.7;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the PTR solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
% hold on;
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

% Plot the PTR solution for comparison
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Global PTR N=" + N)
axis xy equal
%%
panels = 27;       % Number of panels
n = 16;           % Number of nodes per panel
p = 6;            % Expansion order
r = 0.25;         % Expansion radius
G = ellipseGL(1.3, 0.6, 0, 0, panels, n);
G = qbx_boundary(G, r);

D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(panels * n) + D) \ rhs.';

xspan = -1.35:0.005:1.35;
yspan = -0.65:0.005:0.65;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the GL solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the expansion centers
% scatter(G.xc(1,:), G.xc(2,:))
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + panels*n + " r=" + r + " p=" + p)
axis xy equal

%%

% Plot the GL solution for comparision
figure;
% Plot the log error of the result agaisnt the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Gauss-Legendre")
axis xy equal

%%

figure;
% Plot the boundary
plot(G.x, G.y, "LineWidth", 2)
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", "filled")
hold on;
% Plot the normal vector at each quad node
quiver(G.x, G.y, G.n(1,:), G.n(2,:))
hold on;
% Plot the expansion center associated with each quad node
scatter(G.xc(1,:), G.xc(2,:))
title("Domain of interest")
axis equal;

%%
% Square domain
N = 64;         % Quad nodes per panel
p = 3;          % Expansion order
r = 0.12;        % Expansion radius
G = unitSquareGL(N);
G = qbx_boundary(G, r);


D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(G.N) + D) \ rhs.';

xspan = -0.6:0.001:0.6;
yspan = -0.6:0.001:0.6;


[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r ...
        & abs(qbx_sol - sol_true) < abs(sol_comp_copy - sol_true) ...
        & max(abs(real(zz)), abs(imag(zz))) <= 0.5;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the GL solution with QBX solution
figure;
% Plot the log error of the result agaisnt the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the expansion centers
% scatter(G.xc(1,:), G.xc(2,:))
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

% Plot the GL solution for comparision
figure;
% Plot the log error of the result agaisnt the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Gauss-Legendre")
axis xy equal

%%
% Zoom in on a corner

% Square domain
N = 64;         % Quad nodes per panel
p = 3;          % Expansion order
r = 0.12;        % Expansion radius
G = unitSquareGL(N);
G = qbx_boundary(G, r);

D = discreteDLP(G);

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));
rhs = f(G.z);

% Solve for density layer (sigma)
sigma = (0.5 * eye(G.N) + D) \ rhs.';

xspan = 0.3:0.0005:0.55;
yspan = -0.55:0.0005:-0.35;

[xx,yy] = meshgrid(xspan, yspan);

zz = xx + 1i*yy;

sol_true = f(zz);

sol_comp = evaluateDLP(G, zz, sigma);
sol_comp_copy = sol_comp;

for i = 1:length(G.xc)
    z0 = G.xc(1,i) + 1i.*G.xc(2,i);
    qbx_sol = evaluateQBX(G, zz, p, sigma, z0);

    interior = abs(zz-z0) <= G.r ...
        & abs(qbx_sol - sol_true) < abs(sol_comp_copy - sol_true) ...
        & max(abs(real(zz)), abs(imag(zz))) <= 0.5;

    sol_comp_copy(interior) = qbx_sol(interior);
end

% Plot of the GL solution with QBX solution
figure;
% Plot the log error of the result agaisnt the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the expansion centers
scatter(G.xc(1,:), G.xc(2,:))
clim([-12 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

% Plot the GL solution for comparision
figure;
% Plot the log error of the result agaisnt the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
clim([-12 0]);
colorbar;
hold on;
title("Gauss-Legendre")
axis xy equal
