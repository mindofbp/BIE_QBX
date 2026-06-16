% Imports
addpath("BIE_QBX/layer_potentials")
addpath("BIE_QBX/qbx")

% Discretize the boundary
N = 200;
r = 0.27;
G = ellipse(1.3, 0.6, 0, 0, N);
G = qbx_boundary(G, r);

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

% Discretize with periodic trapezoidal rule and limit
% formula for the diag
D = discreteDLP(G);

% We have DLP discretized, now can solve for the BC to
% find a sigma we can then use to evaluate the solution

% Pick boundary data
f = @(z) log(abs(z-(1+1.5i)));       % Complex valued
rhs = f(G.z);

% Solve for the density layer
sigma_double = (0.5 * eye(N) + D) \ rhs.';


% Pick the domain we want to see the solution on
% xspan = -0.4:0.0005:0.4;
% yspan = -0.05:0.0005:0.7;

% xspan = -1.7:0.005:1.7;
% yspan = -1.7:0.005:1.7;

xspan = -0.4:0.0005:0.4;
yspan = 0:0.0005:0.7;

[xx,yy] = meshgrid(xspan, yspan);
zz = xx + 1i*yy;

% Evaluate the layer potential using just one expansion center

% Pick out the expansion center
z0_index = 50;
z0 = G.xc(1,z0_index) + 1i.*G.xc(2,z0_index);

p = 11; % Order of expansion

% Evaluate the layer potential using the specified expansion
% Note: we're evaluating at all points in the zoomed in domain
% but the expansion is only convergent for a subsection of those
% so we don't expect the results outside of that to be meaningful
% in any way
u_qbx = evaluateQBX(G, zz, p, sigma_double, z0);
sol_true = f_complex(zz);

% Pick out the point inside the region of convergence
sol_comp = evaluateDLP(G, zz, sigma_double);
sol_comp_copy = sol_comp;

% Mask for determining which target points are inside the QBX expansion
interior = abs(zz-z0) <= G.r;

% Replace the solution values inside the radius of convergence with those
% computed using QBX
sol_comp(interior) = u_qbx(interior);

% Alternative view where the only meaningful solution is that coming
% from QBX
sol_check = zeros(size(sol_comp));
sol_check(interior) = u_qbx(interior);


% Plot of just QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-sol_check)))

hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the chosen expansion center
scatter(G.xc(1,z0_index), G.xc(2,z0_index))
clim([-16 0]);
colorbar;
hold on;
title("QBX N=" + N + " r=" + r + " p=" + p)
axis xy equal

%%

% Plot of the PTR solution with QBX solution
figure;
% Plot the log error of the result against the true solution
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp))))
hold on;
% Plot the quadrature nodes
scatter(G.x, G.y, "red", ".")
hold on;
% Plot the chosen expansion center
% scatter(G.xc(1,z0_index), G.xc(2,z0_index))
cf = gcf;
fontsize(cf, 24, "points")
clim([-12 0]);
colorbar;
hold on;
axis xy equal
xticks([]);
yticks([]);
%%
% Plot the solution with smooth quad
figure;
imagesc(xspan, yspan, log10(abs(sol_true-real(sol_comp_copy))))
clim([-12 0]);
colorbar;
hold on;
scatter(G.x, G.y, 'filled', 'red')
axis equal;
hold on;
cf = gcf;
fontsize(cf, 24, "points")
xticks([]);
yticks([]);

%%
% plot the solution with smooth quad and the qbx geometry
z0_index = 50;
z0 = G.xc(1,z0_index) + 1i.*G.xc(2,z0_index);

ellipse_small = ellipse(1.138, 0.438, 0, 0, N);

figure;
imagesc(xspan, yspan, log10(abs(sol_true-sol_comp_copy)))
clim([-12 0]);
colorbar;
hold on;
scatter(G.x, G.y, 'filled', 'red')
axis equal;
hold on;
scatter(G.xc(1, z0_index), G.xc(2, z0_index))
hold on;

th = 0:pi/50:2*pi;
xunit = r * cos(th) + G.xc(1, z0_index);
yunit = r * sin(th) + G.xc(2, z0_index);
plot(xunit, yunit, "Color", '#808080', "LineStyle", "--", "LineWidth", 2)

mask = (ellipse_small.x >= -0.214121) & (ellipse_small.x <= 0.287958) ...
    & (ellipse_small.y >= 0.415);

% Plot only the isolated segment
hold on;
plot(ellipse_small.x(mask), ellipse_small.y(mask), "Color", '#808080', ...
    "LineStyle", "--", "LineWidth", 2)

cf = gcf;
fontsize(cf, 24, "points")
xticks([]);
yticks([]);
exportgraphics(cf, "hole_punch_subfig2.eps")
%%
% Fill in the circle with QBX quad

z0_index = 50;
z0 = G.xc(1,z0_index) + 1i.*G.xc(2,z0_index);

figure;
imagesc(xspan, yspan, log10(abs(sol_true-sol_comp)))
clim([-12 0]);
colorbar;
hold on;
scatter(G.x, G.y, 'filled', 'red')
axis equal;
hold on;
scatter(G.xc(1, z0_index), G.xc(2, z0_index))
hold on;

th = 0:pi/50:2*pi;
xunit = r * cos(th) + G.xc(1, z0_index);
yunit = r * sin(th) + G.xc(2, z0_index);
plot(xunit, yunit, "Color", '#808080', "LineStyle", "--", "LineWidth", 2)
hold on;
plot(ellipse_small.x(mask), ellipse_small.y(mask), "Color", '#808080', ...
    "LineStyle", "--", "LineWidth", 2)

cf = gcf;
fontsize(cf, 24, "points")
xticks([]);
yticks([]);
%%
% Replace only the near boundary with QBX

sol_comp_copy_copy = sol_comp_copy;

dist_to_curve = min(abs(zz - reshape(G.z, 1, 1, [])), [], 3);

interior = abs(zz - z0) <= G.r & dist_to_curve <= G.r*3/5;

sol_comp_copy_copy(interior) = u_qbx(interior);

z0_index = 50;
z0 = G.xc(1,z0_index) + 1i.*G.xc(2,z0_index);

figure;
imagesc(xspan, yspan, log10(abs(sol_true-sol_comp_copy_copy)))
clim([-12 0]);
colorbar;
hold on;
% plot(G.x, G.y, "LineWidth", 1, "Color", "black")
scatter(G.x, G.y, 'filled', 'red')
axis equal;
% xlim([-1.4 1.4])
hold on;
scatter(G.xc(1, z0_index), G.xc(2, z0_index))
hold on;

th = 0:pi/50:2*pi;
xunit = r * cos(th) + G.xc(1, z0_index);
yunit = r * sin(th) + G.xc(2, z0_index);
plot(xunit, yunit, "Color", '#808080', "LineStyle", "--", "LineWidth", 2)

hold on;
plot(ellipse_small.x(mask), ellipse_small.y(mask), "Color", '#808080', ...
    "LineStyle", "--", "LineWidth", 2)

 cf = gcf;
fontsize(cf, 24, "points")
xticks([]);
yticks([]);

%%

% Now use QBX at each expansion center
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

xspan = -1.7:0.005:1.7;
yspan = -1.7:0.005:1.7;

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
scatter(G.xc(1,:), G.xc(2,:))
clim([-12 0]);
colorbar;
hold on;
title(" p=" + p + " r=" + r)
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
colorbar;
hold on;
title("N=" + N)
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
