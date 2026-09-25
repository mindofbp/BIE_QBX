% imports
addpath("BIE_QBX/layer_potentials")
addpath("BIE_QBX/qbx")

%% Demo
% These cells try to tell the story of QBX. We have some smooth general quadrature
% defined on the boundary (trapezoidal in this case). We pick these expansion
% centers off of the boundary quadrature nodes where we have a valid series expansion.
% Inside of these we can evaluate the layer potential with a more milder singularity. We
% then use this evaluation inside the QBX ball close to the boundary instead of the
% smooth quadrature evaluation.

% The figures show this workflow by showing
% 1) The smooth evaluation only
% 2) The smooth evaluation and single QBX expansion geometry
% 3) The smooth evaluation, and the QBX evaluation over the whole disk
% 4) The smooth evaluation and the QBX evaluation replacing only the near boundary

% Discretize the boundary
N = 200;
r = 0.27;
G = ellipse(1.3, 0.6, 0, 0, N);
G = qbx_boundary(G, r);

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
% xspan = -1.7:0.005:1.7;
% yspan = -1.7:0.005:1.7;
xspan = -0.233082-0.03:0.0001:0.306918+0.03;
yspan = 0.325:0.000025:0.65;


[xx,yy] = meshgrid(xspan, yspan);
zz = xx + 1i*yy;

% Evaluate the layer potential using just one expansion center

% Pick out the expansion center
z0_index = 50;
z0 = G.xc(1,z0_index) + 1i.*G.xc(2,z0_index);

p = 11; % Order of QBX expansion

% Evaluate the layer potential using the specified expansion
% Note: we're evaluating at all points in the zoomed in domain
% but the expansion is only convergent for a subsection of those
% so we don't expect the results outside of that to be meaningful
% in any way
u_qbx = evaluateQBX(G, zz, p, sigma_double, z0);
sol_true = f(zz);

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
%%
% Fill in the circle with QBX quad

z0_index = 50;
z0 = G.xc(1,z0_index) + 1i.*G.xc(2,z0_index);

figure;
imagesc(xspan, yspan, log10(abs(sol_true-sol_comp)))
clim([-12 0]);
% colorbar;
hold on;
scatter(G.x, G.y, 'filled', 'red')
axis equal;
hold on;
% scatter(G.xc(1, z0_index), G.xc(2, z0_index))
hold on;

th = 0:pi/50:2*pi;
xunit = r * cos(th) + G.xc(1, z0_index);
yunit = r * sin(th) + G.xc(2, z0_index);
% plot(xunit, yunit, "Color", '#808080', "LineStyle", "--", "LineWidth", 2)
hold on;
% plot(ellipse_small.x(mask), ellipse_small.y(mask), "Color", '#808080', ...
%     "LineStyle", "--", "LineWidth", 2)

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
