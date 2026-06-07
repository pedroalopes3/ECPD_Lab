%% ECPD - P1: Basics on constrained optimization
% Run this script with RosenbrockFunction.m in the same folder.
clear; clc; close all;

x0 = [-1; 1];

% Unconstrained minimum
opts_unc = optimoptions('fminunc','Algorithm','quasi-newton','Display','iter');
[x_unc, f_unc, exitflag_unc, output_unc] = fminunc(@RosenbrockFunction, x0, opts_unc);

% Constrained minimum: x1 <= 0.5  <=>  [1 0] x <= 0.5
A = [1 0];
b = 0.5;
opts_con = optimoptions('fmincon','Algorithm','sqp','Display','iter');
[x_con, f_con, exitflag_con, output_con] = fmincon(@RosenbrockFunction, x0, A, b, [], [], [], [], [], opts_con);

fprintf('\n--- RESULTS P1 ---\n');
fprintf('Initial point:          x0      = [%.6f %.6f]^T\n', x0(1), x0(2));
fprintf('Unconstrained minimum: x_unc   = [%.6f %.6f]^T, f = %.6g\n', x_unc(1), x_unc(2), f_unc);
fprintf('Constrained minimum:   x_con   = [%.6f %.6f]^T, f = %.6g\n', x_con(1), x_con(2), f_con);
fprintf('Constraint check: x1 = %.6f <= 0.5\n', x_con(1));

%% Grid for plots
x1 = linspace(-1.5, 1.5, 500);
x2 = linspace(-0.5, 2.0, 500);
[X1, X2] = meshgrid(x1, x2);
F = 100*(X2-X1.^2).^2 + (1-X1).^2;

%% Figure 1: level curves + points
figure('Name','P1 Rosenbrock contour');
contour(X1, X2, F, 50); grid on; hold on;
plot(x0(1),    x0(2),    'ko', 'MarkerSize', 9, 'LineWidth', 2);
plot(x_unc(1), x_unc(2), 'kx', 'MarkerSize', 11, 'LineWidth', 2);
plot(x_con(1), x_con(2), 'k*', 'MarkerSize', 11, 'LineWidth', 2);
xline(0.5, '--', 'x_1 = 0.5');
xlabel('x_1'); ylabel('x_2');
title('Rosenbrock function: level curves and minima');
legend('Level curves','Initial estimate','Unconstrained minimum','Constrained minimum','Constraint','Location','best');
saveas(gcf, 'P1_Rosenbrock_contour.png');

%% Figure 2: surface plot
figure('Name','P1 Rosenbrock surface');
surf(X1, X2, F, 'EdgeColor', 'none'); grid on;
xlabel('x_1'); ylabel('x_2'); zlabel('f(x_1,x_2)');
title('Rosenbrock function surface');
view(45, 35);
saveas(gcf, 'P1_Rosenbrock_surface.png');
