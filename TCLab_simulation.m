% Simulation of the TCLab linear model previously identified
%
% Loads the model identified in the TCLab_identification script, creates
% the h1 and T1C functions that mimick the TCLab interface, and performs a
% simulation starting at ambient temperature.
% You will be developing and testing your MPC controller and Kalman filter
% in this simulation environment. 
%
% Afonso Botelho and J. Miranda Lemos, IST, May 2023
%__________________________________________________________________________

% Initialization
clear all
close all
clc

%% Load identified model
load('singleheater_model.mat','A','B','C','Ke','e_var','y_ss','u_ss','Ts');
n = size(A,1);
e_std = sqrt(e_var);

%% Build simulation model in absolute variables
x_ss = [eye(n)-A; C]\[B*u_ss; y_ss];
c1_nom = ((eye(n)-A)*x_ss - B*u_ss);
c1 = 1.10*c1_nom;       % +10% perturbation kept on for Q6 and Q7
c2 = (y_ss - C*x_ss);

h1 = @(x,u) A*x + B*u + Ke*e_std*randn + c1;
T1C = @(x) C*x + e_std*randn + c2;

%% Simulation parameters
segment_time = 300; % [s], a few minutes at each reference
ref_abs = [50 40 60 45]; % [degC], 60 cannot be reached due to y <= 55
Nseg = round(segment_time/Ts);
N = Nseg*numel(ref_abs);
T = N*Ts;

% Reference signal in absolute and incremental variables
r = nan(1,N);
for ii = 1:numel(ref_abs)
    idx = (ii-1)*Nseg + (1:Nseg);
    r(idx) = ref_abs(ii);
end
Dr = r - y_ss;

%% MPC settings
H = 10;
R = 0.01;
y_max = 55;
Dy_max = y_max - y_ss;

%% Initial real condition: ambient temperature, equilibrium for u = 0
Dx0Dy0 = [eye(n)-A, zeros(n,1); C, -1]\[-B*u_ss; 0];
Dx0 = Dx0Dy0(1:n);

%% Kalman filter design
QE = Ke*e_var*Ke';
RE = e_var;

dE = 1e-3;

Ad = [A, B;
      zeros(1,n), 1];
Bd = [B;
      0];
Cd = [C, 0];

QEd = [QE, zeros(n,1);
       zeros(1,n), dE];

L = dlqe(Ad,eye(n+1),Cd,QEd,RE);

%% Initialize signals
t = nan(1,N);
x = nan(n,N+1);
y = nan(1,N);
Dy = nan(1,N);
Dx = nan(n,N);

u = nan(1,N);
Du = nan(1,N);

Dx_hat = nan(n,N);
d_hat = nan(1,N);
y_hat = nan(1,N);

xhat_d_pred = nan(n+1,N+1);
xhat_d = nan(n+1,N);

exitflag_hist = nan(1,N);
eta_hist = nan(1,N);
solve_time_hist = nan(1,N);

x(:,1) = Dx0 + x_ss;

% Initial estimate error equivalent to about 5 degC output error.
Dx_error0 = C'/(C*C')*5;
xhat_d_pred(:,1) = [Dx0 + Dx_error0; 0];

%% Closed-loop simulation
fprintf('Running simulation...\n')
for k = 1:N
    t(k) = (k-1)*Ts;

    % Measurement
    y(:,k) = T1C(x(:,k));
    Dy(:,k) = y(:,k) - y_ss;
    Dx(:,k) = x(:,k) - x_ss;

    % Kalman correction
    innovation = Dy(:,k) - Cd*xhat_d_pred(:,k);
    xhat_d(:,k) = xhat_d_pred(:,k) + L*innovation;

    Dx_hat(:,k) = xhat_d(1:n,k);
    d_hat(:,k) = xhat_d(n+1,k);
    y_hat(:,k) = y_ss + C*Dx_hat(:,k);

    % Feedforward terms with disturbance compensation:
    % Dx_bar = A*Dx_bar + B*(Du_bar + d_hat)
    % Dr = C*Dx_bar
    dbar = d_hat(:,k);
    ss_sol = [eye(n)-A, -B;
              C,         0]\[B*dbar; Dr(:,k)];
    Dx_bar = ss_sol(1:n);
    Du_bar = ss_sol(end);

    % Change of variables for MPC
    delta_x = Dx_hat(:,k) - Dx_bar;

    % Input constraints in delta_u variable:
    % u = u_ss + Du_bar + delta_u
    du_min = -u_ss - Du_bar;
    du_max = 100 - u_ss - Du_bar;

    [delta_u0,~,exitflag,eta0,solve_time] = mpc_solve( ...
        delta_x,H,R,A,B,C,du_min,du_max,Dy_max,Dr(:,k));

    exitflag_hist(k) = exitflag;
    eta_hist(k) = eta0;
    solve_time_hist(k) = solve_time;

    Du(:,k) = Du_bar + delta_u0;
    u(:,k) = u_ss + Du(:,k);
    u(:,k) = min(max(u(:,k),0),100);

    % Apply control to perturbed simulated plant
    x(:,k+1) = h1(x(:,k),u(:,k));

    % Kalman prediction for next sample
    xhat_d_pred(:,k+1) = Ad*xhat_d(:,k) + Bd*Du(:,k);
end
fprintf(' Done.\n')

%% Diagnostics
fprintf('All exitflag == 1? %d\n', all(exitflag_hist == 1));
fprintf('Successful optimizations: %d / %d\n', sum(exitflag_hist == 1), N);
fprintf('Max quadprog time: %.4f s (%.2f %% of Ts)\n', ...
    max(solve_time_hist), 100*max(solve_time_hist)/Ts);
fprintf('Mean quadprog time: %.4f s\n', mean(solve_time_hist));

%% Plots
figure('Units','normalized','Position',[0.08 0.08 0.84 0.82])

subplot(4,1,1), hold on, grid on
plot(t,y,'b','LineWidth',1.1)
plot(t,y_hat,'r--','LineWidth',1.1)
plot(t,r,'k:','LineWidth',1.4)
yline(y_max,'m--','LineWidth',1.4)
xlabel('Time [s]')
ylabel('y [degC]')
title('Zero-offset MPC with Kalman disturbance estimate')
legend('Measured y','Estimated y_hat','Reference r','Safety limit 55 degC','Location','best')

subplot(4,1,2), hold on, grid on
stairs(t,u,'b','LineWidth',1.1)
yline(0,'k:')
yline(100,'k:')
xlabel('Time [s]')
ylabel('u [%]')
legend('u','Input limits','Location','best')

subplot(4,1,3), hold on, grid on
plot(t,d_hat,'m','LineWidth',1.1)
xlabel('Time [s]')
ylabel('d_hat')
title(sprintf('Estimated disturbance, delta_E = %.1e',dE))
legend('d_hat','Location','best')

subplot(4,1,4), hold on, grid on
plot(t,y-r,'b','LineWidth',1.1)
plot(t,eta_hist,'m--','LineWidth',1.1)
yline(0,'k:')
xlabel('Time [s]')
ylabel('Error / slack')
legend('y - r','eta_0','Location','best')

figure('Units','normalized','Position',[0.18 0.18 0.64 0.35])
subplot(2,1,1), hold on, grid on
stem(t,exitflag_hist,'filled')
yline(1,'r--')
xlabel('Time [s]')
ylabel('exitflag')
title('quadprog exitflag')

subplot(2,1,2), hold on, grid on
plot(t,100*solve_time_hist/Ts,'LineWidth',1.1)
yline(10,'r--')
xlabel('Time [s]')
ylabel('Computation time [% Ts]')
title('MPC computation time')

%--------------------------------------------------------------------------
% End of File
