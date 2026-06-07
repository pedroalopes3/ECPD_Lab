% Closed-loop experiment for data collection in TCLab
%
% Copy of TCLab_openloop with some placeholder suggestions for where to
% place controller and state observer.
%
% If you see the warning 'Computation time exceeded sampling time by x
% seconds at sample k', it is because the computation time in a given
% loop took more than the sampling period Ts. Try to disable the rt_plot
% flag to fix it.
%
% Functions called: tclab.
%
% J. Miranda Lemos and Afonso Botelho, IST, May 2023
%__________________________________________________________________________

% Initialization
clear all %#ok<CLALL>
close all
clc
tclab;

%% Load model
load('singleheater_model.mat','A','B','C','Ke','e_var','y_ss','u_ss','Ts');
n = size(A,1);

%% Experiment parameters
segment_time = 300;              % [s], a few minutes per reference
ref_abs = [50 40 60 45];         % [degC], 60 cannot be reached due to y <= 55
Nseg = round(segment_time/Ts);
N = Nseg*numel(ref_abs);
T = N*Ts;

r = nan(1,N);
for ii = 1:numel(ref_abs)
    idx = (ii-1)*Nseg + (1:Nseg);
    r(idx) = ref_abs(ii);
end
Dr = r - y_ss;

%% MPC settings
H = 10;
R = 0.01;
y_max_abs = 55;
Dy_max = y_max_abs - y_ss;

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

%% Initial state estimate
% Starts from ambient-temperature estimate, equilibrium for u = 0
Dx0Dy0 = [eye(n)-A, zeros(n,1); C, -1]\[-B*u_ss; 0];
Dx0 = Dx0Dy0(1:n);

xhat_d_pred = nan(n+1,N+1);
xhat_d = nan(n+1,N);
xhat_d_pred(:,1) = [Dx0; 0];

%% Initialize signals
t = nan(1,N);
u = nan(1,N);
y = nan(1,N);
Dy = nan(1,N);
Du = nan(1,N);
Dx_hat = nan(n,N);
d_hat = nan(1,N);
y_hat = nan(1,N);
exitflag_hist = nan(1,N);
eta_hist = nan(1,N);
solve_time_hist = nan(1,N);

rt_plot = true;

if rt_plot
    figure
    drawnow;
end

timestr = char(datetime('now','Format','yyMMdd_HHmmSS'));

led(1)
disp('Closed-loop experiment started.')

for k = 1:N
    tic;

    t(k) = (k-1)*Ts;

    %% Read measurement
    y(k) = T1C();
    Dy(k) = y(k) - y_ss;

    %% Kalman correction
    innovation = Dy(k) - Cd*xhat_d_pred(:,k);
    xhat_d(:,k) = xhat_d_pred(:,k) + L*innovation;

    Dx_hat(:,k) = xhat_d(1:n,k);
    d_hat(k) = xhat_d(n+1,k);
    y_hat(k) = y_ss + C*Dx_hat(:,k);

    %% Feedforward terms with disturbance compensation
    dbar = d_hat(k);

    ss_sol = [eye(n)-A, -B;
              C,         0]\[B*dbar; Dr(k)];

    Dx_bar = ss_sol(1:n);
    Du_bar = ss_sol(end);

    %% MPC in shifted variables
    delta_x = Dx_hat(:,k) - Dx_bar;

    % u = u_ss + Du_bar + delta_u
    du_min = -u_ss - Du_bar;
    du_max = 100 - u_ss - Du_bar;

    [delta_u0,~,exitflag,eta0,solve_time] = mpc_solve_Q7( ...
        delta_x,H,R,A,B,C,du_min,du_max,Dy_max,Dr(k));

    exitflag_hist(k) = exitflag;
    eta_hist(k) = eta0;
    solve_time_hist(k) = solve_time;

    if exitflag ~= 1
        warning('MPC failed at k = %d with exitflag = %d.',k,exitflag);
    end

    Du(k) = Du_bar + delta_u0;
    u(k) = u_ss + Du(k);
    u(k) = min(max(u(k),0),100);

    %% Apply control to real plant
    h1(u(k));
    h2(0);

    %% Kalman prediction for next sample
    xhat_d_pred(:,k+1) = Ad*xhat_d(:,k) + Bd*Du(k);

    %% Real-time plot
    if rt_plot
        clf

        subplot(3,1,1), hold on, grid on
        plot(t(1:k),y(1:k),'.','MarkerSize',10)
        plot(t(1:k),y_hat(1:k),'r','LineWidth',1.2)
        stairs(t(1:k),r(1:k),'g--','LineWidth',1.2)
        yline(y_max_abs,'m--','LineWidth',1.2)
        xlabel('Time [s]')
        ylabel('y [degC]')
        legend('Measured y','Estimated y','Reference','y_{max}=55','Location','best')

        subplot(3,1,2), hold on, grid on
        stairs(t(1:k),u(1:k),'LineWidth',2)
        yline(0,'k:')
        yline(100,'k:')
        xlabel('Time [s]')
        ylabel('u [%]')
        ylim([0 100])

        subplot(3,1,3), hold on, grid on
        plot(t(1:k),d_hat(1:k),'m','LineWidth',1.2)
        xlabel('Time [s]')
        ylabel('d_hat')

        drawnow;
    else
        fprintf('t = %.0f, y = %.2f C, r = %.2f C, u = %.2f %%\n',t(k),y(k),r(k),u(k));
    end

    if toc > Ts
        warning('Computation time exceeded sampling time by %.2f s at sample %d.',toc-Ts,k)
    end

    pause(max(0,Ts-toc));
end

%% Shutdown
h1(0);
h2(0);
led(0)

disp('Closed-loop experiment complete.')

%% Final plot if real-time plotting is disabled
if ~rt_plot
    figure
    subplot(3,1,1), hold on, grid on
    plot(t,y,'.','MarkerSize',10)
    plot(t,y_hat,'r','LineWidth',1.2)
    stairs(t,r,'g--','LineWidth',1.2)
    yline(y_max_abs,'m--','LineWidth',1.2)
    xlabel('Time [s]')
    ylabel('y [degC]')
    legend('Measured y','Estimated y','Reference','y_{max}=55','Location','best')

    subplot(3,1,2), hold on, grid on
    stairs(t,u,'LineWidth',2)
    yline(0,'k:')
    yline(100,'k:')
    xlabel('Time [s]')
    ylabel('u [%]')
    ylim([0 100])

    subplot(3,1,3), hold on, grid on
    plot(t,d_hat,'m','LineWidth',1.2)
    xlabel('Time [s]')
    ylabel('d_hat')
end

%% Diagnostics
fprintf('Successful MPC optimizations: %d / %d\n',sum(exitflag_hist==1),N);
fprintf('Max computation time: %.4f s (%.2f %% of Ts)\n', ...
    max(solve_time_hist),100*max(solve_time_hist)/Ts);

%% Save data
exportgraphics(gcf,['closedloop_plot_',timestr,'.png'],'Resolution',300)
save('closedloop_data_1.mat', ...
    'y','y_hat','u','t','r','Dy','Du','Dx_hat','d_hat', ...
    'exitflag_hist','eta_hist','solve_time_hist','Ts','H','R','dE');