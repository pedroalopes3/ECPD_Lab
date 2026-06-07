% Identification of the single-heater TCLab model
%
% Loads the identification dataset (openloop_data_1.mat) and identifies a
% discrete linear time-invariant model for the incremental dynamics around
% an equilibrium point. Validates the model on a separate dataset
% (openloop_data_2.mat). Sweeps model orders n = 1..n_max and plots the MSE
% vs n, residual histograms and normal Q-Q plots to support order selection.
%
% Functions called: ssest, findstates, idssdata, ssdata.
%
% Afonso Botelho and J. Miranda Lemos, IST, May 2023
% Modified: order sweep + corrected normal Q-Q plots + canonical file names.
%__________________________________________________________________________

clear
close all
clc

%% ------------------------------------------------------------------------
%  Identification dataset (8000)
%  ------------------------------------------------------------------------
load('openloop_data_1.mat','y','u','t');
u1 = u(1,:);          % heater 1 command [%]
y1 = y(1,:);          % sensor 1 temperature [degC]
t1 = t;               % time [s]
Ts = t1(2) - t1(1);   % sampling time [s] (should be 5 s)

% Equilibrium interval (sample indices) used to estimate the operating point
k_ss_begin = 200;     % first sample of the steady interval
k_ss_end   = 380;     % last  sample of the steady interval

% Operating point: u_ss is the constant input, y_ss the mean output there
y_ss = mean(y1(k_ss_begin:k_ss_end));
u_ss = u1(k_ss_begin);

% Truncate the initial heating transient and form the incremental variables
t1  = t1(k_ss_begin:end-1);
u1  = u1(k_ss_begin:end-1);
y1  = y1(k_ss_begin:end-1);
Dy1 = y1 - y_ss;      % incremental output Delta y [degC]
Du1 = u1 - u_ss;      % incremental input  Delta u [%]

% Drop any NaN samples (experiment may end before the array is filled)
valid1 = ~isnan(Dy1) & ~isnan(Du1);
t1  = t1(valid1);
Du1 = Du1(valid1);
Dy1 = Dy1(valid1);
N1  = numel(Dy1);

%% ------------------------------------------------------------------------
%  Validation dataset (1000 s)
%  ------------------------------------------------------------------------
load('openloop_data_2.mat','y','u','t');
u2 = u(1,:);
y2 = y(1,:);
t2 = t;

valid2 = ~isnan(y2) & ~isnan(u2);
t2  = t2(valid2);
u2  = u2(valid2);
y2  = y2(valid2);

% Same operating point as the identification dataset
Dy2 = y2 - y_ss;
Du2 = u2 - u_ss;
N2  = numel(Dy2);

%% ------------------------------------------------------------------------
%  Sweep model orders n = 1..n_max and record the MSE on both datasets
%  ------------------------------------------------------------------------
n_max = 6;                       % maximum order to test

mse_train  = nan(1, n_max);      % MSE on identification dataset [degC^2]
mse_val    = nan(1, n_max);      % MSE on validation     dataset [degC^2]
resid_cell = cell(1, n_max);     % validation residuals (for histograms/QQ)

fprintf('\n%-6s  %-14s  %-14s\n','Order','MSE train','MSE val');
fprintf('%s\n', repmat('-',1,38));

for n_loop = 1:n_max
    sys_loop = ssest(Du1', Dy1', n_loop, 'Ts', Ts);

    % Free-run simulation (input only, no output feedback) on both datasets
    Dy1_sim = free_run(sys_loop, Du1, Dy1, Ts);
    Dy2_sim = free_run(sys_loop, Du2, Dy2, Ts);

    mse_train(n_loop)  = sum((Dy1_sim - Dy1).^2) / N1;
    mse_val(n_loop)    = sum((Dy2_sim - Dy2).^2) / N2;
    resid_cell{n_loop} = Dy2 - Dy2_sim;

    fprintf('n = %-3d  %-14.4f  %-14.4f\n', ...
            n_loop, mse_train(n_loop), mse_val(n_loop));
end

%% ------------------------------------------------------------------------
%  MSE vs model order
%  ------------------------------------------------------------------------
figure('Units','normalized','Position',[0.1 0.1 0.35 0.4])
hold on, grid on
plot(1:n_max, mse_train,'b-o','LineWidth',1.5,'MarkerSize',7, ...
     'DisplayName','Identification dataset')
plot(1:n_max, mse_val,'r-s','LineWidth',1.5,'MarkerSize',7, ...
     'DisplayName','Validation dataset')
xlabel('Model order  n','FontSize',14)
ylabel('MSE  [{}^\circC^2]','FontSize',14)
title('Model order selection: MSE vs n','FontSize',14)
legend('Location','best','FontSize',12)
xticks(1:n_max), xlim([0.5, n_max+0.5])

%% ------------------------------------------------------------------------
%  Histograms with fitted Gaussian (validation dataset)
%  ------------------------------------------------------------------------
n_cols = 3;
n_rows = ceil(n_max / n_cols);
figure('Units','normalized','Position',[0.05 0.05 0.9 0.85])
sgtitle('Validation residual distributions (fitted Gaussian overlay)','FontSize',14)

for n_loop = 1:n_max
    resid = resid_cell{n_loop};
    mu_r  = mean(resid);
    sig_r = std(resid);

    x_gauss = linspace(min(resid)-sig_r, max(resid)+sig_r, 200);
    y_gauss = (1/(sig_r*sqrt(2*pi))) * exp(-0.5*((x_gauss-mu_r)/sig_r).^2);

    subplot(n_rows, n_cols, n_loop)
    hold on, grid on
    histogram(resid,'Normalization','pdf', ...
              'FaceColor',[0.3 0.6 0.9],'EdgeColor','white','FaceAlpha',0.7)
    plot(x_gauss, y_gauss,'r-','LineWidth',2)
    xline(0,'k--','LineWidth',1)
    xlabel('\Delta y error [{}^\circC]','FontSize',11)
    ylabel('Probability density','FontSize',11)
    title(sprintf('n = %d  |  \\mu = %.3f  \\sigma = %.3f', ...
          n_loop, mu_r, sig_r),'FontSize',11)
    legend('Residuals','Gaussian fit','Location','best','FontSize',9)
end

%% ------------------------------------------------------------------------
%  Normal Q-Q plots of the validation residuals
%  ------------------------------------------------------------------------
figure('Units','normalized','Position',[0.05 0.05 0.9 0.85])
sgtitle('Normal Q-Q plots of validation residuals','FontSize',14)

for n_loop = 1:n_max
    subplot(n_rows, n_cols, n_loop)
    qqplot(resid_cell{n_loop})
    grid on
    title(sprintf('n = %d', n_loop),'FontSize',11)
    xlabel('Standard normal quantiles','FontSize',11)
    ylabel('Residual quantiles [{}^\circC]','FontSize',11)
end

%% ------------------------------------------------------------------------
%  Final model: selected order, detailed plots and saving
%  ------------------------------------------------------------------------
n = 2;                         

sys = ssest(Du1', Dy1', n, 'Ts', Ts);
[A, B, C, ~, Ke] = idssdata(sys);
e_var = sys.NoiseVariance;

save('singleheater_model.mat','A','B','C','Ke','e_var','y_ss','u_ss','Ts','n');

% ----- Identification dataset fit -----
Dy1_sim = free_run(sys, Du1, Dy1, Ts);

figure('Units','normalized','Position',[0.2 0.5 0.3 0.4])
subplot(2,1,1), hold on, grid on
title(sprintf('Model fit (n = %d) on identification dataset', n))
plot(t1, Dy1,'.','MarkerSize',5,'DisplayName','Experimental data')
plot(t1, Dy1_sim,'g--','LineWidth',1.5,'DisplayName','Model')
xlabel('Time [s]'), ylabel('\Delta y [{}^\circC]')
xlim([t1(1), t1(end)]), legend('Location','best')
subplot(2,1,2), hold on, grid on
stairs(t1, Du1,'LineWidth',2)
xlabel('Time [s]'), ylabel('\Delta u [%]')
xlim([t1(1), t1(end)])

% ----- Validation dataset fit -----
Dy2_sim = free_run(sys, Du2, Dy2, Ts);

figure('Units','normalized','Position',[0.5 0.5 0.3 0.4])
subplot(2,1,1), hold on, grid on
title(sprintf('Model fit (n = %d) on validation dataset', n))
plot(t2, Dy2,'.','MarkerSize',5,'DisplayName','Experimental data')
plot(t2, Dy2_sim,'g--','LineWidth',1.5,'DisplayName','Model')
xlabel('Time [s]'), ylabel('\Delta y [{}^\circC]')
xlim([t2(1), t2(end)]), legend('Location','best')
subplot(2,1,2), hold on, grid on
plot(t2, Dy2 - Dy2_sim,'LineWidth',1)
xlabel('Time [s]'), ylabel('\Delta y error [{}^\circC]')
xlim([t2(1), t2(end)])

mse_final = sum((Dy2_sim - Dy2).^2) / N2;
fprintf('\nSelected model order: n = %d\n', n);
fprintf('Operating point: u_ss = %.2f %%, y_ss = %.2f degC\n', u_ss, y_ss);
fprintf('Noise variance e_var = %.4g\n', e_var);
fprintf('MSE on validation dataset: %.4f degC^2\n', mse_final);


%% ------------------------------------------------------------------------
%  Local function: free-run (open-loop) simulation of the identified model
%  ------------------------------------------------------------------------
function y_sim = free_run(sys, Du, Dy, Ts)
    % Propagates the model from an estimated initial state using only the
    % input sequence Du, returning the simulated incremental output.
    [A, B, C] = ssdata(sys);
    nx = size(A, 1);
    N  = numel(Dy);

    x  = zeros(nx, N);
    x(:,1) = findstates(sys, iddata(Dy(:), Du(:), Ts));

    y_sim = zeros(1, N);
    y_sim(1) = Dy(1);
    for kk = 1:N-1
        x(:,kk+1) = A*x(:,kk) + B*Du(kk);
        y_sim(kk+1) = C*x(:,kk+1);
    end
end

%--------------------------------------------------------------------------
% End of File