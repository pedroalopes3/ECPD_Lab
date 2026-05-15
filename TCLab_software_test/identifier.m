% Identification of TCLab model for single heater
%
% Loads dataset 'openloop_data_1.mat' and identifies a discrete linear
% time-invariant model for the incremental dynamics around an equilibrium
% point. Validates the model for a different dataset 'openloop_data_2.mat'.
% Sweeps model orders n = 1..n_max and plots MSE vs n to aid order selection.
%
% Functions called: ssest, findstates.
%
% Afonso Botelho and J. Miranda Lemos, IST, May 2023
% Modified: MSE vs model order sweep added
%__________________________________________________________________________

% Initialization
clear
close all

% Load data and select the output/input for the first heater only
load('8000.mat','y','u','t');
u = u(1,:);
y = y(1,:);

% Choose interval for initial equilibrium
k_ss_begin = 200; % initial sample
k_ss_end   = 380; % final sample

% Compute steady-state output/input from initial equilibrium
y_ss = mean(y(:,k_ss_begin:k_ss_end),2);
u_ss = u(:,k_ss_begin);

% Truncate initial transient
t = t(k_ss_begin:end-1);
u = u(:,k_ss_begin:end-1);
y = y(:,k_ss_begin:end-1);
Ts = t(2) - t(1);

% Compute incremental output/input (identification dataset)
Dy = y - y_ss;
Du = u - u_ss;

% Load validation dataset and compute incremental variables
load('1000.mat','y','u','t');
u2 = u(1,:);
y2 = y(1,:);

% Remove NaN samples (occur when experiment ended before array was fully filled)
valid2 = ~isnan(y2) & ~isnan(u2);
t2  = t(valid2);
u2  = u2(valid2);
y2  = y2(valid2);

Dy2 = y2 - y_ss;
Du2 = u2 - u_ss;
N2  = length(t2);

%% -----------------------------------------------------------------------
%  Sweep model orders n = 1 .. n_max and record MSE on both datasets
%  -----------------------------------------------------------------------
n_max = 6;  % maximum order to test (adjust if needed)

mse_train  = nan(1, n_max);   % MSE on identification dataset
mse_val    = nan(1, n_max);   % MSE on validation dataset
resid_cell = cell(1, n_max);  % validation residuals for each order (for histograms)

fprintf('\n%-6s  %-14s  %-14s\n','Order','MSE train','MSE val');
fprintf('%s\n', repmat('-',1,38));

for n_loop = 1:n_max

    % --- Identify model of order n_loop ---
    sys_loop = ssest(Du', Dy', n_loop, 'Ts', Ts);
    [A_loop, B_loop, C_loop] = ssdata(sys_loop);

    % --- Propagate on identification dataset ---
    N1 = length(Dy);
    Dy_sim_loop  = nan(1, N1);
    Dx_sim_loop  = nan(n_loop, N1);
    Dx0_loop     = findstates(sys_loop, iddata(Dy', Du', Ts));
    Dx_sim_loop(:,1) = Dx0_loop;
    Dy_sim_loop(:,1) = Dy(:,1);
    for kk = 1:N1-1
        Dx_sim_loop(:,kk+1) = A_loop*Dx_sim_loop(:,kk) + B_loop*Du(:,kk);
        Dy_sim_loop(:,kk+1) = C_loop*Dx_sim_loop(:,kk+1);
    end
    mse_train(n_loop) = sum((Dy_sim_loop - Dy).^2) / N1;

    % --- Propagate on validation dataset ---
    Dy2_sim_loop = nan(1, N2);
    Dx2_sim_loop = nan(n_loop, N2);
    Dx02_loop    = findstates(sys_loop, iddata(Dy2', Du2', Ts));
    Dx2_sim_loop(:,1) = Dx02_loop;
    Dy2_sim_loop(:,1) = Dy2(:,1);
    for kk = 1:N2-1
        Dx2_sim_loop(:,kk+1) = A_loop*Dx2_sim_loop(:,kk) + B_loop*Du2(:,kk);
        Dy2_sim_loop(:,kk+1) = C_loop*Dx2_sim_loop(:,kk+1);
    end
    mse_val(n_loop)   = sum((Dy2_sim_loop - Dy2).^2) / N2;
    resid_cell{n_loop} = Dy2 - Dy2_sim_loop;  % store validation residuals

    fprintf('n = %-3d  %-14.4f  %-14.4f\n', n_loop, mse_train(n_loop), mse_val(n_loop));
end

% --- Plot MSE vs model order ---
figure('Units','normalized','Position',[0.1 0.1 0.35 0.4])
hold on, grid on
plot(1:n_max, mse_train, 'b-o', 'LineWidth', 1.5, 'MarkerSize', 7, 'DisplayName','Identification dataset')
plot(1:n_max, mse_val,   'r-s', 'LineWidth', 1.5, 'MarkerSize', 7, 'DisplayName','Validation dataset')
xlabel('Model order  n', 'FontSize', 13)
ylabel('MSE  [°C^2]',    'FontSize', 13)
title('Model order selection: MSE vs n', 'FontSize', 13)
legend('Location','best', 'FontSize', 12)
xticks(1:n_max)
xlim([0.5, n_max+0.5])

% --- Residual histograms: one subplot per model order ---
% Overlay a fitted Gaussian to assess normality of the residuals.
% The order whose histogram best matches the Gaussian curve is preferred.
n_cols = 3;
n_rows = ceil(n_max / n_cols);
figure('Units','normalized','Position',[0.05 0.05 0.9 0.85])
sgtitle('Residual distributions on validation dataset (fitted Gaussian overlay)', 'FontSize', 13)

for n_loop = 1:n_max
    resid = resid_cell{n_loop};

    % Fit a Gaussian to the residuals
    mu_r  = mean(resid);
    sig_r = std(resid);

    % Build x-axis for the Gaussian curve
    x_gauss = linspace(min(resid) - sig_r, max(resid) + sig_r, 200);
    y_gauss = (1/(sig_r*sqrt(2*pi))) * exp(-0.5*((x_gauss - mu_r)/sig_r).^2);
    

    subplot(n_rows, n_cols, n_loop)
    hold on, grid on

    % Normalised histogram (probability density)
    histogram(resid, 'Normalization','pdf', ...
              'FaceColor',[0.3 0.6 0.9], 'EdgeColor','white', 'FaceAlpha',0.7)
   

    % Fitted Gaussian curve
    plot(x_gauss, y_gauss, 'r-', 'LineWidth', 2)

    % Zero-mean reference line
    xline(0, 'k--', 'LineWidth', 1)

    xlabel('\Delta y error [°C]', 'FontSize', 11)
    ylabel('Probability density',  'FontSize', 11)
    title(sprintf('n = %d  |  \\mu=%.3f  \\sigma=%.3f', n_loop, mu_r, sig_r), 'FontSize', 11)
    legend('Residuals','Gaussian fit','Location','best','FontSize',9)

    % figure;
    % qqplot(y_gauss,resid);


end


n_cols = 3;
n_rows = ceil(n_max / n_cols);
figure('Units','normalized','Position',[0.05 0.05 0.9 0.85])
sgtitle('qqplot (fitted Gaussian overlay)', 'FontSize', 13)



for n_loop = 1:n_max
    resid = resid_cell{n_loop};

    % Fit a Gaussian to the residuals
    mu_r  = mean(resid);
    sig_r = std(resid);

    % Build x-axis for the Gaussian curve
    x_gauss = linspace(min(resid) - sig_r, max(resid) + sig_r, 200);
    y_gauss = (1/(sig_r*sqrt(2*pi))) * exp(-0.5*((x_gauss - mu_r)/sig_r).^2);
    

    subplot(n_rows, n_cols, n_loop)
    hold on, grid on




    xlabel('\Delta y error [°C]', 'FontSize', 11)
    ylabel('Probability density',  'FontSize', 11)
    title(sprintf('n = %d  |  \\mu=%.3f  \\sigma=%.3f', n_loop, mu_r, sig_r), 'FontSize', 11)
    legend('Residuals','Gaussian fit','Location','best','FontSize',9)

    
    qqplot(y_gauss,resid);


end

%% -----------------------------------------------------------------------
%  Final model: use the selected order n for detailed plots and saving
%  -----------------------------------------------------------------------

% ----- Select n here based on the MSE plot above -----
n = 2;   % <-- change after inspecting the plot
% -----------------------------------------------------

sys = ssest(Du', Dy', n, 'Ts', Ts);
[A, B, C, ~, Ke] = idssdata(sys);
e_var = sys.NoiseVariance;
save('singleheater_model.mat','A','B','C','Ke','e_var','y_ss','u_ss','Ts','n');

%% Test on dataset 1 (identification)

N1       = length(Dy);
Dy_sim   = nan(1, N1);
Dx_sim   = nan(n, N1);
Dx0      = findstates(sys, iddata(Dy', Du', Ts));
Dx_sim(:,1)  = Dx0;
Dy_sim(:,1)  = Dy(:,1);
for kk = 1:N1-1
    Dx_sim(:,kk+1) = A*Dx_sim(:,kk) + B*Du(:,kk);
    Dy_sim(:,kk+1) = C*Dx_sim(:,kk+1);
end

% Reload t for plotting (was overwritten by dataset 2 load)
load('8000.mat','t');
t = t(k_ss_begin:end-1);
valid1 = ~isnan(Dy) & ~isnan(Du);
t    = t(valid1);
Dy   = Dy(valid1);
Du   = Du(valid1);
N1   = length(t);

figure('Units','normalized','Position',[0.2 0.5 0.3 0.4])
subplot(2,1,1), hold on, grid on
title(sprintf('Model performance (n=%d) on identification dataset', n))
plot(t, Dy,     '.', 'MarkerSize', 5)
plot(t, Dy_sim, 'g--')
xlabel('Time [s]'),  ylabel('\Delta y [°C]')
xlim([t(1), t(end)]);
legend('Experimental data','Model','Location','best')
subplot(2,1,2), hold on, grid on
stairs(t, Du, 'LineWidth', 2)
xlabel('Time [s]'),  ylabel('\Delta u [%]')
xlim([t(1), t(end)]);

%% Test on dataset 2 (validation)

Dy2_sim  = nan(1, N2);
Dx2_sim  = nan(n, N2);
Dx02     = findstates(sys, iddata(Dy2', Du2', Ts));
Dx2_sim(:,1) = Dx02;
Dy2_sim(:,1) = Dy2(:,1);
for kk = 1:N2-1
    Dx2_sim(:,kk+1) = A*Dx2_sim(:,kk) + B*Du2(:,kk);
    Dy2_sim(:,kk+1) = C*Dx2_sim(:,kk+1);
end

figure('Units','normalized','Position',[0.5 0.5 0.3 0.4])
subplot(2,1,1), hold on, grid on
title(sprintf('Model performance (n=%d) on validation dataset', n))
plot(t2, Dy2,     '.', 'MarkerSize', 5)
plot(t2, Dy2_sim, 'g--')
xlabel('Time [s]'),  ylabel('\Delta y [°C]')
xlim([t2(1), t2(end)]);
legend('Experimental data','Model','Location','best')
subplot(2,1,2), hold on, grid on
plot(t2, Dy2 - Dy2_sim, 'MarkerSize', 5)
xlabel('Time [s]'),  ylabel('\Delta y Error [°C]')
xlim([t2(1), t2(end)]);

mse_final = sum((Dy2_sim - Dy2).^2) / N2;
fprintf('\nSelected model order: n = %d\n', n);
fprintf('MSE on validation dataset: %.4f\n', mse_final);
% Rule of thumb: if n -> n+1 improves validation MSE by less than ~5-10%, prefer lower n.
% If training fit improves but validation MSE worsens, that is overfitting.

%--------------------------------------------------------------------------
% End of File