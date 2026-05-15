% Open-loop experiment for data collection in TCLab
%
% Initializes TCLab, applies a sequence of open-loop controls and records
% the corresponding temperature.
%
% If you see the warning 'Computation time exceeded sampling time by x
% seconds at sample k', it is because the computation time in a given
% loop took more than the sampling period Ts. Try to disable the rt_plot
% flag to fix it or increase Ts.
%
% Functions called: tclab.
%
% J. Miranda Lemos and Afonso Botelho, IST, May 2023
%__________________________________________________________________________

% Initialization
clear all
close all
clc
tclab;

% Experiment parameters
%T = 7000; % experiment duration [s] for question 1
T=900; % experiment duration [s] for question 2
Ts = 5;   % sampling period [s]
N = T/Ts; % number of samples to collect

% Open-loop profile
% a) hold a baseline input (u_ss) long enough to reach 40-50 C
% b) apply small input increments/decrements (~5-10%) and wait for settling
% NOTE: tune u_ss after a first run if needed to keep T1 around 40-50 C.
u = zeros(2,N);
u_ss = 35;      % baseline heater 1 [%] (adjust if needed)
u(1,:) = u_ss;
u(2,:) = 0;     % keep heater 2 off
% 
% About 5 input changes on heater 1 (each held long enough) for question 1
% u(1,241:420)   = u_ss + 5;
% u(1,421:600)   = u_ss - 5;
% u(1,601:780)   = u_ss + 8;
% u(1,781:960)   = u_ss - 8;
% u(1,961:1140)  = u_ss + 6;
% u(1,1141:end)  = u_ss;

% Question 2: 11 levels -> 10 changes, 20 s each (4 samples), then hold final level
u_levels = [35 50 30 48 32 46 34 52 47 33 45];
seg_len = 4; % samples
idx0 = 1;
for ii = 1:numel(u_levels)
    idx1 = min(N, idx0 + seg_len - 1);  % Compute the last sample of this segment. min(N,...) avoids going past the signal length.
    u(1,idx0:idx1) = u_levels(ii);      % Fill that segment with one constant level (step-like profile)
    idx0 = idx1 + 1;
    if idx0 > N
        break;
    end
end

if idx0 <= N                            % If any samples remain, fill the rest with the last used level
    u(1,idx0:end) = u_levels(min(ii,numel(u_levels)));
end

% Real-time plot flag. If true, plots the input and measured temperature in
% real time. If false, only plots at the end of the experiment and instead
% prints the results in the command window.
rt_plot = true;

% Initialize figure and signals
if rt_plot
    figure
    drawnow;
end
t = nan(1,N);
y = nan(2,N);

% String with date for saving results
%timestr = char(datetime('now','Format','yyMMdd_HHmmSS'));

% Signals the start of the experiment by lighting the LED
led(1)
disp('Temperature test started.')

for k=1:N
    tic;

    % Computes analog time
    t(k) = (k-1)*Ts;

    % Reads the sensor temperatures
    y(1,k) = T1C();
    y(2,k) = T2C();

    % Applies the control variables to the plant
    h1(u(1,k));
    h2(u(2,k));

    if rt_plot
        % Plots results
        clf
        subplot(2,1,1), hold on, grid on   
        plot(t(1:k),y(1,1:k),'.','MarkerSize',10)
        plot(t(1:k),y(2,1:k),'.','MarkerSize',10)
        legend('Temperature 1','Temperature 2','Location','northwest')
        xlabel('Time [s]')
        ylabel('Temperature [°C]')
        subplot(2,1,2), hold on, grid on   
        stairs(t(1:k),u(1,1:k),'LineWidth',2)
        stairs(t(1:k),u(2,1:k),'LineWidth',2)
        legend('Heater 1','Heater 2','Location','northwest')
        xlabel('Time [s]')
        ylabel('Heater [%]')
        ylim([0 100]);
        drawnow;
    else
        fprintf('t = %d, y1 = %.1f C, y2 = %.1f C, u1 = %.1f, u2 = %.1f\n',t(k),y(1,k),y(2,k),u(1,k),u(2,k))
    end

    % Check if computation time did not exceed sampling time
    if toc > Ts
        warning('Computation time exceeded sampling time by %.2f s at sample %d.',toc-Ts,k)
    end
    % Waits for the begining of the new sampling interval
    pause(max(0,Ts-toc));
end

% Turns off both heaters at the end of the experiment
h1(0);
h2(0);

% Signals the end of the experiment by shutting off the LED
led(0)

disp('Temperature test complete.')

if ~rt_plot
    figure
    subplot(2,1,1), hold on, grid on   
    plot(t,y(1,:),'.','MarkerSize',10)
    plot(t,y(2,:),'.','MarkerSize',10)
    legend('Temperature 1','Temperature 2','Location','best')
    xlabel('Time [s]')
    ylabel('Temperature [°C]')
    subplot(2,1,2), hold on, grid on   
    stairs(t,u(1,:),'LineWidth',2)
    stairs(t,u(2,:),'LineWidth',2)
    legend('Heater 1','Heater 2','Location','best')
    xlabel('Time [s]')
    ylabel('Heater control [%]')
    ylim([0 100]);
end

%--------------------------------------------------------------------------

% Save figure and experiment data to file
%exportgraphics(gcf,['openloop_plot_',timestr,'.png'],'Resolution',300)
%save(['openloop_data_',timestr,'.mat'],'y','u','t');

% Save figure and experiment data to file for question 1
% exportgraphics(gcf,'openloop_plot_1a.png','Resolution',300)
% save('openloop_data_1.mat','y','u','t','Ts','u_ss');

% Save figure and experiment data to file for question 2
exportgraphics(gcf,'openloop_plot_2.png','Resolution',300)
save('openloop_data_2.mat','y','u','t','Ts','u_levels');

%--------------------------------------------------------------------------
% End of File