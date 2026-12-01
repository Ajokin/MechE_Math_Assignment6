close all;
% modal analysis of the continuous string (the wave equation) and how well
% the discrete string with n masses approximates it. makes the plots for
% the report:
% 1) one continuous mode shape vs. the discrete mode shapes (generalized
%    eigenvectors) for a few different numbers of masses
% 2) semilog-y plot of the error in the discrete resonant frequency for
%    that mode vs. the number of masses
% 3) discrete vs. continuous harmonics for a low and a high number of masses
% careful, the n in the continuous frequencies c*pi*n/L is the harmonic
% number, not the number of masses

% figures for the report, saved one folder up so they don't end up in the repo
fig_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Assignment 6 Report Figures');
if ~exist(fig_dir,'dir')
    mkdir(fig_dir);
end

% same string as everything else (M = 1, Tf = 1, L = 1)
string_params = define_string_params(1,0,0);
M = string_params.M;
Tf = string_params.Tf;
L = string_params.L;

% wave speed (eqn 39) and the continuous resonant frequencies c*pi*n/L
% (eqns 60 and 64). mode shapes are X_n(x) = sin(n*pi*x/L) (eqn 61), with
% B_n = 1 since the size of a mode shape doesn't mean anything
rho = M/L;
wave_speed = sqrt(Tf/rho);
continuous_mode = @(x,harmonic_num) sin(harmonic_num*pi*x/L);

% compare the first 5 harmonics to the 5 mass string from the animations
string_params = define_string_params(5,0,0);
[~,omega_5] = compute_string_modes(string_params);
fprintf('wave speed c = %.4f\n',wave_speed);
for i = 1:5
    omega_cont = wave_speed*pi*i/L;
    fprintf('harmonic %d: continuous c*pi*n/L = %.4f, 5 masses = %.4f (%.1f%% low)\n', ...
        i,omega_cont,omega_5(i),100*(1-omega_5(i)/omega_cont));
end

%% 1) one continuous mode shape vs. its discrete approximations
% mode 3 has a peak, a dip and another peak, so it's easy to see if the
% discrete shape gets it right
mode_num = 3;
num_masses_list = [3, 5, 10, 50];
x_fine = linspace(0,L,500);

fig = figure('Color','w','Position',[100,100,1200,850]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for j = 1:length(num_masses_list)
    num_masses = num_masses_list(j);
    string_params = define_string_params(num_masses,0,0);
    [Ur_mat,omega_n] = compute_string_modes(string_params);

    %list of x points (including the two endpoints)
    xlist = linspace(0,L,num_masses+2)';

    % discrete mode shape with the two fixed ends tacked on
    V = [0; Ur_mat(:,mode_num); 0];

    % continuous mode shape at the same x points
    U = continuous_mode(xlist,mode_num);

    %rescale V so that it has the same magnitude as U (from the pdf), and
    %flip it if eig gave it the other sign
    V = V*(norm(U)/norm(V));
    if U'*V < 0
        V = -V;
    end

    omega_cont = wave_speed*pi*mode_num/L;
    fprintf('%d masses: max |discrete - continuous| at the masses = %.2e, omega_%d = %.4f vs %.4f continuous (%.2f%% low)\n', ...
        num_masses,max(abs(V-U)),mode_num,omega_n(mode_num),omega_cont,100*(1-omega_n(mode_num)/omega_cont));

    nexttile;
    hold on; box on; grid on;
    cont_plot = plot(x_fine,continuous_mode(x_fine,mode_num),'-','Color',[.9 .15 .05],'LineWidth',2.5);
    disc_plot = plot(xlist,V,'o-','Color',[0 .25 .85],'MarkerFaceColor',[0 .25 .85], ...
        'LineWidth',1.5,'MarkerSize',6);
    xlim([0,L]);
    ylim([-1.3,1.3]);
    xlabel('Position Along String, $x$ (-)','Interpreter','latex');
    ylabel(sprintf('Mode Shape, $X_%d(x)$ (-)',mode_num),'Interpreter','latex');
    title(sprintf('%d Masses: $\\omega_%d$ = %.3f vs. %.3f Continuous',num_masses,mode_num, ...
        omega_n(mode_num),omega_cont),'Interpreter','latex','FontSize',16);
    set(gca,'TickLabelInterpreter','latex','FontSize',14);
end
title(tl,sprintf('Mode %d of the String: Continuous Mode Shape vs. Discrete Eigenvectors',mode_num), ...
    'Interpreter','latex','FontSize',20);

%legend goes above all four plots so it can't cover any of the data
lgd = legend([cont_plot,disc_plot],{sprintf('Continuous, $X_%d(x) = \\sin(%d\\pi x/L)$',mode_num,mode_num), ...
    'Discrete eigenvector (rescaled), with endpoints'},'Interpreter','latex', ...
    'Orientation','horizontal','FontSize',14);
lgd.Layout.Tile = 'north';
exportgraphics(fig,fullfile(fig_dir,'continuous_vs_discrete_mode_shape.png'),'Resolution',300);

%% 2) error in the discrete resonant frequency vs. number of masses
% every number of masses from the smallest that has a mode 3 up to 500
num_masses_sweep = (mode_num:500)';
freq_error = zeros(size(num_masses_sweep));
omega_cont = wave_speed*pi*mode_num/L;
for j = 1:length(num_masses_sweep)
    string_params = define_string_params(num_masses_sweep(j),0,0);
    [~,omega_n] = compute_string_modes(string_params);
    freq_error(j) = abs(omega_n(mode_num) - omega_cont)/omega_cont;
end

% error = k*n^p, only fitting past 20 masses where it's settled into a
% straight line in log space
fit_spots = num_masses_sweep >= 20;
[p_fit,k_fit] = generate_error_fit(num_masses_sweep(fit_spots),freq_error(fit_spots));
fprintf('frequency error fit (n >= 20): error = %.4f*n^(%.4f)\n',k_fit,p_fit);
for num_masses = [5, 50, 300]
    fprintf('  %d masses: relative error in omega_%d = %.3e\n',num_masses,mode_num, ...
        freq_error(num_masses_sweep == num_masses));
end

fig = figure('Color','w','Position',[100,100,1100,650]);
hold on; box on; grid on;
set(gca,'YScale','log');
error_plot = plot(num_masses_sweep,freq_error,'o','Color',[0 .25 .85],'MarkerFaceColor',[0 .25 .85],'MarkerSize',3);
fit_plot = plot(num_masses_sweep,k_fit*num_masses_sweep.^p_fit,'--','Color',[.9 .15 .05],'LineWidth',2);
xlim([0,num_masses_sweep(end)]);
xlabel('Number of Masses (-)','Interpreter','latex');
ylabel(sprintf('Relative Error in $\\omega_%d$ (-)',mode_num),'Interpreter','latex');
title(sprintf('Error in the Discrete Resonant Frequency of Mode %d vs. Number of Masses',mode_num), ...
    'Interpreter','latex');
set(gca,'TickLabelInterpreter','latex','FontSize',16);
legend([error_plot,fit_plot],{sprintf('Discrete string, $|\\omega_{%d,discrete} - %d\\pi c/L|\\,/\\,(%d\\pi c/L)$',mode_num,mode_num,mode_num), ...
    sprintf('Fit, %.3f $n^{%.3f}$ (fit for $n \\geq$ 20 masses)',k_fit,p_fit)}, ...
    'Interpreter','latex','Location','northeast','FontSize',14);
exportgraphics(fig,fullfile(fig_dir,'frequency_error_vs_num_masses.png'),'Resolution',300);

%% 3) discrete vs. continuous harmonics, one low and one high number of masses
for num_masses = [10, 300]
    string_params = define_string_params(num_masses,0,0);
    [~,omega_n] = compute_string_modes(string_params);
    harmonic_index = (1:num_masses)';
    omega_cont_list = wave_speed*pi*harmonic_index/L;

    fprintf('%d masses: harmonic 1 is %.2f%% low, the highest harmonic is %.3f of the continuous one\n', ...
        num_masses,100*(1-omega_n(1)/omega_cont_list(1)),omega_n(end)/omega_cont_list(end));

    fig = figure('Color','w','Position',[100,100,1100,650]);
    hold on; box on; grid on;
    cont_plot = plot(harmonic_index,omega_cont_list,'o','Color',[.9 .15 .05],'MarkerFaceColor',[.9 .15 .05],'MarkerSize',5);
    disc_plot = plot(harmonic_index,omega_n,'o','Color',[0 .25 .85],'MarkerFaceColor',[0 .25 .85],'MarkerSize',5);
    xlim([0,num_masses+1]);
    xlabel('Harmonic Index, $n$ (-)','Interpreter','latex');
    ylabel('Resonant Frequency, $\omega_n$ (-)','Interpreter','latex');
    title(sprintf('Harmonics of the Discrete String (%d Masses) vs. the Continuous String',num_masses), ...
        'Interpreter','latex');
    set(gca,'TickLabelInterpreter','latex','FontSize',16);
    legend([cont_plot,disc_plot],{'Continuous string, $c\pi n/L$', ...
        sprintf('Discrete string, %d masses (eig of $K$ and $M$)',num_masses)}, ...
        'Interpreter','latex','Location','northwest','FontSize',14);
    exportgraphics(fig,fullfile(fig_dir,sprintf('harmonics_%d_masses.png',num_masses)),'Resolution',300);
end
