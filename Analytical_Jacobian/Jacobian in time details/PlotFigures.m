%% 1st order forwards sint
clear
clc
% h = 0.001;
h = 1e-07;
for i = 8:8
    N = 2^i;
    % N = 768;
    t = [0:(N-1)]' * (2*pi/N);
    f_name = 'fi_N_' + string(N) + '_h_' + string(h) + '.mat';
    load(f_name);
    fig = figure;

    subplot(2, 3, 1)
    plot(t, fi(1:N, 1), 'b-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 7), 'r-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    titlename = '$N=2^{' + string(i) + '}$,h=$10^{' + string(-3) + '}$';
    title(titlename);
    legend show; grid on;
    subplot(2, 3, 4)
    plot(t, fi(1:N, 7) - fi(1:N, 1), 'k-', 'DisplayName', '$f_{t}^{+}-f_{t}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    legend show; grid on;

    subplot(2, 3, 2)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 7), 'ro-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    ylim([-0.003, 0.003]);
    legend off; grid on;
    subplot(2, 3, 5)
    plot(t, fi(1:N, 7) - fi(1:N, 1), 'ko-', 'DisplayName', '$f_{t}^{+}-f_{t}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    legend off; grid on;

    subplot(2, 3, 3)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 7), 'ro-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    ylim([-0.0055, 0.0015]);
    legend off; grid on;
    subplot(2, 3, 6)
    plot(t, fi(1:N, 7) - fi(1:N, 1), 'ko-', 'DisplayName', '$f_{t}^{+}-f_{t}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    legend off; grid on;

    figWidth = 38;
    figHeight = 21;
    
    dpi = 300;
    outputFile = 'N_' + string(N) + '_h_' + string(h) + '_Forwards.png';
    set(fig, 'Units', 'centimeters');
    pos = get(fig, 'Position');
    set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);
    
    % Set background color
    set(fig, 'Color', 'white');
    
    % Export PNG
    
    
    exportgraphics(fig, outputFile, ...
        'Resolution', dpi, ...
        'BackgroundColor', 'white');

end

% forces
mu = 0.8;
fig = figure;
for i = 1:3
    subplot(2, 3, i)
    plot(t, mu * fi(N + 1:end, 1), 'k--', 'LineWidth', 2, 'DisplayName', '$\mu f_n$'), hold on;
    plot(t, - mu * fi(N + 1:end, 1), 'k--', 'LineWidth', 2, 'DisplayName', '$\mu f_n$'), hold on;
    plot(t, fi(1:N, 1), 'b-', 'LineWidth', 2, 'DisplayName', '$f_t$'), hold on;
    title(titlename);
    legend show;
    subplot(2, 3, i + 3)
    plot(t, mu * fi(N + 1:end, 7), 'k--', 'LineWidth', 2, 'DisplayName', '$\mu f_n^+$'), hold on;
    plot(t, - mu * fi(N + 1:end, 7), 'k--', 'LineWidth', 2, 'DisplayName', '$\mu f_n^+$'), hold on;
    plot(t, fi(1:N, 7), 'r-', 'LineWidth', 2, 'DisplayName', '$f_t^+$'), hold on;
    legend show;
end

figWidth = 38;
figHeight = 21;
% fig = figure(2);
dpi = 300;
outputFile = 'N_' + string(N) + '_h_' + string(h) + '_Forces.png';
set(fig, 'Units', 'centimeters');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);

% Set background color
set(fig, 'Color', 'white');

% Export PNG


exportgraphics(fig, outputFile, ...
    'Resolution', dpi, ...
    'BackgroundColor', 'white');
%% order 2
clear
clc
h = 0.001;
for i = 15:15
    N = 2^i;
    t = [0:(N-1)]' * (2*pi/N);
    f_name = 'fi_N_' + string(N) + '_h_' + string(h) + '_order2.mat';
    load(f_name);
    fig = figure;

    subplot(2, 3, 1)
    plot(t, fi(1:N, 1), 'b-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 12), 'r-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    plot(t, fi(1:N, 13), 'k-', 'DisplayName', '$f_{t}^{-}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    titlename = '$N=2^{' + string(i) + '}$,h=$10^{' + string(-3) + '}$';
    title(titlename);
    legend show; grid on;
    subplot(2, 3, 4)
    plot(t, fi(1:N, 12) - fi(1:N, 13), 'k-', 'DisplayName', '$f_{t}^{+}-f_{t}^{-}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    legend show; grid on;

    subplot(2, 3, 2)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 12), 'ro-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    plot(t, fi(1:N, 13), 'ko-', 'DisplayName', '$f_{t}^{-}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    ylim([-0.003, 0.003]);
    legend off; grid on;
    subplot(2, 3, 5)
    plot(t, fi(1:N, 12) - fi(1:N, 13), 'ko-', 'DisplayName', '$f_{t}^{+}-f_{t}^{-}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    legend off; grid on;

    subplot(2, 3, 3)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 12), 'ro-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    plot(t, fi(1:N, 13), 'ko-', 'DisplayName', '$f_{t}^{-}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    ylim([-0.0055, 0.0015]);
    legend off; grid on;
    subplot(2, 3, 6)
    plot(t, fi(1:N, 12) - fi(1:N, 13), 'ko-', 'DisplayName', '$f_{t}^{+}-f_{t}^{-}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    legend off; grid on;

    figWidth = 38;
    figHeight = 21;
    
    dpi = 300;
    outputFile = 'N_' + string(N) + '_h_' + string(h) + '_Central.png';
    set(fig, 'Units', 'centimeters');
    pos = get(fig, 'Position');
    set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);
    
    % Set background color
    set(fig, 'Color', 'white');
    
    % Export PNG
    
    
    exportgraphics(fig, outputFile, ...
        'Resolution', dpi, ...
        'BackgroundColor', 'white');

end

%% 1st order backwards
clear
clc
h = 0.001;
for i = 15:15
    N = 2^i;
    t = [0:(N-1)]' * (2*pi/N);
    f_name = 'fi_N_' + string(N) + '_h_' + string(h) + '_.mat';
    load(f_name);
    fig = figure;

    subplot(2, 3, 1)
    plot(t, fi(1:N, 1), 'b-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 7), 'k-', 'DisplayName', '$f_{t}^{-}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    titlename = '$N=2^{' + string(i) + '}$,h=$10^{' + string(-3) + '}$';
    title(titlename);
    legend show; grid on;
    subplot(2, 3, 4)
    plot(t, fi(1:N, 1) - fi(1:N, 7), 'k-', 'DisplayName', '$f_{t}-f_{t}^{-}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    legend show; grid on;

    subplot(2, 3, 2)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 7), 'ko-', 'DisplayName', '$f_{t}^{-}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    ylim([-0.003, 0.003]);
    legend off; grid on;
    subplot(2, 3, 5)
    plot(t, fi(1:N, 1) - fi(1:N, 7), 'ko-', 'DisplayName', '$f_{t}-f_{t}^{-}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    legend off; grid on;

    subplot(2, 3, 3)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 7), 'ko-', 'DisplayName', '$f_{t}^{-}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    ylim([-0.004, 0.004]);
    legend off; grid on;
    subplot(2, 3, 6)
    plot(t, fi(1:N, 1) - fi(1:N, 7), 'ko-', 'DisplayName', '$f_{t}-f_{t}^{-}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    legend off; grid on;

    figWidth = 38;
    figHeight = 21;
    
    dpi = 300;
    outputFile = 'N_' + string(N) + '_h_' + string(h) + '_Backwards.png';
    set(fig, 'Units', 'centimeters');
    pos = get(fig, 'Position');
    set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);
    
    % Set background color
    set(fig, 'Color', 'white');
    
    % Export PNG
    
    
    exportgraphics(fig, outputFile, ...
        'Resolution', dpi, ...
        'BackgroundColor', 'white');

end


%% 1st order forwards cost
clear
clc
h = 0.001;
for i = 10:15
    N = 2^i;
    t = [0:(N-1)]' * (2*pi/N);
    f_name = 'fi_N_' + string(N) + '_h_' + string(h) + '.mat';
    load(f_name);
    fig = figure;

    subplot(2, 3, 1)
    plot(t, fi(1:N, 1), 'b-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 6), 'r-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    titlename = '$N=2^{' + string(i) + '}$,h=$10^{' + string(-3) + '}$';
    title(titlename);
    legend show; grid on;
    subplot(2, 3, 4)
    plot(t, fi(1:N, 6) - fi(1:N, 1), 'k-', 'DisplayName', '$f_{t}^{+}-f_{t}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    legend show; grid on;

    subplot(2, 3, 2)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 6), 'ro-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    ylim([-0.003, 0.003]);
    legend off; grid on;
    subplot(2, 3, 5)
    plot(t, fi(1:N, 6) - fi(1:N, 1), 'ko-', 'DisplayName', '$f_{t}^{+}-f_{t}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    legend off; grid on;

    subplot(2, 3, 3)
    plot(t, fi(1:N, 1), 'bo-', 'DisplayName', '$f_{t}$', 'LineWidth', 2), hold on;
    plot(t, fi(1:N, 6), 'ro-', 'DisplayName', '$f_{t}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    ylim([-0.0055, 0.0015]);
    legend off; grid on;
    subplot(2, 3, 6)
    plot(t, fi(1:N, 6) - fi(1:N, 1), 'ko-', 'DisplayName', '$f_{t}^{+}-f_{t}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    legend off; grid on;

    figWidth = 38;
    figHeight = 21;
    
    dpi = 300;
    outputFile = 'N_' + string(N) + '_h_' + string(h) + '_Forwards_cos.png';
    set(fig, 'Units', 'centimeters');
    pos = get(fig, 'Position');
    set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);
    
    % Set background color
    set(fig, 'Color', 'white');
    
    % Export PNG
    
    
    exportgraphics(fig, outputFile, ...
        'Resolution', dpi, ...
        'BackgroundColor', 'white');

end
%% fn
clear
clc
% h = 0.001;
h = 1e-7;
for i = 8:8
    N = 2^i;
    t = [0:(N-1)]' * (2*pi/N);
    f_name = 'fi_N_' + string(N) + '_h_' + string(h) + '.mat';
    load(f_name);
    fig = figure;

    subplot(2, 3, 1)
    plot(t, fi(N + 1:end, 1), 'b-', 'DisplayName', '$f_{n}$', 'LineWidth', 2), hold on;
    plot(t, fi(N + 1:end, 7), 'r-', 'DisplayName', '$f_{n}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    titlename = '$N=2^{' + string(i) + '}$,h=$10^{' + string(-3) + '}$';
    title(titlename);
    legend show; grid on;
    subplot(2, 3, 4)
    plot(t, fi(N + 1:end, 7) - fi(N + 1:end, 1), 'k-', 'DisplayName', '$f_{n}^{+}-f_{n}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([0, 7]);
    legend show; grid on;

    subplot(2, 3, 2)
    plot(t, fi(N + 1:end, 1), 'bo-', 'DisplayName', '$f_{n}$', 'LineWidth', 2), hold on;
    plot(t, fi(N + 1:end, 7), 'ro-', 'DisplayName', '$f_{n}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    % xlim([pi/3 - 0.002, pi/3 + 0.002]);
    ylim([-0.003, 0.003]);
    legend off; grid on;
    subplot(2, 3, 5)
    plot(t, fi(N + 1:end, 7) - fi(N + 1:end, 1), 'ko-', 'DisplayName', '$f_{n}^{+}-f_{n}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([pi/3 - 0.002, pi/3 + 0.002]);
    legend off; grid on;

    subplot(2, 3, 3)
    plot(t, fi(N + 1:end, 1), 'bo-', 'DisplayName', '$f_{n}$', 'LineWidth', 2), hold on;
    plot(t, fi(N + 1:end, 7), 'ro-', 'DisplayName', '$f_{n}^{+}$', 'LineWidth', 2);
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    % xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    ylim([-0.0055, 0.0015]);
    legend off; grid on;
    subplot(2, 3, 6)
    plot(t, fi(N + 1:end, 7) - fi(N + 1:end, 1), 'ko-', 'DisplayName', '$f_{n}^{+}-f_{n}$', 'LineWidth', 2), hold on;
    xticks([0, pi/3, 5*pi/3, 2*pi]);
    xticklabels({'$0$','$\frac{\pi}{3}$','$\frac{5\pi}{3}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlim([5*pi/3 - 0.004, 5*pi/3 + 0.003]);
    legend off; grid on;

    figWidth = 38;
    figHeight = 21;
    
    dpi = 300;
    outputFile = 'N_' + string(N) + '_h_' + string(h) + '_Forwards_fn.png';
    set(fig, 'Units', 'centimeters');
    pos = get(fig, 'Position');
    set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);
    
    % Set background color
    set(fig, 'Color', 'white');
    
    % Export PNG
    
    
    exportgraphics(fig, outputFile, ...
        'Resolution', dpi, ...
        'BackgroundColor', 'white');

end
