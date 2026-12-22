%% Coulomb friction of dummy fucntion 2 dofs
clear
clc
% close all
eps = [];
h = 10^(-3);
order = 2;
h_con = [];
N = 2^15;
H = 1;
dt = 2 * pi / N;
t = (0:(N-1)) * 2 * pi / N;
t = t';
% xn = ones(N, 1);
% xn = - 4 * sin(sin(t)) + 1; % separation to stick
% xt = 2 * exp(cos(t + 1)) - 3; % separation to stick
% xn = 2 * exp(cos(t)) - 0.5; % slip to stick
% xn = 2 * exp(cos(t)) - 0.75; % separation to slip
% xt = 2 * sin(sin(t)); % slip to stick

% xt = 1.05  * sin(2 .* exp(cos(t))); % tangent case1
% xt = 1.00 * sin(sin(t)) ./ sin(1); % tangent case2
% xt = 0.5 * sin(sin(t)) ./ sin(1) + 0.5; % tangent case3 only one side

% plot w for the paper (kt = 1, kn = 2, mu = 0.5)
% pure stick
% xn = 2*ones(N, 1); % pure stick
% xt = sin(sin(t)); % pure stick
% simple x
% xn = 2*ones(N, 1); % pure stick
% xt = sin(t); % pure stick

% slip to stick
% xn = 2 * exp(cos(t)) - 0.5; % slip to stick
% xt = 2 * sin(sin(t)); % slip to stick
% simple x
% xn = 2.5 * cos(t) + 3; % slip to stick
% xt = 3 * sin(t); % slip to stick

% gap to stick
% xn = - 4 * sin(sin(t)) + 1; % separation to stick
% xt = 2 * exp(cos(t + 1)) - 3; % separation to stick
% simple x
% xn = - 10 * cos(t) + 3; % separation to stick
% xt = - sin(t); % separation to stick
xn = - 1 * cos(t) + 0.5; % separation to stick % (kt = 1, kn = 500 or 8, mu = 0.8)
xt = 2 * cos(t); % separation to stick
% xn = - 1 * cos(t) + 0.5; % separation to stick % (kt = 1, kn = 5, mu = 0.8)
% xt = 1 * cos(t); % separation to stick
x = [xt, xn];



kt = 1;
kn = 8;
mu = 0.8;
w =  0;
xn0 = 0; % normal pre-displacement

nloop = 2;
N_ = 16; t_ = (0:(N_-1)) * 2 * pi / N_;
[E, EH] = fft_matrices(N, H); [E_, EH_] = fft_matrices(N_, H);
X = EH * x;
xpr = E * X; xpr_ = E_ * X;
dX = dXinFourier(X, H);
dx = E * dX;
X = X(:);
[Ft, wt, Mft, dxdnt] = gf_2dofs(xpr, kn, xn0, mu, kt, w, nloop);


[Ft_, wt_, ~, ~] = gf_2dofs(xpr_, kn, xn0, mu, kt, w, nloop);

tic;
        [JNL_A, JNLt_A] = HBMJACOB_analytical_gf_2dofs_2(dx, kn, mu, kt, H, N, Mft, dxdnt);
        
toc;
        % eps_a = norm(JNL_A - JNL_A_2) / norm(JNL_A_2);

tic;
        [JNL_N, JNLt_Standard_NormalN] = HBMJACOB_numerical_gf_2dofs_2(X, kn, xn0, mu, kt, w, H, N, nloop, h, order);
        % eps_n = norm(JNL_N - JNL_N_2) / norm(JNL_N_2);
toc;


eps_22 = norm(JNL_A - JNL_N) / norm(JNL_A);
dxdn = dxdnt(find(dxdnt(:,1) == 1),2)
function dX = dXinFourier(X, H)
    dX = zeros(size(X));
    for i = 1:H
        dX(2 * i, :) =  i .* X(2 * i + 1, :);
        dX(2 * i + 1, :) =  -i .* X(2 * i, :);
    end

end

%%
figure; % displacement & forces
yyaxis left
plot(t, x(:, 1), 'LineWidth', 2, 'DisplayName', '$x_t$'), hold on;
ylabel('Tangential Displacement $x_t$')
yyaxis right
plot(t, Ft(end-N+1:end, 1), 'LineWidth', 2, 'DisplayName', '$f_t$'), grid on;
ylabel('Tangential Force $f_t$')
legend show
title('Tangential displacement and force');
xticks([0:pi/2:2*pi]);
xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
set(gca,'TickLabelInterpreter','latex');
xlim([0, 7]);

figure; % displacement & forces
yyaxis left
plot(t, x(:, 2), 'LineWidth', 2, 'DisplayName', '$x_n$'), hold on;
ylabel('Normal Displacement $x_n$')
yyaxis right
plot(t, Ft(end-N+1:end, 2), 'LineWidth', 2, 'DisplayName', '$f_n$'), grid on;
ylabel('Normal Force $f_n$')
legend show
title('Normal displacement and force');
xticks([0:pi/2:2*pi]);
xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
set(gca,'TickLabelInterpreter','latex');
xlim([0, 7]);

figure; % displacement
yyaxis right
plot(t, x(:, 1), 'LineWidth', 2, 'DisplayName', '$x_t$', 'Marker', '*'), hold on;
ylabel('Tangential Displacement $x_t$')
% ylim([-1.2, 1.2]);
yyaxis left
plot(t, x(:, 2), 'LineWidth', 2, 'DisplayName', '$x_n$', 'Marker', 'o'), hold on;
ylabel('Normal Displacement $x_n$')
grid on;
legend show
title('Displacement');
xticks([0:pi/2:2*pi]);
xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
set(gca,'TickLabelInterpreter','latex');
xlim([0, 7]);

figure; % displacement
plot(t, x(:, 1), 'LineWidth', 2, 'DisplayName', '$x_t$', 'LineStyle', '-', 'Color', 'k'), hold on;
plot(t, x(:, 2), 'LineWidth', 2, 'DisplayName', '$x_n$', 'LineStyle', '-', 'Color', 'r'), hold on;
yline(0, 'k-', 'LineWidth', 1);
plot(acos(0.3), 0, 'Marker', 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'LineStyle', 'none'), hold on;
plot(acos(0.3), -sin(acos(0.3)), 'Marker', 'o', 'Color', 'b', 'MarkerFaceColor', 'b', 'LineStyle', 'none'), hold on;
plot(t_, xpr_(:, 1), 'Marker', 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'LineStyle', 'none'), hold on;
plot(t_, xpr_(:, 2), 'Marker', 'o', 'Color', 'r', 'MarkerFaceColor', 'r', 'LineStyle', 'none'), hold on;
ylabel('Displacements')
grid on;
legend show
title('Displacement');
xticks([0:pi/2:2*pi]);
xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
set(gca,'TickLabelInterpreter','latex');
xlim([0, 7]);

figure; % displacement
N_ = 16; t_ = (0:(N_-1)) * 2 * pi / N_;
[E_, EH_] = fft_matrices(N_, H);
X = EH * x;
xpr_ = E_ * X;
yyaxis right
plot(t, x(:, 1), 'LineWidth', 2, 'DisplayName', '$x_t$', 'LineStyle', '-', 'Color', 'b'), hold on;
plot(acos(0.3), -sin(acos(0.3)), 'Marker', 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'LineStyle', 'none'), hold on;
plot(t_, xpr_(:, 1), 'Marker', 'o', 'Color', 'b', 'MarkerFaceColor', 'b', 'LineStyle', 'none'), hold on;
xlim([0.75,1.7]);
yticklabels([]);
yticks([]);
ylim([-1.1,-0.65]);
ax = gca;
ax.YColor = 'k';
plot([t_(3), t_(3)], [xpr_((3), 1), -10], 'k-', 'LineWidth', 0.5);
yyaxis left
plot(t, x(:, 2), 'LineWidth', 2, 'DisplayName', '$x_n$', 'LineStyle', '-', 'Color', 'r'), hold on;
yline(0, 'k-', 'LineWidth', 1);
plot(acos(0.3), 0, 'Marker', 'o', 'Color', 'k', 'MarkerFaceColor', 'k', 'LineStyle', 'none'), hold on;
plot(t_, xpr_(:, 2), 'Marker', 'o', 'Color', 'r', 'MarkerFaceColor', 'r', 'LineStyle', 'none'), hold on;
plot([t_(4), t_(4)], [xpr_((4), 2), -10], 'k-', 'LineWidth', 0.5);
plot([t_(5), t_(5)], [xpr_((5), 2), -10], 'k-', 'LineWidth', 0.5);
plot([acos(0.3), acos(0.3)], [0, -10], 'k--', 'LineWidth', 0.5);
ylabel('$x_{t}$, $x_{n}$')
yticks([0]);
yticklabels(['0']);
ylim([-8,4]);
ax = gca;
ax.YColor = 'k';
grid off;
% legend show
% title('Displacement');
xticks([t_(3:4), acos(0.3), t_(5)]);
xticklabels({'$t_{j-1}$','$t_{j}$','$t^{*}$','$t_{j+1}$'})
set(gca,'TickLabelInterpreter','latex');

%% calculate G(X+h)
% a(:, 1) = Mft(1, 1, end - N + 1:end);
% c(:, 1) = Mft(3, 1, end - N + 1:end);
% Ftemp = fftFt(X, kn, xn0, mu, kt, wt(end), H, N, nloop);
% A_Ft = [a, Ftemp(1:N)];
% A_Fn = [c, Ftemp(N + 1:end)];
% DX = zeros(2 * (2*H+1), 1);
% h = 10^(-7);
% for i = 1:size(X, 1)
%     Xplus = X;
%     Xplus(i) = Xplus(i) + h;
%     F_plus_i = fftFt(Xplus, kn, xn0, mu, kt, wt(end), H, N, nloop);
% 
%     A_Ft = [A_Ft, F_plus_i(1:N)];
%     A_Fn = [A_Fn, F_plus_i(N + 1:end)];
% end
% DFt = (A_Ft(:, 3:end) - A_Ft(:, 2)) ./ h;
% DFn = (A_Fn(:, 3:end) - A_Fn(:, 2)) ./ h;
% 
% % check the xn after cos0 perturbation
% XN = X(2*H+2:end);
% XNt = E * XN;
% figure;
% plot(t, xn, 'k-'), hold on;
% plot(t, XNt, 'b-'), hold on;
% % legend('xn', 'XNt');
% XNp = XN;
% XNp(1) = XNp(1) + h;
% XNpt = E * XNp;
% plot(t, XNpt, 'r--'), grid on;
% legend('xn', 'XNt', 'XNpt');
% 
% dXNt = XNpt - XNt;
% 
% Fnt = NormalForces(xn, kn, 0);
% FNt = NormalForces(XNt, kn, 0);
% FNpt = NormalForces(XNpt, kn, 0);

%%
set(0, 'DefaultTextInterpreter', 'latex')
set(0, 'DefaultLegendInterpreter', 'latex')
set(0, 'DefaultAxesTickLabelInterpreter', 'latex')
set(0, 'DefaultAxesFontSize',16)
set(0, 'DefaultFigurePosition', [500, 500, 600, 450]);
set(0, 'DefaultFigureColor', 'w');
%% w in discrete slip to stick 3.1
figure; % ('Units','centimeters','Position',[2, 2, 6, 4.5]);
% plot(T, wp, 'k--', 'LineWidth', 2, 'DisplayName', '$w^+$'), hold on;
plot(T, wm, 'r--', 'LineWidth', 2, 'DisplayName', '$w^-$'), hold on;
plot(T(1:11470), wt(1:11470), 'b-', 'LineWidth', 2, 'DisplayName', '$w$'), hold on;
N_ = 40; T_ = (0:(N_-1)) * 2 * pi / N_;
[E_, EH_] = fft_matrices(N_, H);
X = EH * x;
xpr_ = E_ * X;
wm_ = xpr_(:, 1) - mu * kn / kt * max(xpr_(:, 2), 0);
[Ft_, wt_, ~, ~] = gf_2dofs(xpr_, kn, xn0, mu, kt, w, nloop);
plot(T_(15:N_), wt_(15:N_), 'b-', 'LineWidth', 2, 'DisplayName', '$w$','Marker','o','MarkerFaceColor','b'), hold on;
plot(T_(1:14), wm_(1:14), 'Color', 'b', 'LineStyle','none','Marker','o','MarkerFaceColor','b'), hold on;
plot(T_(16:N_), wm_(16:N_), 'Color', 'r', 'LineStyle','none','Marker','o','MarkerFaceColor','r'), hold on;
t = pi - atan(1.2);
w_ = 3 * sin(t) - 2.5*cos(t) - 3;
% plot(t, w_, 'ko', 'MarkerFaceColor','k');
stem(t, w_, 'ko--', 'MarkerFaceColor','k');
grid off;
% legend show;
xlim([2.005       2.5378]);
ylim([0.77885      0.94229]);
% xlabel('Time');
ylabel('$w$');
% xticks([0:pi/2:4*pi]);
% xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$',...
%     '$\frac{5\pi}{2}$','$3\pi$','$\frac{7\pi}{2}$','$4\pi$'})
% set(gca,'TickLabelInterpreter','latex');
% xticklabels([]);
yticklabels([]);
% xticks([]);
yticks([]);
xticks([T_(14:15), t, T_(16:17)]);
xticklabels({'$t_{j-1}$','$t_{j}$','$t^{*}$','$t_{j+1}$','$t_{j+2}$'})
%%% Draw each trapezoid
for i = 13:17

    X = [T_(i), T_(i)];
    Y = [0, wt_(i)];

    plot(X, Y, 'k-', 'LineWidth', 0.5);
    % fill(X, Y, 'b', ...
    %     'FaceAlpha', 0.05, ...
    %     'EdgeColor', 'b');

end
plot(T_(15), wt_(15),'bo', 'MarkerSize',12, 'LineWidth', 2);
%% w in discrete slip to stick 3.0
T = t; xplot = x;
for i = 1:nloop - 1
    Tend = T(end);
    T = [T; t + Tend + dt];

    xplot = [xplot; x];
end
wp = xplot(:, 1) + mu * kn / kt * max(xplot(:, 2), 0);
wm = xplot(:, 1) - mu * kn / kt * max(xplot(:, 2), 0);
w_max = min(wp);
w_min = max(wm);
figure; % ('Units','centimeters','Position',[2, 2, 6, 4.5]);
% plot(T, wp, 'k--', 'LineWidth', 2, 'DisplayName', '$w^+$'), hold on;
plot(T, wm, 'r--', 'LineWidth', 2, 'DisplayName', '$w^-$'), hold on;
plot(T(1:11265), wt(1:11265), 'b-', 'LineWidth', 2, 'DisplayName', '$w$'), hold on;
N_ = 32; T_ = (0:(N_-1)) * 2 * pi / N_;
[E_, EH_] = fft_matrices(N_, H);
X = EH * x;
xpr_ = E_ * X;
wm_ = xpr_(:, 1) - mu * kn / kt * max(xpr_(:, 2), 0);
[Ft_, wt_, ~, ~] = gf_2dofs(xpr_, kn, xn0, mu, kt, w, nloop);
plot(T_(12:N_), wt_(12:N_), 'b-', 'LineWidth', 2, 'DisplayName', '$w$','Marker','o','MarkerFaceColor','b'), hold on;
plot(T_(1:13), wm_(1:13), 'Color', 'b', 'LineStyle','none','Marker','o','MarkerFaceColor','b'), hold on;
plot(T_(14:N_), wm_(14:N_), 'Color', 'r', 'LineStyle','none','Marker','o','MarkerFaceColor','r'), hold on;
t = pi - atan(1.2);
w_ = 3 * sin(t) - 2.5*cos(t) - 3;
% plot(t, w_, 'ko', 'MarkerFaceColor','k');
stem(t, w_, 'ko--', 'MarkerFaceColor','k');
grid off;
% legend show;
xlim([0, 4*pi]);
% xlabel('Time');
ylabel('$w$');
% xticks([0:pi/2:4*pi]);
% xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$',...
%     '$\frac{5\pi}{2}$','$3\pi$','$\frac{7\pi}{2}$','$4\pi$'})
% set(gca,'TickLabelInterpreter','latex');
% xticklabels([]);
yticklabels([]);
% xticks([]);
yticks([]);
xticks([T_(11:12), t, T_(13:14)]);
xticklabels({'$t_{j-1}$','$t_{j}$','$t^{*}$','$t_{j+1}$','$t_{j+2}$'})
% Draw each trapezoid
for i = 1:N_

    X = [T_(i), T_(i)];
    Y = [0, wt_(i)];

    plot(X, Y, 'k-', 'LineWidth', 0.5);
    % fill(X, Y, 'b', ...
    %     'FaceAlpha', 0.05, ...
    %     'EdgeColor', 'b');

end

%%
T = t; xplot = x;
for i = 1:nloop - 1
    Tend = T(end);
    T = [T; t + Tend + dt];

    xplot = [xplot; x];
end

figure;
Mftplot(:, 1) = Mft(1,1,end-N+1:end);
Mftplot(:, 2) = Mft(2,1,end-N+1:end);
Mftplot(:, 3) = Mft(3,1,end-N+1:end);
subplot(3,1,1)
plot(t, Mftplot(:,1), '.'), grid on;
% xlim(T([end-N+1,end]));
title('stick condition');
ylim([-1.2, 1.2]);

subplot(3,1,2)
plot(t, Mftplot(:,2), '.'), grid on;
% xlim(T([end-N+1,end]));
title('slip condition');
ylim([-1.2, 1.2]);

subplot(3,1,3)
plot(t, Mftplot(:,3), '.'), grid on;
% xlim(T([end-N+1,end]));
title('contact condition');
ylim([-1.2, 1.2]);

figure; % friction forces
plot(t, mu * Ft(end-N+1:end,2), 'k--', 'LineWidth', 2), hold on;
plot(t, - mu * Ft(end-N+1:end,2), 'r--', 'LineWidth', 2), hold on;
plot(t, Ft(end-N+1:end, 1), 'b-', 'LineWidth', 2), hold on;
legend("$\mu f_n$", "$-\mu f_n$", "$f_t$");
% ylim(1.2 * [min(-mu * Ft(:,2)), max(mu * Ft(:,2))]);
% xlim(T([end-N+1,end]));
% title('friction forces');
grid on;
xticks([0:pi/2:2*pi]);
xticklabels({'$0$','$\pi /2$','$\pi$','$3\pi /2$','$2\pi$'})
set(gca,'TickLabelInterpreter','latex');
xlim([0, 6.5]);
xlabel('$\Omega t$');


figure; % hysteresis cycle
plot(xplot(:, 1), Ft(:, 1), 'b-', 'LineWidth', 2);
% title('hysteresis cycle');
xlabel('$x_t$');
ylabel('$f_t$');
grid on;


figure; % ('Units','centimeters','Position',[2, 2, 6, 4.5]);
% subplot(3,1,1)
wp = xplot(:, 1) + mu * kn / kt * max(xplot(:, 2), 0);
wm = xplot(:, 1) - mu * kn / kt * max(xplot(:, 2), 0);
w_max = min(wp);
w_min = max(wm);
plot(T, wp, 'k--', 'LineWidth', 2, 'DisplayName', '$w^+$'), hold on;
plot(T, wm, 'r--', 'LineWidth', 2, 'DisplayName', '$w^-$'), hold on;
plot(T, wt, 'b-', 'LineWidth', 2, 'DisplayName', '$w$'), hold on;
grid on;
% plot(t, x, 'LineWidth', 2), hold on;
% plot(T, [x(:,1); x(:,1)], 'LineWidth', 2, 'DisplayName', 'x1'), hold on;
% plot(T, [x(:,2); x(:,2)], 'LineWidth', 2, 'DisplayName', 'xn'), hold on;
% plot(T, w_max * ones(size(T)), 'b-', 'LineWidth', 2, 'HandleVisibility','off');
% plot(T, w_min * ones(size(T)), 'b-', 'LineWidth', 2, 'HandleVisibility','off');
legend show;
% annotation('doublearrow', [0.25, 0.25], [(w_min + 5)/10, (w_max + 5)/10]);
% quiver(5, 0, 0, w_max, 0, 'MaxHeadSize', 0.5, 'LineWidth', 1.5, 'Color', 'b', 'HandleVisibility','off');
% quiver(5, 0, 0, w_min, 0, 'MaxHeadSize', 0.5, 'LineWidth', 1.5, 'Color', 'b', 'HandleVisibility','off');
% ylim([-3, 3]);
xlim([0, 4*pi]);
% text(5.5,0,'$w_0$','Interpreter','latex', 'Color','b', 'FontSize', 16);
% title('displacement');
xlabel('Time');
ylabel('Displacement');
xticks([0:pi/2:4*pi]);
xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$',...
    '$\frac{5\pi}{2}$','$3\pi$','$\frac{7\pi}{2}$','$4\pi$'})
set(gca,'TickLabelInterpreter','latex');

figure; % w changes in last cycle
plot(t, wp(end-N+1:end, 1), 'k--', 'LineWidth', 2, 'DisplayName', '$w^+$'), hold on;
plot(t, wm(end-N+1:end, 1), 'r--', 'LineWidth', 2, 'DisplayName', '$w^-$'), hold on;
plot(t, wt(end-N+1:end, 1), 'b-', 'LineWidth', 2, 'DisplayName', '$w$'), hold on;
grid on;
legend show;
% ylim(1.2 * [min(-mu * Ft(:,2)), max(mu * Ft(:,2))]);
% xlim(T([end-N+1,end]));
% title('friction forces');
grid on;
xticks([0:pi/2:2*pi]);
% xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
xticklabels({'$0$','$\pi /2$','$\pi$','$3\pi /2$','$2\pi$'})
set(gca,'TickLabelInterpreter','latex');
xlim([0, 6.5]);
xlabel('$\Omega t$');

%%
figure;
tiledlayout(2,1,'TileSpacing','compact','Padding','compact')

nexttile
wp = xplot(:, 1) + mu * kn / kt * max(xplot(:, 2), 0);
wm = xplot(:, 1) - mu * kn / kt * max(xplot(:, 2), 0);
plot(T, wp, 'k--', 'LineWidth', 2), hold on;
plot(T, wm, 'r--', 'LineWidth', 2), hold on;
plot(T, wt, 'b-', 'LineWidth', 2), hold on;
legend('$w1$', '$w2$', '$w3$', 'Interpreter','latex');
grid on;
% xlim(T([end-2*N+1,end]));
xlim(T([end-N+1,end]));

nexttile
plot(T, Ft(:, 1), 'LineWidth', 2), hold on;
plot(T, mu * Ft(:,2), 'k-', 'LineWidth', 2), hold on;
plot(T, - mu * Ft(:,2), 'k-', 'LineWidth', 2), hold on;
legend("T", "mu*Fn", "-mu*Fn");
ylim(1.2 * [min(-mu * Ft(:,2)), max(mu * Ft(:,2))]);
% xlim(T([end-2*N+1,end]));
xlim(T([end-N+1,end]));
grid on;

%%
figure; % friction forces
plot(t, mu * Ft(118:373, 2), 'b--', 'LineWidth', 2), hold on;
plot(t, - mu * Ft(118:373, 2), 'r--', 'LineWidth', 2), hold on;
plot(t, Ft(118:373, 1), 'k-', 'LineWidth', 2), hold on;
legend("$\mu f_n$", "$-\mu f_n$","$f_t$");
% ylim(1.2 * [min(-mu * Ft(:,2)), max(mu * Ft(:,2))]);
% xlim(T([end-N+1,end]));
title('friction forces');
grid on;
xticks([0:pi/2:2*pi]);
xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
set(gca,'TickLabelInterpreter','latex');

% Set figure size
set(figure(1), 'Units', 'centimeters');
pos = get(figure(1), 'Position');
set(figure(1), 'Position', [pos(1), pos(2), 20, 10]);

% Set background color
set(figure(1), 'Color', 'white');

% Export PNG
exportgraphics(figure(1), 'Friction_Diagram.png', ...
    'Resolution', 300, ...
    'BackgroundColor', 'white');

%%
dTdxt_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 1:2*H+1);
dTdxn_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 2*H+2:end);

dTdxt_time_AN = JNLt_A(1:N, 1:2*H+1);
dTdxn_time_AN = JNLt_A(1:N, 2*H+2:end);

% num = 18;
for i = 1:3
    fig = figure; %('PaperOrientation','landscape','PaperUnits','centimeters','PaperPosition', 100 * [0 0 29.7 21], 'PaperSize',[29.7 21] * 100);
    
    fig.WindowState = 'maximized';
    
    % set(fig,'PaperUnits','centimeters');
    % set(fig,'PaperSize',[29.7 21]);
    % set(fig,'PaperPosition',[0 0 29.7 21]);
    
    subplot(2,2,1)
    plot(t, dTdxt_time__Standard_NormalN(:, i), 'LineWidth', 2), hold on
    grid on
    plot(t, dTdxt_time_AN(:, i), 'LineWidth', 2)
    legend('dTdxt Nu', 'dTdxt An');
    if i == 1
        titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' +'cos0';
    elseif mod(i, 2) == 0
        titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' +'cos' + string(floor(i/2));
    else
        titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' +'sin' + string(floor(i/2));
    end
    title(titlename);

    subplot(2,2,3)
    plot(t, dTdxt_time__Standard_NormalN(:, i) - dTdxt_time_AN(:, i), 'LineWidth', 2), hold on
    legend('difference');
    grid on

    subplot(2,2,2)
    plot(t, dTdxn_time__Standard_NormalN(:, i), 'LineWidth', 2), hold on
    grid on
    plot(t, dTdxn_time_AN(:, i), 'LineWidth', 2)
    legend('dTdxn Nu', 'dTdxn An');
    
    title(titlename);

    subplot(2,2,4)
    plot(t, dTdxn_time__Standard_NormalN(:, i) - dTdxn_time_AN(:, i), 'LineWidth', 2), hold on
    legend('difference');
    grid on

    % pintname = string(titlename) + '.png';
    % set(gcf,'PaperOrientation','landscape');
    % exportgraphics(gcf, pintname,'ContentType','vector');

end
%% compare Jacobian in time, kn = 8, ASME paper
clear
J_AN = load('P_gap_to_stick_kn=8_N=64_h=1e-7_Standard.mat');
J_Corrected_NormalN  = load('P_gap_to_stick_kn=8_N=64_h=1e-7_Corrected.mat');
J_Standard_LargeN = load('P_gap_to_stick_kn=8_N=32768_h=1e-3_Standard.mat');


JNLt_Standard_NormalN = J_AN.P.JNLt_N;
JNLt_A = J_AN.P.JNLt_A;
JNLt_Corrected_NormalN = J_Corrected_NormalN.P.JNLt_N;
JNLt_Standard_LargeN = J_Standard_LargeN.P.JNLt_N;

N = J_Corrected_NormalN.P.N;
H = J_Corrected_NormalN.P.H;
t = (0:(N-1)) * 2 * pi / N;
t = t';

N_ = J_Standard_LargeN.P.N;
H_ = J_Standard_LargeN.P.H;
t_ = (0:(N_-1)) * 2 * pi / N_;
t_ = t_';

dTdxt_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 1:2*H+1);   dNdxt_time__Standard_NormalN = JNLt_Standard_NormalN(N + 1:end, 1:2*H+1);
dTdxn_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 2*H+2:end); dNdxn_time__Standard_NormalN = JNLt_Standard_NormalN(N + 1:end, 2*H+2:end);

dTdxt_time_AN = JNLt_A(1:N, 1:2*H+1);   dNdxt_time_AN = JNLt_A(N + 1:end, 1:2*H+1);
dTdxn_time_AN = JNLt_A(1:N, 2*H+2:end); dNdxn_time_AN = JNLt_A(N + 1:end, 2*H+2:end);

dTdxt_time_Corrected_NormalN = JNLt_Corrected_NormalN(1:N, 1:2*H+1);   dNdxt_time_Corrected_NormalN = JNLt_Corrected_NormalN(N + 1:end, 1:2*H+1);
dTdxn_time_Corrected_NormalN = JNLt_Corrected_NormalN(1:N, 2*H+2:end); dNdxn_time_Corrected_NormalN = JNLt_Corrected_NormalN(N + 1:end, 2*H+2:end);

dTdxt_time_Standard_LargeN = JNLt_Standard_LargeN(1:N_, 1:2*H_+1);   dNdxt_time_Standard_LargeN = JNLt_Standard_LargeN(N_ + 1:end, 1:2*H_+1);
dTdxn_time_Standard_LargeN = JNLt_Standard_LargeN(1:N_, 2*H_+2:end); dNdxn_time_Standard_LargeN = JNLt_Standard_LargeN(N_ + 1:end, 2*H_+2:end);

t_a = [0, pi/3, pi/3, 5*pi/3, 5*pi/3, 2*pi]';
dTdxn_time_A = [0, 0, -1, -1, 0, 0;...
                0, 0, -1, -1, 0, 0;...
                0, 0, -sqrt(3), -sqrt(3), 0, 0]';
for i = 1:3
    figure
    plot(t_a, dTdxn_time_A(:, i), 'k-',  'LineWidth', 2, 'DisplayName', 'Analytical'), hold on, grid on
    plot(t, dTdxn_time__Standard_NormalN(:, i),'b-.', 'LineWidth', 2, 'DisplayName', 'Standard FD, $N=64$, $h=10^{-7}$'), hold on, grid on
    plot(t_, dTdxn_time_Standard_LargeN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Standard FD, $N=2^{15}$, $h=10^{-3}$'), hold on, grid on
    plot(t, dTdxn_time_Corrected_NormalN(:, i), 'Color', [0 0.5 0], 'LineStyle', ':',  'LineWidth', 2, 'DisplayName', 'Corrected, $N=64$, $h=10^{-7}$'), hold on, grid on
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_t(t)}{\partial \mathbf{X}_{n' + string(titlename);
    ylabel(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\pi /2$','$\pi$','$3\pi /2$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
    xlabel('$\Omega t$');
end


%% compare 4 Jacobians in time, analytical, wrong and corrected Numerical, N = 2^15, h = 1e-3
clear
J_AN = load('P_gap_to_stick_Analytical_and_Numerical.mat');
J_Corrected_NormalN  = load('P_gap_to_stick_Fixed_Numerical.mat');
J_Standard_LargeN = load('P_gap_to_stick_Analytical_and_Numerical_N32768_h1e-3.mat');



JNLt_Standard_NormalN = J_AN.P.JNLt_N;
JNLt_A = J_AN.P.JNLt_A;
JNLt_Corrected_NormalN = J_Corrected_NormalN.P.JNLt_N;
JNLt_Standard = J_Standard_LargeN.P.JNLt_N;

N = J_Corrected_NormalN.P.N;
H = J_Corrected_NormalN.P.H;
t = (0:(N-1)) * 2 * pi / N;
t = t';

N_ = J_Standard_LargeN.P.N;
H_ = J_Standard_LargeN.P.H;
t_ = (0:(N_-1)) * 2 * pi / N_;
t_ = t_';

dTdxt_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 1:2*H+1);   dNdxt_time__Standard_NormalN = JNLt_Standard_NormalN(N + 1:end, 1:2*H+1);
dTdxn_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 2*H+2:end); dNdxn_time__Standard_NormalN = JNLt_Standard_NormalN(N + 1:end, 2*H+2:end);

dTdxt_time_AN = JNLt_A(1:N, 1:2*H+1);   dNdxt_time_AN = JNLt_A(N + 1:end, 1:2*H+1);
dTdxn_time_AN = JNLt_A(1:N, 2*H+2:end); dNdxn_time_AN = JNLt_A(N + 1:end, 2*H+2:end);

dTdxt_time_Corrected_NormalN = JNLt_Corrected_NormalN(1:N, 1:2*H+1);   dNdxt_time_Corrected_NormalN = JNLt_Corrected_NormalN(N + 1:end, 1:2*H+1);
dTdxn_time_Corrected_NormalN = JNLt_Corrected_NormalN(1:N, 2*H+2:end); dNdxn_time_Corrected_NormalN = JNLt_Corrected_NormalN(N + 1:end, 2*H+2:end);

dTdxt_time_Standard_LargeN = JNLt_Standard(1:N_, 1:2*H_+1);   dNdxt_time_Standard_LargeN = JNLt_Standard(N_ + 1:end, 1:2*H_+1);
dTdxn_time_Standard_LargeN = JNLt_Standard(1:N_, 2*H_+2:end); dNdxn_time_Standard_LargeN = JNLt_Standard(N_ + 1:end, 2*H_+2:end);

for i = 1:3
    fig = figure; %('PaperOrientation','landscape','PaperUnits','centimeters','PaperPosition', 100 * [0 0 29.7 21], 'PaperSize',[29.7 21] * 100);
    
    fig.WindowState = 'maximized';
    
    % set(fig,'PaperUnits','centimeters');
    % set(fig,'PaperSize',[29.7 21]);
    % set(fig,'PaperPosition',[0 0 29.7 21]);
    
    subplot(2,2,1)
    % plot(t, dTdxt_time_AN(:, i),'k-', 'LineWidth', 2, 'DisplayName', 'Analytical'), hold on, grid on   
    plot(t_, dTdxt_time_Standard_LargeN(:, i),'k-', 'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=2^{15}$, $h=10^{-3}$'), hold on, grid on
    plot(t, dTdxt_time__Standard_NormalN(:, i),'b-.', 'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    plot(t, dTdxt_time_Corrected_NormalN(:, i),'r--', 'LineWidth', 2, 'DisplayName', 'Corrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    legend show;
    if i == 1
        titlename = 'c}^0}$';
        ylim([-1, 1]);
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_t(t)}{\partial \mathbf{X}_{t' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    subplot(2,2,2)
    % plot(t, dTdxn_time_AN(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Analytical'), hold on, grid on
    plot(t_, dTdxn_time_Standard_LargeN(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=2^{15}$, $h=10^{-3}$'), hold on, grid on
    plot(t, dTdxn_time__Standard_NormalN(:, i),'b-.', 'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    plot(t, dTdxn_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Corrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_t(t)}{\partial \mathbf{X}_{n' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    subplot(2,2,3)
    % plot(t, dNdxt_time_AN(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Analytical'), hold on, grid on
    plot(t_, dNdxt_time_Standard_LargeN(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=2^{15}$, $h=10^{-3}$'), hold on, grid on
    plot(t, dNdxt_time__Standard_NormalN(:, i),'b-.', 'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    plot(t, dNdxt_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Corrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_n(t)}{\partial \mathbf{X}_{t' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    subplot(2,2,4)
    % plot(t, dNdxn_time_AN(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Analytical'), hold on, grid on
    plot(t_, dNdxn_time_Standard_LargeN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=2^{15}$, $h=10^{-3}$'), hold on, grid on
    plot(t, dNdxn_time__Standard_NormalN(:, i),'b-.', 'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    plot(t, dNdxn_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Corrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_n(t)}{\partial \mathbf{X}_{n' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    % pintname = string(titlename) + '.png';
    % set(gcf,'PaperOrientation','landscape');
    % exportgraphics(gcf, pintname,'ContentType','vector');

end

for i = 1:3
    figure
    % plot(t, dTdxn_time_AN(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Analytical'), hold on, grid on
    plot(t_, dTdxn_time_Standard_LargeN(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=2^{15}$, $h=10^{-3}$'), hold on, grid on
    plot(t, dTdxn_time__Standard_NormalN(:, i),'b-.', 'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    plot(t, dTdxn_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Corrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_t(t)}{\partial \mathbf{X}_{n' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');
end
%% compare Jacobians in time, analytical, wrong and fine wrong Jacobian
clear
J_AN = load('P_gap_to_stick_Analytical_and_Numerical.mat');
J_Corrected_NormalN  = load('P_gap_to_stick_Analytical_and_Numerical_N32768_h1e-3.mat');


JNLt_Standard_NormalN = J_AN.P.JNLt_N;
JNLt_A = J_AN.P.JNLt_A;
JNLt_Corrected_NormalN = J_Corrected_NormalN.P.JNLt_N;
N = J_AN.P.N;
H = J_AN.P.H;
t = (0:(N-1)) * 2 * pi / N;
t = t';

N_ = J_Corrected_NormalN.P.N;
H_ = J_Corrected_NormalN.P.H;
t_ = (0:(N_-1)) * 2 * pi / N_;
t_ = t_';

dTdxt_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 1:2*H+1);   dNdxt_time__Standard_NormalN = JNLt_Standard_NormalN(N + 1:end, 1:2*H+1);
dTdxn_time__Standard_NormalN = JNLt_Standard_NormalN(1:N, 2*H+2:end); dNdxn_time__Standard_NormalN = JNLt_Standard_NormalN(N + 1:end, 2*H+2:end);

dTdxt_time_AN = JNLt_A(1:N, 1:2*H+1);   dNdxt_time_AN = JNLt_A(N + 1:end, 1:2*H+1);
dTdxn_time_AN = JNLt_A(1:N, 2*H+2:end); dNdxn_time_AN = JNLt_A(N + 1:end, 2*H+2:end);

dTdxt_time_Corrected_NormalN = JNLt_Corrected_NormalN(1:N_, 1:2*H_+1);   dNdxt_time_Corrected_NormalN = JNLt_Corrected_NormalN(N_ + 1:end, 1:2*H_+1);
dTdxn_time_Corrected_NormalN = JNLt_Corrected_NormalN(1:N_, 2*H_+2:end); dNdxn_time_Corrected_NormalN = JNLt_Corrected_NormalN(N_ + 1:end, 2*H_+2:end);

for i = 1:3
    fig = figure; %('PaperOrientation','landscape','PaperUnits','centimeters','PaperPosition', 100 * [0 0 29.7 21], 'PaperSize',[29.7 21] * 100);
    
    fig.WindowState = 'maximized';
    
    % set(fig,'PaperUnits','centimeters');
    % set(fig,'PaperSize',[29.7 21]);
    % set(fig,'PaperPosition',[0 0 29.7 21]);
    
    subplot(2,2,1)
    plot(t, dTdxt_time_AN(:, i),'k-',   'LineWidth', 2, 'DisplayName', 'Analytical'), hold on   
    plot(t, dTdxt_time__Standard_NormalN(:, i),'g-.', 'LineWidth', 2, 'DisplayName', 'Numerical, N=256, h=1e-7'), grid on
    plot(t_, dTdxt_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Numerical, N=32768, h=1e-3')
    legend show;
    if i == 1
        titlename = 'c}^0}$';
        ylim([-1, 1]);
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_t(t)}{\partial \mathbf{X}_{t' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    subplot(2,2,2)
    plot(t, dTdxn_time_AN(:, i),'k-',   'LineWidth', 2, 'DisplayName', 'Analytical'), hold on    
    plot(t, dTdxn_time__Standard_NormalN(:, i),'g-.', 'LineWidth', 2, 'DisplayName', 'Numerical, N=256, h=1e-7'), grid on
    plot(t_, dTdxn_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Numerical, N=32768, h=1e-3')
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_t(t)}{\partial \mathbf{X}_{n' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');


    subplot(2,2,3)
    plot(t, dNdxt_time_AN(:, i),'k-',   'LineWidth', 2, 'DisplayName', 'Analytical'), hold on    
    plot(t, dNdxt_time__Standard_NormalN(:, i),'g-.', 'LineWidth', 2, 'DisplayName', 'Numerical, N=256, h=1e-7'), grid on
    plot(t_, dNdxt_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Numerical, N=32768, h=1e-3')
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_n(t)}{\partial \mathbf{X}_{t' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    subplot(2,2,4)
    plot(t, dNdxn_time_AN(:, i),'k-',   'LineWidth', 2, 'DisplayName', 'Analytical'), hold on    
    plot(t, dNdxn_time__Standard_NormalN(:, i),'g-.', 'LineWidth', 2, 'DisplayName', 'Numerical, N=256, h=1e-7'), grid on
    plot(t_, dNdxn_time_Corrected_NormalN(:, i),'r--',  'LineWidth', 2, 'DisplayName', 'Numerical, N=32768, h=1e-3')
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    titlename = '$\frac{\partial f_n(t)}{\partial \mathbf{X}_{n' + string(titlename);
    title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    % pintname = string(titlename) + '.png';
    % set(gcf,'PaperOrientation','landscape');
    % exportgraphics(gcf, pintname,'ContentType','vector');

end
%% compare 3 Jacobians in time, wrong and corrected Numerical, N = 2^15, h = 1e-3
clear
J_Corrected_NormalN  = load('P_gap_to_stick_kn=5_N=256_h=1e-7.mat');
J_CC = load('P_gap_to_stick_kn=5_N=256_h=1e-7_Corrected.mat');
J_CZ = load('P_gap_to_stick_kn=5_N=32768_h=1e-3.mat');

JNLt_OR = J_Corrected_NormalN.P.JNLt_N;
JNLt_CC = J_CC.P.JNLt_N;
JNLt_CZ = J_CZ.P.JNLt_N;


N = J_Corrected_NormalN.P.N;
H = J_Corrected_NormalN.P.H;
t = (0:(N-1)) * 2 * pi / N;
t = t';

N_ = J_CZ.P.N;
H_ = J_CZ.P.H;
t_ = (0:(N_-1)) * 2 * pi / N_;
t_ = t_';

dTdxt_time_OR = JNLt_OR(1:N, 1:2*H+1);   dNdxt_time_OR = JNLt_OR(N + 1:end, 1:2*H+1);
dTdxn_time_OR = JNLt_OR(1:N, 2*H+2:end); dNdxn_time_OR = JNLt_OR(N + 1:end, 2*H+2:end);

dTdxt_time_CC = JNLt_CC(1:N, 1:2*H+1);   dNdxt_time_CC = JNLt_CC(N + 1:end, 1:2*H+1);
dTdxn_time_CC = JNLt_CC(1:N, 2*H+2:end); dNdxn_time_CC = JNLt_CC(N + 1:end, 2*H+2:end);

dTdxt_time_CZ = JNLt_CZ(1:N_, 1:2*H_+1);   dNdxt_time_CZ = JNLt_CZ(N_ + 1:end, 1:2*H_+1);
dTdxn_time_CZ = JNLt_CZ(1:N_, 2*H_+2:end); dNdxn_time_CZ = JNLt_CZ(N_ + 1:end, 2*H_+2:end);


for i = 1:3
    fig = figure; %('PaperOrientation','landscape','PaperUnits','centimeters','PaperPosition', 100 * [0 0 29.7 21], 'PaperSize',[29.7 21] * 100);
    plot(t,  dTdxn_time_OR(:, i),'b-.', 'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    plot(t_, dTdxn_time_CZ(:, i),'k-',  'LineWidth', 2, 'DisplayName', 'Uncorrected, $N=2^{15}$, $h=10^{-3}$'), hold on, grid on
    plot(t,  dTdxn_time_CC(:, i),'r--', 'LineWidth', 2, 'DisplayName', 'Corrected, $N=256$, $h=10^{-7}$'), hold on, grid on
    legend show;
    if i == 1
        titlename = 'c}^0}$';
    elseif mod(i, 2) == 0
        titlename = 'c}^' + string(floor(i/2)) + '}$';
    else
        titlename = 's}^' + string(floor(i/2)) + '}$';
    end
    % titlename = 'N = ' + string(N) + ', H = ' + string(H) + ', ' + string(titlename);
    % titlename = '$\frac{\partial f_t(t)}{\partial \mathbf{X}_{t' + string(titlename);
    % title(titlename);
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\frac{\pi}{2}$','$\pi$','$\frac{3\pi}{2}$','$2\pi$'})
    set(gca,'TickLabelInterpreter','latex');

    xlabel('t');
    ylabel('$\frac{\partial{\mathbf{f}_{t}}}{\partial{\mathbf{X}_{n,c}^{1}}}$');
    

end


%%
P.JNLt_N = JNLt_Standard_NormalN;
P.JNLt_A = JNLt_A;
P.JNL_N = JNL_N;
P.JNL_A = JNL_A;
P.N = N;
P.H = H;
P.t = t;
P.xt = xt;
P.X = X;
P.h = h;
%%
% Figure names
figNames = {'figure(1)', 'figure(2)', 'figure(3)'};

% Set figure size (cm)
figWidth = 12;
figHeight = 10;

% Resolution
dpi = 300;

% Output folder
outputFolder = './PNG';

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

for k = 1:length(figNames)

    % Get figure handle
    fig = figure(k);

    if isempty(fig)
        warning('%s not found.', figNames{k});
        continue;
    end

    % Set figure size
    set(fig, 'Units', 'centimeters');
    pos = get(fig, 'Position');
    set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);

    % Set background color
    set(fig, 'Color', 'white');

    % Export PNG
    outputFile = fullfile(outputFolder, ...
        [figNames{k}, '.png']);

    exportgraphics(fig, outputFile, ...
        'Resolution', dpi, ...
        'BackgroundColor', 'white');

end
%%
% Set figure size
fig = figure(2);
% resonance curves
% figWidth = 20;
% figHeight = 0.5 * figWidth;

% resonance curves zoom in ASME
figWidth = 25;
figHeight = 0.5 * figWidth;


% figWidth = 8;
% figHeight = 6.5;

% Jacobian in ASME
% figWidth = 28;
% figHeight = 0.6 * figWidth;

% Jacobian single in AFT paper
% figWidth = 25;
% figHeight = 0.6 * figWidth;

% the change of w and friction cycle
% figWidth = 12;
% figHeight = 10;

% AFT improvement in one interval
% figWidth = 15;
% figHeight = 12;

% Friction Diagram in ASME paper
% figWidth = 20;
% figHeight = 0.6 * figWidth;

dpi = 300;
outputFile = 'figure1.png';
set(fig, 'Units', 'centimeters');
pos = get(fig, 'Position');
set(fig, 'Position', [pos(1), pos(2), figWidth, figHeight]);

% Set background color
set(fig, 'Color', 'white');

% Export PNG


exportgraphics(fig, outputFile, ...
    'Resolution', dpi, ...
    'BackgroundColor', 'white');

%%
xlabel('$\Omega t$')
xticks([0:pi:4*pi]);
% xticklabels({'$0$','$\pi /2$','$\pi$','$3\pi /2$','$2\pi$',...
%              '$5\pi /2$','$3\pi$','$7\pi /2$','$4\pi$'})
xticklabels({'$0$','$\pi$','$2\pi$',...
             '$3\pi$','$4\pi$'})

xticks([0:pi/2:2*pi]);
xticklabels({'$0$','$\pi /2$','$\pi$',...
             '$3\pi /2$','$2\pi$'})

%%
figure(2)
for i = 1:4
    subplot(2,2,i);
    xlim([0, 6.5]);
    xlabel('$\Omega t$')
    xticks([0:pi/2:2*pi]);
    xticklabels({'$0$','$\pi /2$','$\pi$',...
             '$3\pi /2$','$2\pi$'})
end