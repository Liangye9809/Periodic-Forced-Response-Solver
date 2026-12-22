function [x, omega, tx, tomega, w, k, FlagState, stop] = cont_step(func, jacob, deromega, params)
% if params.cont.step == 1213
%     stop = 1;
% end
x0 = params.cont.x0;
omega_0 = params.cont.omega_0;
     ds = params.cont.ds;
    tx0 = params.cont.tx0;
tomega0 = params.cont.tomega0;
     xp = params.func.static.preload.xp;
   epsx = params.Newton.epsx;
   epsf = params.Newton.epsf;
maxiter = params.Newton.maxiter;
      x = x0 + ds*tx0;
  omega = omega_0 + ds*tomega0;
      z = [x; omega];

Nx = params.func.HBM.Nx;
H  = params.func.HBM.H;
Na = params.func.HBM.Na;
E  = params.func.HBM.E;
stop = 0;

FlagState = zeros(Nx, 4);

xct = Fourier_to_Time(x(Na * (2 * H + 1) + 1:end), H, Nx, E);
%% calculate (min(w+) - max(w-)) / 2
pfunc = params.func;
w = get_w_middle(xct + xp', pfunc);
params.func.fc.w = w;
%%

[F, w, JL, flag, segments_all] = func(x, xct + xp', omega, params.func);
% w = get_w_middle(xct + xp', pfunc);
params.func.fc.w = w; % update w
G = [F 
     tx0' * (x - x0) + tomega0 * (omega - omega_0) - ds];
dz_cont = [];
G_cont = [];
for k = 1:maxiter
    JG = [jacob(params.func, JL, segments_all, xct + xp', flag, x) deromega(x, omega, params.func)
          tx0' tomega0];
    
    dz = -JG\G;
    z = z + dz;
    x = z(1:end-1);
    omega = z(end);
    
    xct = Fourier_to_Time(x(Na * (2 * H + 1) + 1:end), H, Nx, E);
    % w = get_w_middle(xct + xp', pfunc);
    % params.func.fc.w = w;
    [F, w, JL, flag, segments_all] = func(x, xct + xp', omega, params.func);
    %% debug
    % if ismember(1, flag(:,:,65:end))
    %     debugstop = 1;
    % end
    %%
    % w = get_w_middle(xct + xp', pfunc);
    params.func.fc.w = w; % update w


    G = [F 
         tx0' * (x - x0) + tomega0 * (omega - omega_0) - ds];
    errorx = norm(dz) / (norm(z) + 1e-16);
    errorf = norm(G);

    % if params.cont.step == 1213
    %     dz_cont = [dz_cont, dz];
    %     G_cont = [G_cont, G];
    % end
    % format short g
    % disp([k z(1) z(2) lambda errorx  errorf])
    if (errorx < epsx) && (errorf < epsf)
        t0 = [tx0; tomega0];

        A = [jacob(params.func, JL, segments_all, xct + xp', flag, x) deromega(x, omega, params.func)];
        [Q, R] = qr(A');
        t = Q(:, end);
        t = t * sign(t0'*t);
        tx = t(1:end-1);
        tomega = t(end);
        format short g
        disp([params.cont.step  z(1) z(2) omega  errorx  errorf   k])
        % if params.cont.step == 50
        %     stop = 1;
        % end
        %% output slip state
        FlagState = get_slip_state(flag(:, :, end - params.func.HBM.N + 1:end)); % [2, 1, -1, 0] = [stick, slipPlus, slipMinus, gap] [Nx * 4]
        
        %%
        return
    end
    if  k >= maxiter
        tx = 0;
        tomega = 0;
        stop = 1;
    end
end


end



function w = get_w_middle(xct, pfunc)
    N = pfunc.HBM.N;
    Nx = pfunc.HBM.Nx;
    kn = pfunc.fc.kn;
    kt = pfunc.fc.kt;
    w_in = pfunc.fc.w;
    mu = pfunc.fc.mu;

    w = zeros(2, Nx);
    xtt = zeros(N, 2);
    xtn = zeros(N, 1);
    for i = 1:Nx
        xtt(:, 1) = xct(:, 3 * i - 2);
        xtt(:, 2) = xct(:, 3 * i - 1);
        xtn = xct(:, 3 * i);
        for j = 1:2
            w_plus = xtt(:, j) + mu(j, i) * kn(i) / kt(j, i) * max(xtn, 0);
            w_minus = xtt(:, j) - mu(j, i) * kn(i) / kt(j, i) * max(xtn, 0);
            if min(w_plus) >= max(w_minus)
                w(j, i) = 0.5 * (min(w_plus) + max(w_minus));
            else
                w(j, i) = w_in(j, i);
            end
            % t = [0:N-1]';
            % figure;
            % plot(t, w_plus, 'k-'), hold on;
            % plot(t, w_minus, 'b--'), grid on;
            % plot(t, w(j, i) * ones(N, 1), 'r-');
        end
    end

        
end

function FlagState = get_slip_state(flag)
    Nx = size(flag, 2);
    FlagState = zeros(Nx, 4);
    for i = 1:Nx
        FlagState(i, :) = ismember([2, 1, -1, 0], flag(:, i, :));
    end

end

function StickSlipGap = CompareSegmentsAndFlag(flag, segments)
    Nx = size(flag, 2);
    StickSlipGap = zeros(2, 1); % t1 t2
    for i = 1:Nx
        flag1(:, 1) = flag(1, i, :);
        TransPossi1 = diff([flag1; flag1(end)]);
        % need to count the number of transition then compare with segments
        flag2(:, 1) = flag(2, i, :);
        TransPossi2 = diff([flag2; flag2(end)]);
    end
    
end







