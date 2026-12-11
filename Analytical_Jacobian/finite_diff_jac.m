function [J, w, Mft, fi] = finite_diff_jac(f, x, h, order)
    
    % f_i = f(x);
    [f_i, w, Mft] = f(x);
    fi = f_i;
    n = length(x);   
    m = length(f_i);   
    J = zeros(m, n);
    % h = 1e-8;
    % h = 1e-6;
    if order == 1
        for j = 1:n % forwards
            x_ip = x;
            x_ip(j) = x_ip(j) + h;
            % f_ip = f(x_ip);
            [f_ip, w, Mft] = f(x_ip);
            J(:, j) = (f_ip - f_i) / h;
            fi = [fi, f_ip];
        end
        % for j = 1:n % backwards
        %     x_im = x;
        %     x_im(j) = x_im(j) - h;
        %     [f_im, w, Mft] = f(x_im);
        %     J(:, j) = (f_i - f_im) / h;
        %     fi = [fi, f_im];
        % end
    elseif order == 2
        for j = 1:n
            x_ip = x;
            x_ip(j) = x_ip(j) + h;
            % f_ip = f(x_ip);
            [f_ip, w, Mft] = f(x_ip);

            x_im = x;
            x_im(j) = x_im(j) - h;
            % f_im = f(x_im);
            [f_im, w, Mft] = f(x_im);
            J(:, j) = (f_ip - f_im) / (2 * h);

            fi = [fi, f_ip, f_im];
        end
    end
    f_name = 'Jacobian in time details/fi_N_' + string(m/2) + '_h_' + string(h) + '.mat';
    save(f_name, "fi");
end
