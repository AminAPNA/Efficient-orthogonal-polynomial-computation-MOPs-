clearvars;

Mmax = input('Maximum matrix size M: ');
sizes = 2:Mmax;

% Hahn parameters
beta1 = 1;
beta2 = 1.5;
gamma = 1;

forwardError = nan(size(sizes));

for k = 1:numel(sizes)
    M = sizes(k);

    [w1, w2] = hahn_data(M, beta1, beta2, gamma);
    H = hahn_exact(M-1, beta1, beta2, gamma);
    z = (0:M-1).';
    v = ones(M, 1);

    [~, ~, HU, D_v, D_w] = Function1_Updating_MOPs(z, w1, w2, v);

    % Undo the scaling returned by the updating algorithm.
    HU = D_w \ HU / D_v;

    % Convert HU to unit subdiagonal form and save the scaling factors.
    scale = ones(M, 1);
    for i = 2:M
        scale(i) = HU(i, i-1);

        if scale(i) == 0 || ~isfinite(scale(i))
            error('Invalid normalization factor at M = %d, i = %d.', M, i);
        end

        HU(:, i) = HU(:, i) * scale(i);
        HU(i, :) = HU(i, :) / scale(i);
    end

    % Relative forward error against the exact monic recurrence matrix.
    forwardError(k) = norm(H - HU, 2) / norm(H, 2);

    % For a diagonal matrix, cond_2 is the ratio of the largest
    % to the smallest absolute diagonal entry.
end

figure('Name', 'Forward error and scaling condition number');

semilogy(sizes, forwardError, 'b-o', ...
         'LineWidth', 1.4, 'MarkerSize', 4);

grid on;
xlabel('$M$', 'Interpreter', 'latex');
ylabel('Value', 'Interpreter', 'latex');

legend({'$\|H-H_{U,\mathrm{monic}}\|_2/\|H\|_2$', ...
        '$\kappa_2(D_sD_v)$'}, ...
       'Interpreter', 'latex', 'Location', 'best');