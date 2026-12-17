clearvars;

Mmax = input('Maximum matrix size M: ');
sizes = 2:Mmax;

% Kravchuk parameters
    p1 = 0.4;
    p2 = 0.5;

forwardError = nan(size(sizes));

for k = 1:numel(sizes)
    M = sizes(k);

    [w1, w2] = kravchuk_data(M, p1, p2);
    H = kravchuk_exact(M-1, p1, p2);
    z = (0:M-1).';
    v = ones(M, 1);

    [~, ~, HU, D_v, D_w] = Function1_Updating_MOPs(z, w1, w2, v);

    % Undo the scaling returned by the updating algorithm.
    HU = D_w \ HU / D_v;

    % Convert HU to monic form by setting its subdiagonal to one.
    for i = 2:M
        factor = HU(i, i-1);

        if factor == 0 || ~isfinite(factor)
            error('Invalid normalization factor at M = %d, i = %d.', M, i);
        end

        HU(:, i) = HU(:, i) * factor;
        HU(i, :) = HU(i, :) / factor;
    end

    % Relative forward error against the exact monic recurrence matrix.
    forwardError(k) = norm(H - HU, 2) / norm(H, 2);
end

figure('Name', 'Kravchuk forward error');

semilogy(sizes, forwardError, 'b-o', ...
         'LineWidth', 1.4, 'MarkerSize', 4);

grid on;
xlabel('$M$', 'Interpreter', 'latex');
ylabel('Relative forward error', 'Interpreter', 'latex');

legend('$\|H-H_{U,\mathrm{monic}}\|_2/\|H\|_2$', ...
       'Interpreter', 'latex', 'Location', 'best');