%KAPPA_IEP_CHECK  Forward error versus conditioning for Figure 4
%   (multiple Kravchuk and Hahn polynomials, r = 2, step-line).
%
%   For each N the script computes, in variable-precision arithmetic:
%     * the exact monic recurrence matrix H_N (unit subdiagonal, as in (2.4)),
%     * the estimate kappahat_IEP of the condition number kappa_IEP of the map
%           weights (componentwise relative perturbations)  ->  H_N   (2-norm),
%       i.e. the largest relative change of H_N over ndir random relative
%       perturbations of the weights of size delta; see (17)-(18) in
%       main_marc.tex. This estimate is a lower bound for kappa_IEP.
%   and, as diagnostics,
%     * kappa_2(S) for the balanced normalization ||w_i|| = ||v_i|| produced by
%       the scaling of Section 3.1,
%     * the largest ratio s_i/s_j with (i,j) inside the band of H_N, i.e. the
%       amplification that a banded error actually undergoes in the conversion
%       to monic form,
%     * the forward error obtained when the exact balanced matrix is perturbed
%       by a random banded error of norm u*||H^S||_2 and converted to monic form.
%
%   If exm8.tex (data file of the original Figure 4, containing E_fwd) is in the
%   current folder, E_fwd is printed and plotted next to kappahat_IEP*u.
%
%   Output files (written to the current folder):
%     exm8_marc.tex          pgfplots file of the new Figure 4 (input by main_marc.tex)
%     fig4_kappa_check.png   the figure as an image (and fig4_kappa_check.pdf)
%     kappa_iep_results.csv  all computed quantities (also kappa_iep_results.mat)
%
%   Requires the Symbolic Math Toolbox (sym, vpa, digits).
%   Runtime: with Ns = 3:40 several times longer than with a few values of N,
%   most of it for the largest N. The default precision leaves ample margin up
%   to N = 40; for larger N, increase nDigits (the script warns when the
%   precision becomes insufficient).
%
%   Reference matrices are computed from the step-line orthogonality conditions:
%   with K the Vandermonde matrix of the (centred) nodes and B the interleaved
%   block Krylov matrix [a1, a2, T a1, T a2, T^2 a1, ...] of the weights, the
%   leading n x n block of the moment matrix M = B.'*K defines the monic type II
%   polynomial of degree n, so one LU factorization of M (without pivoting)
%   gives all of them at once.

%% Settings
families = {'kravchuk', 'hahn'};     % p = (0.4, 0.5) and beta = (1, 1.5), gamma = 1
Ns       = 3:40;                     % values of N (N >= 3); e.g. 5:5:40 for a quick check
ndir     = 6;                        % random perturbation directions per N
nDigits  = 300;                      % working precision (decimal digits)
delta    = sym(10)^(-100);           % relative size of the weight perturbations
nSim     = 20;                       % random banded errors in the conversion test
makePlot = true;
tikzFile = 'exm8_marc.tex';          % pgfplots file of Figure 4 for the manuscript
figFile  = 'fig4_kappa_check';       % figure, saved as .png and .pdf
dataFile = 'kappa_iep_results';      % results, saved as .csv and .mat
u        = eps/2;                    % unit roundoff
rng(7);

oldDigits = digits(nDigits);
paper = read_fig4_data('exm8.tex');  % struct without fields if the file is not found

%% Computation
results = struct();
for f = 1:numel(families)
    family = lower(families{f});
    fprintf('\n%s (digits = %d, %d directions)\n', upper(family), nDigits, ndir);
    fprintf('%4s %12s %12s %12s %12s %12s %16s\n', 'N', 'E_fwd(paper)', ...
        'kappahat*u', 'k2(S) paper', 'k2(S) exact', 'band ratio', 'conversion test');
    R = nan(numel(Ns), 6);
    for k = 1:numel(Ns)
        N = Ns(k);
        [kap, kS, bandRatio, simErr] = analyse(family, N, ndir, delta, u, nSim);
        [Epap, kSpap] = paper_value(paper, family, N);
        R(k, :) = [N, kap, kS, bandRatio, simErr, Epap];
        fprintf('%4d %12.2e %12.2e %12.2e %12.2e %12.1f %16.2e\n', ...
            N, Epap, kap*u, kSpap, kS, bandRatio, simErr);
    end
    results.(family) = R;
end
digits(oldDigits);

fprintf(['\nE_fwd(paper), k2(S) paper : data of the original Figure 4 (exm8.tex)\n', ...
         'kappahat*u                 : estimate (18) of the condition number times unit roundoff\n', ...
         'k2(S) exact                : kappa_2(S) of the exact balanced normalization\n', ...
         'band ratio                 : max s_i/s_j over the band (amplification of banded errors)\n', ...
         'conversion test            : monic forward error caused by a banded error of\n', ...
         '                             norm u*||H^S|| in the exact balanced matrix\n']);

%% Save the results and the pgfplots file of Figure 4
write_csv([dataFile, '.csv'], results, u);
save([dataFile, '.mat'], 'results', 'Ns', 'ndir', 'nDigits', 'u');
write_tikz(tikzFile, paper, results, u);
fprintf('\nSaved %s, %s.csv and %s.mat in %s\n', tikzFile, dataFile, dataFile, pwd);

%% Plot and save the figure
if makePlot
    cE = [42 120 214]/255;  cK = [235 104 52]/255;
    fig = figure('Name', 'Figure 4: forward error and conditioning', 'Color', 'w', ...
        'Position', [100 100 1100 450]);
    for f = 1:numel(families)
        family = lower(families{f});
        subplot(1, numel(families), f);
        R = results.(family);
        if isfield(paper, family)
            E = paper.(family).Efwd;  E = E(E(:, 2) > 0, :);
            semilogy(E(:, 1), E(:, 2), '*-', 'Color', cE, 'LineWidth', 1.5, ...
                'MarkerSize', 5, 'DisplayName', '$E_{\mathrm{fwd}}$');
            hold on
        end
        semilogy(R(:, 1), R(:, 2)*u, 'o-', 'Color', cK, 'LineWidth', 1.5, ...
            'MarkerSize', 5, 'DisplayName', '$\widehat{\kappa}_{\mathrm{IEP}}\,u$');
        hold on
        xl = [2 max(Ns)];
        plot(xl, [1 1], '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
        hold off;  xlim(xl);  grid on
        xlabel('$N$', 'Interpreter', 'latex');
        title(['Multiple ', upper(family(1)), family(2:end), ' polynomials']);
        legend('Location', 'southeast', 'Interpreter', 'latex');
    end
    if exist('exportgraphics', 'file')                 % R2020a and later
        exportgraphics(fig, [figFile, '.png'], 'Resolution', 200);
        exportgraphics(fig, [figFile, '.pdf'], 'ContentType', 'vector');
    else
        print(fig, '-dpng', '-r200', [figFile, '.png']);
        print(fig, '-dpdf', [figFile, '.pdf']);
    end
    fprintf('Saved %s.png and %s.pdf in %s\n', figFile, figFile, pwd);
end

%% ------------------------------------------------------------------------
%% Local functions

function [kap, kS, bandRatio, simErr] = analyse(family, N, ndir, delta, u, nSim)
% Condition estimate, kappa_2(S), band ratio and conversion test for one N.
[t, c, A] = mop_data(family, N);
[H, V, Vinv] = monic_recurrence(t, c, A);
Hd = double(H);
nH = norm(Hd);
mask = band_mask(N);

% precision check: the computed subdiagonal must equal one far below the
% perturbation size delta, otherwise the difference quotients are unreliable
subErr = max(abs(double((diag(H, -1) - 1) / delta)));
if subErr > 1e-6
    warning('N = %d: working precision too low for the chosen delta; increase nDigits.', N);
end

% kappa_IEP: componentwise relative perturbations of the weights (nodes are exact)
kap = 0;
for d = 1:ndir
    r = sym(2*rand(2, N) - 1);
    H2 = monic_recurrence(t, c, A .* (1 + delta*r));
    kap = max(kap, norm(double((H2 - H)/delta)) / nH);
end

% balanced normalization ||w_i|| = ||v_i||, with W = inv(V).' and S = diag(beta)
beta = sqrt(sqrt(sum(Vinv.^2, 2)) ./ sqrt(sum(V.^2, 1)).');
bd = double(beta);
kS = max(bd) / min(bd);
[I, J] = find(mask);
bandRatio = max(bd(I) ./ bd(J));

% exact balanced matrix H^S = D_W*H*D_V with D_V = diag(beta), D_W = inv(D_V)
HS = double(diag(1./beta) * H * diag(beta));
HS(~mask) = 0;

% banded error of norm u*||H^S||_2, then conversion to monic form
nHS = norm(HS);
simErr = 0;
for trial = 1:nSim
    E = zeros(N);
    E(mask) = randn(nnz(mask), 1);
    E = E * (u*nHS/norm(E));
    simErr = max(simErr, norm(to_monic(HS + E) - Hd) / nH);
end
end

function [t, c, A] = mop_data(family, N)
% Nodes z_i = 0,...,N-1 (exact), centred nodes t = z - c with c = (N-1)/2,
% and the exact weights A(j,i) of the two measures.
z = sym(0:N-1).';
c = sym(N-1)/2;
t = z - c;
A = sym(zeros(2, N));
switch lower(family)
    case 'kravchuk'                       % p1 = 0.4, p2 = 0.5
        p = [sym(2)/5, sym(1)/2];
        for j = 1:2
            for i = 0:N-1
                A(j, i+1) = binom(N-1, i) * p(j)^i * (1 - p(j))^(N-1-i);
            end
        end
    case 'hahn'                           % beta1 = 1, beta2 = 1.5, gamma = 1
        b = [sym(1), sym(3)/2];
        g = sym(1);
        for j = 1:2
            for i = 0:N-1
                A(j, i+1) = poch(b(j)+1, i) / poch(sym(1), i) ...
                          * poch(g+1, N-1-i) / poch(sym(1), N-1-i);
            end
        end
    otherwise
        error('Unknown family "%s".', family);
end
end

function [H, V, Vinv] = monic_recurrence(t, c, A)
% Monic step-line recurrence matrix H (unit subdiagonal) for the nodes t + c
% and the weights A, together with V(i,n+1) = P_n(z_i) and inv(V) = W.'.
N = numel(t);
t = vpa(t);
A = vpa(A);
K = vpa(zeros(N));                % Vandermonde matrix K(i,k) = t_i^(k-1)
B = vpa(zeros(N));                % B = [a1, a2, T a1, T a2, T^2 a1, ...]
K(:, 1) = 1;
for k = 2:N
    K(:, k) = K(:, k-1) .* t;
end
for k = 1:N
    j = 2 - mod(k, 2);            % weight vector: 1 for odd k, 2 for even k
    m = floor((k-1)/2);           % power of T
    B(:, k) = A(j, :).' .* t.^m;
end
U = lu_nopivot(B.' * K);          % moment matrix; no row exchanges allowed
Cm = U \ diag(diag(U));           % columns: monic coefficients of P_0,...,P_{N-1}
V = K * Cm;
Vinv = inv(V);
H = Vinv * diag(t) * V + c*eye(N);
H(~band_mask(N)) = 0;             % discard rounding-level entries outside the band
end

function U = lu_nopivot(M)
% Upper triangular factor of the LU factorization without pivoting.
N = size(M, 1);
U = M;
for k = 1:N-1
    l = U(k+1:N, k) / U(k, k);
    U(k+1:N, k:N) = U(k+1:N, k:N) - l * U(k, k:N);
end
U = triu(U);
end

function M = to_monic(Hs)
% Diagonal similarity diag(s)*Hs*diag(1./s) that makes the subdiagonal one.
N = size(Hs, 1);
s = ones(N, 1);
for i = 1:N-1
    s(i+1) = s(i) / Hs(i+1, i);
end
M = (s .* Hs) ./ s.';
end

function B = band_mask(N)
% Pattern of a 2-banded upper Hessenberg matrix (one sub-, two superdiagonals).
[J, I] = meshgrid(1:N, 1:N);
B = (J - I >= -1) & (J - I <= 2);
end

function p = poch(a, n)
% Pochhammer symbol (a)_n = a (a+1) ... (a+n-1), exact for symbolic a.
p = sym(1);
for k = 0:n-1
    p = p * (a + k);
end
end

function b = binom(n, k)
% Exact binomial coefficient.
b = poch(sym(n-k+1), k) / poch(sym(1), k);
end

function paper = read_fig4_data(fname)
% E_fwd and kappa_2(S) from the matlab2tikz file of Figure 4. The file holds
% four tables: Kravchuk E_fwd, Kravchuk kappa_2(S), Hahn E_fwd, Hahn kappa_2(S).
paper = struct();
if ~exist(fname, 'file')
    return
end
tok = regexp(fileread(fname), 'table\[row sep=crcr\]\{%(.*?)\};', 'tokens');
if numel(tok) < 4
    return
end
vals = cell(1, 4);
for b = 1:4
    v = sscanf(strrep(tok{b}{1}, '\\', ' '), '%f');
    vals{b} = reshape(v, 2, []).';
end
paper.kravchuk = struct('Efwd', vals{1}, 'kS', vals{2});
paper.hahn     = struct('Efwd', vals{3}, 'kS', vals{4});
end

function [E, kS] = paper_value(paper, family, N)
% E_fwd and kappa_2(S) of the paper for the given family and N (NaN if absent).
E = NaN;  kS = NaN;
if ~isfield(paper, family)
    return
end
P = paper.(family);
i = find(P.Efwd(:, 1) == N, 1);
if ~isempty(i), E = P.Efwd(i, 2); end
i = find(P.kS(:, 1) == N, 1);
if ~isempty(i), kS = P.kS(i, 2); end
end

function write_csv(fname, results, u)
% All computed quantities, one row per family and N.
fid = fopen(fname, 'w');
fprintf(fid, ['family,N,kappahat_IEP,kappahat_IEP_times_u,E_fwd_paper,', ...
              'kappa2S_exact,band_ratio,conversion_test\n']);
fams = fieldnames(results);
for f = 1:numel(fams)
    R = results.(fams{f});
    for k = 1:size(R, 1)
        fprintf(fid, '%s,%d,%.6e,%.6e,%.6e,%.6e,%.4g,%.6e\n', fams{f}, R(k, 1), ...
            R(k, 2), R(k, 2)*u, R(k, 6), R(k, 3), R(k, 4), R(k, 5));
    end
end
fclose(fid);
end

function write_tikz(fname, paper, results, u)
% pgfplots file of Figure 4 in the format of the other figures of the paper:
% E_fwd of the paper (if available) and kappahat_IEP*u; Kravchuk left, Hahn right.
fams  = {'kravchuk', 'hahn'};
shift = {'0cm', '7.5cm'};
vals = [];
for f = 1:2
    if ~isfield(results, fams{f}), continue, end
    R = results.(fams{f});
    vals = [vals; R(:, 2)*u];                                        %#ok<AGROW>
    if isfield(paper, fams{f})
        E = paper.(fams{f}).Efwd;
        vals = [vals; E(E(:, 1) <= max(R(:, 1)), 2)];                %#ok<AGROW>
    end
end
vals = vals(vals > 0);
ytop = 8*ceil(log10(max([vals; 1]))/8);              % ticks every 8 decades from 1e-16
ticks = strjoin(arrayfun(@(e) sprintf('1e%d', e), -16:8:ytop, 'UniformOutput', false), ',');
fid = fopen(fname, 'w');
fprintf(fid, '%% Figure 4: forward error E_fwd and the estimate kappahat_IEP*u of the condition\n');
fprintf(fid, '%% number times the unit roundoff. Generated by kappa_iep_check.m.\n');
fprintf(fid, '\\begin{tikzpicture}\n');
for f = 1:2
    if ~isfield(results, fams{f}), continue, end
    R = results.(fams{f});
    xmax = max(R(:, 1));
    fprintf(fid, '\\begin{axis}[%%\nwidth=6.2cm,\nheight=5.7cm,\nat={(%s,0cm)},\n', shift{f});
    fprintf(fid, 'scale only axis,\nxmin=2,\nxmax=%d,\n', xmax);
    fprintf(fid, 'xlabel style={font=\\color{white!15!black}},\nxlabel={$N$},\n');
    fprintf(fid, 'ymode=log,\nymin=1e-17,\nymax=1e%d,\nytick={%s},\nyminorticks=false,\n', ytop, ticks);
    fprintf(fid, 'axis background/.style={fill=white},\n');
    fprintf(fid, ['legend style={at={(0.97,0.03)}, anchor=south east, legend cell align=left, ', ...
                  'align=left, draw=white!15!black},\n']);
    fprintf(fid, ['grid=major,\nticklabel style={font=\\small},\nlabel style={font=\\small},\n', ...
                  'legend style={font=\\scriptsize}\n]\n']);
    fprintf(fid, '\\addplot [color=black!50, dashed, forget plot]\n  table[row sep=crcr]{%%\n');
    fprintf(fid, '2\t1\\\\\n%d\t1\\\\\n};\n', xmax);
    if isfield(paper, fams{f})
        E = paper.(fams{f}).Efwd;
        E = E(E(:, 2) > 0 & E(:, 1) <= xmax, :);
        fprintf(fid, '\\addplot [color=blue, mark=asterisk, mark options={solid, fill=blue, blue}]\n');
        fprintf(fid, '  table[row sep=crcr]{%%\n');
        fprintf(fid, '%d\t%.15g\\\\\n', E.');
        fprintf(fid, '};\n\\addlegendentry{$E_{\\mathrm{fwd}}$}\n\n');
    end
    fprintf(fid, '\\addplot [color=red, mark=o, mark options={solid, red}]\n');
    fprintf(fid, '  table[row sep=crcr]{%%\n');
    fprintf(fid, '%d\t%.6e\\\\\n', [R(:, 1), R(:, 2)*u].');
    fprintf(fid, '};\n\\addlegendentry{$\\widehat{\\kappa}_{\\mathrm{IEP}}\\,u$}\n\n\\end{axis}\n');
end
fprintf(fid, '\\end{tikzpicture}%%\n');
fclose(fid);
end
