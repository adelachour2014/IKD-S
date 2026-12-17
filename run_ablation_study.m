%% run_ablation_study.m -- Ablation Study of IKD-S with Paired Wilcoxon-Holm Tests
%
%  Reproduces the ablation experiment (Table 33 and convergence figure) at D = 30
%  across six representative CEC2017 functions: F3, F5, F10, F17, F20, F29.
%
%  Variants evaluated (paired via rng(1000 + r) for r = 1..51):
%     Full      : Complete IKD-S
%     noShura   : Consultation (shura) term disabled
%     noAsab    : Rank-based asabiyyah replaced by constant a_v = 0.5
%     noForeign : Foreign-leader term disabled
%     noCrisis  : Crisis module (closeness, luxury, re-creation, decline) disabled
%
%  Outputs in ablation_out/:
%     - ablation_results_D30.mat
%     - ablation_Mean_Std_D30.csv
%     - ablation_wilcoxon_holm_D30.csv  (raw p, per-function Holm m=4, global Holm m=24)
%     - fig_ablation_D30.pdf


clc; clear; close all;

%% Configuration
Dlist    = 30;
runs     = 51;
funcs    = [3, 5, 10, 17, 20, 29];
N        = 100;
lb       = -100;
ub       = 100;
K0       = round(N / 3);
Kmin     = 2;
Ts       = 100;
tau      = 0.02;             % Consistent with default IKD-S parameter
fhd      = @cec17_func;
outDir   = 'ablation_out';
thr      = 1e-8;
floorErr = 1e-8;
nGrid    = 100;
alpha    = 0.05;

if exist('cec17_func', 'file') ~= 3
    error('cec17_func MEX binary not found on the MATLAB path.');
end
if ~exist('input_data', 'dir')
    error('Folder ''input_data'' not found in the current working directory.');
end
if ~exist(outDir, 'dir'), mkdir(outDir); end

names = {'Full', 'noShura', 'noAsab', 'noForeign', 'noCrisis'};
nV    = numel(names);

OPT = cell(nV, 1);
for v = 1:nV
    OPT{v} = struct('noAsab', false, 'noShura', false, ...
                    'noForeign', false, 'noCrisis', false);
    if v > 1
        OPT{v}.(names{v}) = true;
    end
end

%% Run Ablation Experiment
for di = 1:numel(Dlist)
    D      = Dlist(di);
    FEmax  = 10000 * D;
    feGrid = round(linspace(N, FEmax, nGrid))';
    nF     = numel(funcs);
    FIN    = nan(nF, runs, nV);
    CURV   = nan(nGrid, nF, runs, nV);

    for fi = 1:nF
        func = funcs(fi);
        for v = 1:nV
            for r = 1:runs
                rng(1000 + r);
                [bf, ~, ~, ~, ~, LOG] = ikd_ablation_runner( ...
                    fhd, func, D, lb, ub, N, FEmax, K0, Kmin, Ts, tau, OPT{v});
                FIN(fi, r, v) = bf - func * 100;
                CURV(:, fi, r, v) = interp1(LOG.fe, LOG.best - func * 100, ...
                                            feGrid, 'previous', 'extrap');
            end
            fprintf('D=%d  F%-2d  %-10s  mean = %.4e\n', D, func, names{v}, mean(FIN(fi, :, v)));
        end
    end

    FIN(FIN < thr) = 0;  % Official CEC2017 zero-error convention
    save(fullfile(outDir, sprintf('ablation_results_D%d.mat', D)), ...
         'names', 'funcs', 'D', 'runs', 'feGrid', 'FIN', 'CURV', '-v7.3');

    %% Mean +/- Std Summary Table
    M = reshape(mean(FIN, 2), nF, nV);
    S = reshape(std(FIN, 0, 2), nF, nV);

    T_combined = cell(nF, nV);
    for fi = 1:nF
        for v = 1:nV
            T_combined{fi, v} = sprintf('%.4e +/- %.4e', M(fi, v), S(fi, v));
        end
    end

    T_str = cell2table(T_combined, 'VariableNames', names);
    T_str.Function = funcs(:);
    T_str = T_str(:, ['Function', names]);
    writetable(T_str, fullfile(outDir, sprintf('ablation_Mean_Std_D%d.csv', D)));

    fprintf('\n==== Ablation Results (Mean +/- Std, D = %d) ====\n', D);
    disp(T_str);

    %% Paired Two-Sided Wilcoxon Signed-Rank Test + Holm-Bonferroni Correction
    nComp    = nV - 1;
    p_raw    = ones(nF, nComp);
    dirSym   = cell(nF, nComp);

    for fi = 1:nF
        xFull = squeeze(FIN(fi, :, 1))';
        for v = 1:nComp
            xVar = squeeze(FIN(fi, :, v + 1))';
            if ~all(xFull == xVar)
                p_raw(fi, v) = signrank(xFull, xVar);
            end
            if median(xFull) < median(xVar) || ...
               (median(xFull) == median(xVar) && mean(xFull) < mean(xVar))
                dirSym{fi, v} = '+';  % Full IKD-S is better (lower error)
            elseif median(xFull) > median(xVar) || ...
                   (median(xFull) == median(xVar) && mean(xFull) > mean(xVar))
                dirSym{fi, v} = '-';  % Full IKD-S is worse
            else
                dirSym{fi, v} = '=';
            end
        end
    end

    % Holm adjustment per function (m = 4) and global across all comparisons (m = 24)
    p_holm_row = zeros(nF, nComp);
    for fi = 1:nF
        [ps, idx] = sort(p_raw(fi, :));
        p_holm_row(fi, idx) = min(1, cummax(ps .* (nComp:-1:1), 2));
    end

    [ps, idx] = sort(p_raw(:));
    p_holm_all = zeros(nF, nComp);
    p_holm_all(idx) = min(1, cummax(ps .* (numel(p_raw):-1:1)'));

    compNames = names(2:end);
    statRows  = cell(nF * nComp, 7);
    rowIdx    = 0;
    for fi = 1:nF
        for v = 1:nComp
            rowIdx = rowIdx + 1;
            decRow = '='; if p_holm_row(fi, v) < alpha, decRow = dirSym{fi, v}; end
            decAll = '='; if p_holm_all(fi, v) < alpha, decAll = dirSym{fi, v}; end
            statRows(rowIdx, :) = {funcs(fi), compNames{v}, p_raw(fi, v), ...
                                   p_holm_row(fi, v), decRow, p_holm_all(fi, v), decAll};
        end
    end
    T_stat = cell2table(statRows, 'VariableNames', ...
        {'Function', 'Variant', 'p_raw', 'p_Holm_m4', 'Dec_m4', 'p_Holm_m24', 'Dec_m24'});
    writetable(T_stat, fullfile(outDir, sprintf('ablation_wilcoxon_holm_D%d.csv', D)));

    fprintf('\n==== Paired Wilcoxon Signed-Rank + Holm Correction (alpha = %.2f) ====\n', alpha);
    disp(T_stat);

    %% Median Convergence Figures
    col = [0.0000, 0.0000, 0.0000; ...
           0.8500, 0.3250, 0.0980; ...
           0.9290, 0.6940, 0.1250; ...
           0.4940, 0.1840, 0.5560; ...
           0.4660, 0.6740, 0.1880];
    lsty = {'-', '--', '-.', ':', '-'};

    f = figure('Color', 'w', 'Position', [50, 50, 1100, 750], ...
               'Name', sprintf('Ablation: median convergence, D = %d', D));
    ax = gobjects(nF, 1);

    for fi = 1:nF
        ax(fi) = subplot(2, 3, fi);
        hold on; box on; grid on;
        for v = 1:nV
            c = max(median(squeeze(CURV(:, fi, :, v)), 2), floorErr);
            if v == 1
                plot(feGrid, c, '-', 'Color', col(v, :), 'LineWidth', 2.5);
            else
                plot(feGrid, c, lsty{v}, 'Color', col(v, :), 'LineWidth', 1.5);
            end
        end
        set(gca, 'YScale', 'log', 'FontSize', 11, 'GridAlpha', 0.4);
        xlabel('FE', 'FontSize', 12);
        ylabel('Error', 'FontSize', 12);
        title(sprintf('F%d (D = %d)', funcs(fi), D), 'FontSize', 14, ...
              'FontWeight', 'bold', 'Units', 'normalized', 'Position', [0.5, 1.02, 0]);
        xlim([feGrid(1), feGrid(end)]);
    end

    for i = 1:nF
        pos = ax(i).Position;
        pos(2) = pos(2) + 0.06;
        pos(4) = pos(4) - 0.06;
        ax(i).Position = pos;
    end

    hL = legend(ax(nF), names, 'Orientation', 'horizontal', ...
                'FontSize', 12, 'FontWeight', 'bold');
    set(hL, 'Box', 'off', 'Units', 'normalized');
    hL.Position(1) = 0.5 - hL.Position(3) / 2;
    hL.Position(2) = 0.02;

    set(f, 'Units', 'Inches');
    pos = get(f, 'Position');
    set(f, 'PaperPositionMode', 'Auto', 'PaperUnits', 'Inches', ...
           'PaperSize', [pos(3), pos(4)]);
    pdfPath = fullfile(outDir, sprintf('fig_ablation_D%d.pdf', D));
    print(f, pdfPath, '-dpdf', '-painters');
    fprintf('\nConvergence figure saved to: %s\n', pdfPath);
end

%% =========================================================================
function [bestFit, bestX, curve, Khist, FE, LOG] = ikd_ablation_runner( ...
    fhd, func, D, lb, ub, N, FEmax, K0, Kmin, Ts, tau, opts)
% Local IKD-S runner supporting component ablation flags and convergence logging.

    if ~isfield(opts, 'noAsab'),    opts.noAsab    = false; end
    if ~isfield(opts, 'noShura'),   opts.noShura   = false; end
    if ~isfield(opts, 'noForeign'), opts.noForeign = false; end
    if ~isfield(opts, 'noCrisis'),  opts.noCrisis  = false; end

    pLux = 0.5;
    pDiv = 0.9;
    eta  = 0.9;

    if isscalar(lb), lb = lb * ones(1, D); end
    if isscalar(ub), ub = ub * ones(1, D); end
    evalf = @(P) reshape(feval(fhd, P', func), [], 1);

    X        = lb + (ub - lb) .* rand(N, D);
    fit      = evalf(X);
    FE       = N;
    tribe    = mod(randperm(N)', K0) + 1;
    active   = true(K0, 1);
    stall    = zeros(K0, 1);
    leadBest = inf(K0, 1);

    [bestFit, ib] = min(fit);
    bestX = X(ib, :);
    LB    = repmat(lb, N, 1);
    UB    = repmat(ub, N, 1);

    G     = ceil((FEmax - N) / N) + 5;
    curve = nan(G, 1);
    Khist = nan(G, 1);
    feH   = nan(G, 1);
    g     = 1;
    curve(g) = bestFit;
    Khist(g) = K0;
    feH(g)   = FE;

    while FE < FEmax
        act  = find(active);
        K    = numel(act);
        Lead = zeros(K0, 1);
        for v = act'
            m = find(tribe == v);
            [~, j]  = min(fit(m));
            Lead(v) = m(j);
        end
        [~, ord] = sort(fit(Lead(act)));
        asab = zeros(K0, 1);
        asab(act(ord)) = 1 - (0:K-1)' / max(K - 1, 1);

        for v = act'
            if fit(Lead(v)) < leadBest(v) - 1e-12
                leadBest(v) = fit(Lead(v));
                stall(v)    = 0;
            else
                stall(v)    = stall(v) + 1;
            end
        end

        a = asab(tribe);
        if opts.noAsab, a = 0.5 * ones(N, 1); end

        own   = X(Lead(tribe), :);
        other = X(Lead(act(randi(K, N, 1))), :);
        p     = randi(N, N, 1);
        q     = randi(N, N, 1);
        r1    = rand(N, 1);
        r2    = rand(N, 1);
        r3    = rand(N, 1);

        tOwn = a .* r1 .* (own - X);
        tFor = (1 - a) .* r2 .* (other - X);
        tShu = r3 .* (X(p, :) - X(q, :));

        if opts.noForeign, tFor = 0 * tFor; end
        if opts.noShura,   tShu = 0 * tShu; end

        V = X + tOwn + tFor + tShu;

        mask = rand(N, D) < rand(N, 1);
        mask(sub2ind([N, D], (1:N)', randi(D, N, 1))) = true;
        U = X;
        U(mask) = V(mask);

        lo = U < LB;  U(lo) = (X(lo) + LB(lo)) / 2;
        hi = U > UB;  U(hi) = (X(hi) + UB(hi)) / 2;

        nEval = min(N, FEmax - FE);
        if nEval < N
            idx = randperm(N, nEval)';
        else
            idx = (1:N)';
        end
        fu = evalf(U(idx, :));
        FE = FE + nEval;

        fNew      = fit;
        fNew(idx) = fu;
        win       = false(N, 1);
        win(idx)  = fu <= fit(idx);
        X(win, :) = U(win, :);
        fit(win)  = fNew(win);

        if (FE < eta * FEmax) && ~opts.noCrisis
            divPop = mean(std(X, 1, 1)) + realmin;
            Kt     = max(Kmin, round(Kmin + (K0 - Kmin) * (1 - FE / FEmax)));

            for v = act'
                m = find(tribe == v);
                if numel(m) > 1
                    divV = mean(std(X(m, :), 1, 1));
                else
                    divV = 0;
                end
                tooClose = (divV < tau * divPop);
                luxury   = (stall(v) >= Ts);
                if ~(tooClose || luxury), continue; end

                if tooClose
                    pRe = pDiv;
                else
                    pRe = pLux;
                end

                [~, j] = min(fit(m));
                lead   = m(j);
                rest   = m(m ~= lead);
                re     = rest(rand(numel(rest), 1) < pRe);
                re     = re(1:min(numel(re), FEmax - FE));
                if ~isempty(re)
                    X(re, :) = lb + (ub - lb) .* rand(numel(re), D);
                    fit(re)  = evalf(X(re, :));
                    FE       = FE + numel(re);
                end

                if sum(active) > Kt
                    active(v) = false;
                    tg        = find(active);
                    tribe(m)  = tg(randi(numel(tg), numel(m), 1));
                else
                    stall(v)    = 0;
                    leadBest(v) = fit(lead);
                end
            end
        end

        [cf, ib] = min(fit);
        if cf < bestFit
            bestFit = cf;
            bestX   = X(ib, :);
        end
        g = g + 1;
        curve(g, 1) = bestFit;
        Khist(g, 1) = sum(active);
        feH(g, 1)   = FE;
    end

    curve = curve(1:g);
    Khist = Khist(1:g);
    LOG   = struct('fe', feH(1:g), 'best', curve);
end
