%% run_sensitivity_analysis.m -- One-at-a-Time Parameter Sensitivity Analysis of IKD-S
%
%  Evaluates sensitivity of IKD-S to its five control parameters (one-at-a-time design)
%  on six CEC2017 functions at D = 30 using paired runs (rng(1000 + r)):
%     K0   : [20, 33, 50]       (default: 33)
%     Ts   : [50, 100, 200]     (default: 100)
%     tau  : [0.01, 0.02, 0.1]  (default: 0.02)
%     pLux : [0.25, 0.5, 0.75]  (default: 0.5)
%     pDiv : [0.7, 0.9, 1.0]    (default: 0.9)
%
%  Features:
%     - Automatic checkpointing & resume in sens_out/sens_results.mat
%     - Self-contained summary tables (CSV), paired Wilcoxon signed-rank tests
%       vs. the default setting, and convergence plots (no external report scripts required)
%
%  Requirements:
%     - IKD_S_parametric.m and cec17_func MEX binary (+ 'input_data' folder)

clc; clear; close all;

%% Configuration
QUICK   = false;                    % true: 3 runs only for a fast sanity test
D       = 30;
runs    = 51;
if QUICK, runs = 3; end
funcs   = [1, 4, 9, 11, 18, 26];
lb      = -100;
ub      = 100;
FEmax   = 10000 * D;
thr     = 1e-8;                     % CEC2017 zero-error reporting threshold
outDir  = 'sens_out';
matFile = fullfile(outDir, 'sens_results.mat');
nGrid   = 80;
feGrid  = round(linspace(100, FEmax, nGrid))';

if exist('cec17_func', 'file') ~= 3
    error('cec17_func MEX binary not found on the MATLAB path.');
end
if ~exist('input_data', 'dir')
    error('Folder ''input_data'' not found in the current working directory.');
end
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Parameters and Levels (one-at-a-time)
P = struct('name', {}, 'vals', {}, 'def', {});
P(end+1) = struct('name', 'K0',   'vals', [20, 33, 50],       'def', 33);
P(end+1) = struct('name', 'Ts',   'vals', [50, 100, 200],     'def', 100);
P(end+1) = struct('name', 'tau',  'vals', [0.01, 0.02, 0.1],  'def', 0.02);
P(end+1) = struct('name', 'pLux', 'vals', [0.25, 0.5, 0.75],  'def', 0.5);
P(end+1) = struct('name', 'pDiv', 'vals', [0.7, 0.9, 1.0],    'def', 0.9);

nP    = numel(P);
nVmax = max(arrayfun(@(x) numel(x.vals), P));
nF    = numel(funcs);

%% Load Checkpoint (Resume) or Initialize
cfg = struct('D', D, 'runs', runs, 'funcs', funcs, 'P', P, ...
             'FEmax', FEmax, 'feGrid', feGrid);
if exist(matFile, 'file')
    L = load(matFile);
    if isequal(L.cfg, cfg)
        S = L.S;
        fprintf('Resuming sensitivity experiment from %s\n', matFile);
    else
        error('%s was produced with different settings. Move it or change outDir.', matFile);
    end
else
    S         = struct();
    S.FIN     = nan(nP, nVmax, nF, runs);
    S.CURV    = nan(nGrid, nP, nVmax, nF, runs);
    S.done    = false(nP, nVmax, nF);
    S.DEFFIN  = nan(nF, runs);
    S.DEFCURV = nan(nGrid, nF, runs);
    S.defdone = false(nF, 1);
end

%% Main Experiment Loop
fhd    = @cec17_func;
nUnits = sum(arrayfun(@(x) sum(x.vals ~= x.def), P)) * nF + nF;
isdef  = false(nP, nVmax);
for ip = 1:nP
    isdef(ip, 1:numel(P(ip).vals)) = (P(ip).vals == P(ip).def);
end
nDone  = sum(S.defdone) + sum(sum(sum(S.done & ~repmat(isdef, [1, 1, nF]))));
t0     = tic;
nDone0 = nDone;

for fi = 1:nF
    func = funcs(fi);
    % Shared default configuration
    if ~S.defdone(fi)
        [fin, cv] = run_unit(fhd, func, D, lb, ub, FEmax, struct(), runs, feGrid);
        S.DEFFIN(fi, :)     = fin;
        S.DEFCURV(:, fi, :) = reshape(cv, nGrid, 1, runs);
        S.defdone(fi)       = true;
        nDone               = nDone + 1;
        save(matFile, 'S', 'cfg', '-v7');
        fprintf('F%-2d default       mean = %.4e   [%d/%d units, ETA %s]\n', ...
            func, mean(fin), nDone, nUnits, format_eta(t0, nDone - nDone0, nUnits - nDone0));
    end

    % Individual parameter levels
    for ip = 1:nP
        for iv = 1:numel(P(ip).vals)
            val = P(ip).vals(iv);
            if S.done(ip, iv, fi), continue; end

            if val == P(ip).def
                S.FIN(ip, iv, fi, :)     = S.DEFFIN(fi, :);
                S.CURV(:, ip, iv, fi, :) = reshape(S.DEFCURV(:, fi, :), nGrid, 1, 1, 1, runs);
                S.done(ip, iv, fi)       = true;
                continue;
            end

            par = struct();
            par.(P(ip).name) = val;
            if strcmp(P(ip).name, 'N'), par.K0 = round(val / 3); end

            [fin, cv] = run_unit(fhd, func, D, lb, ub, FEmax, par, runs, feGrid);
            S.FIN(ip, iv, fi, :)     = fin;
            S.CURV(:, ip, iv, fi, :) = reshape(cv, nGrid, 1, 1, 1, runs);
            S.done(ip, iv, fi)       = true;
            nDone                    = nDone + 1;
            save(matFile, 'S', 'cfg', '-v7');
            fprintf('F%-2d %-6s = %-6g mean = %.4e   [%d/%d units, ETA %s]\n', ...
                func, P(ip).name, val, mean(fin), nDone, nUnits, ...
                format_eta(t0, nDone - nDone0, nUnits - nDone0));
        end
    end
end

fprintf('\nAll sensitivity runs finished.\n');

%% Generate Standalone Summary Report (CSV + Wilcoxon vs. Default)
generate_sensitivity_summary(S, cfg, outDir, thr);

% Optionally invoke custom plotting scripts if present on the MATLAB path
if exist('ikd_sens_report', 'file') == 2
    ikd_sens_report(matFile);
end
if exist('ikd_sens_combined', 'file') == 2
    ikd_sens_combined(matFile);
end

%% ---------------- Local Functions ----------------
function [fin, cv] = run_unit(fhd, func, D, lb, ub, FEmax, par, runs, feGrid)
    fin = nan(1, runs);
    cv  = nan(numel(feGrid), runs);
    for r = 1:runs
        rng(1000 + r);
        [bf, curve, feH] = IKD_S_parametric(fhd, func, D, lb, ub, FEmax, par);
        fin(r)   = bf - func * 100;
        cv(:, r) = interp1(feH, curve - func * 100, feGrid, 'previous', 'extrap');
    end
end

function s = format_eta(t0, nDoneNow, nLeftTotal)
    if nDoneNow <= 0, s = '?'; return; end
    left_s = toc(t0) / nDoneNow * (nLeftTotal - nDoneNow);
    s = sprintf('%dh%02dmin', floor(left_s / 3600), round(mod(left_s, 3600) / 60));
end

function generate_sensitivity_summary(S, cfg, outDir, thr)
    P     = cfg.P;
    funcs = cfg.funcs;
    nP    = numel(P);
    nF    = numel(funcs);

    rows = {};
    for ip = 1:nP
        pName = P(ip).name;
        vals  = P(ip).vals;
        defV  = P(ip).def;
        for fi = 1:nF
            xDef = squeeze(S.DEFFIN(fi, :))';
            xDef(xDef < thr) = 0;
            for iv = 1:numel(vals)
                xCur = squeeze(S.FIN(ip, iv, fi, :))';
                xCur(xCur < thr) = 0;
                if vals(iv) == defV || all(xCur == xDef)
                    pVal = 1.0;
                else
                    pVal = signrank(xDef, xCur);
                end
                rows(end+1, :) = {pName, vals(iv), vals(iv) == defV, funcs(fi), ...
                                  mean(xCur), std(xCur), median(xCur), pVal}; %#ok<AGROW>
            end
        end
    end

    T_sum = cell2table(rows, 'VariableNames', ...
        {'Parameter', 'Level', 'IsDefault', 'Function', 'Mean', 'Std', 'Median', 'p_Wilcoxon_vs_Default'});
    csvFile = fullfile(outDir, sprintf('sensitivity_summary_D%d.csv', cfg.D));
    writetable(T_sum, csvFile);
    fprintf('Sensitivity summary saved to: %s\n', csvFile);
end
