%% run_CEC2017_benchmark.m -- Main CEC2017 Benchmark Driver for IKD-S
%
%  Evaluates IKD-S across the 29 official CEC2017 functions (F1, F3--F30; F2 excluded).
%  Requirements:
%    - IKD_S.m on the MATLAB path
%    - Compiled cec17_func MEX binary and the 'input_data' folder in the working directory
%
%  Reproducibility:
%    - Uses deterministic seeding rng(1000 + r) for runs r = 1..51
%    - Applies the official CEC2017 zero-error threshold (error < 1e-8 -> 0)

clc; clear; close all;

%% Configuration
Dlist  = 30;                 % Use [10, 30, 50, 100] for all four dimensions
funcs  = [1, 3:30];          % 29 CEC2017 functions (F2 excluded)
N      = 100;
runs   = 51;
lb     = -100;
ub     = 100;
thr    = 1e-8;               % Official CEC2017 zero-error threshold
fhd    = @cec17_func;
outDir = 'results_cec2017';

if exist('cec17_func', 'file') ~= 3
    error(['cec17_func MEX binary not found. Compile cec17_func.cpp first:\n' ...
           '  Windows: mex cec17_func.cpp -DWINDOWS\n' ...
           '  Linux/macOS: mex cec17_func.cpp']);
end
if ~exist('input_data', 'dir')
    error('Folder ''input_data'' not found in the current working directory.');
end
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Main Loop
for di = 1:numel(Dlist)
    D      = Dlist(di);
    FEmax  = 10000 * D;
    nF     = numel(funcs);
    allErr = nan(nF, runs);
    stats  = nan(nF, 5);     % Min, Median, Mean, Max, Std

    fprintf('\n================ CEC2017 Benchmark (D = %d, runs = %d) ================\n', D, runs);
    for fi = 1:nF
        func = funcs(fi);
        err  = zeros(runs, 1);
        tStart = tic;
        for r = 1:runs
            rng(1000 + r);
            bestVal = IKD_S(fhd, func, D, lb, ub, N, FEmax);
            e = bestVal - func * 100;
            if e < thr, e = 0; end
            err(r) = e;
        end
        elapsed = toc(tStart);

        allErr(fi, :) = err';
        stats(fi, :)  = [min(err), median(err), mean(err), max(err), std(err)];
        fprintf('F%-2d | Min = %.4e | Med = %.4e | Mean = %.4e | Max = %.4e | Std = %.4e | (%.1fs)\n', ...
            func, stats(fi, 1), stats(fi, 2), stats(fi, 3), stats(fi, 4), stats(fi, 5), elapsed);
    end

    %% Save results
    T_res = array2table([funcs(:), stats], ...
        'VariableNames', {'Function', 'Min', 'Median', 'Mean', 'Max', 'Std'});
    writetable(T_res, fullfile(outDir, sprintf('IKD_S_CEC2017_D%d.csv', D)));
    save(fullfile(outDir, sprintf('IKD_S_CEC2017_D%d.mat', D)), ...
        'D', 'funcs', 'runs', 'N', 'FEmax', 'allErr', 'stats', 'T_res');
end

fprintf('\nBenchmark completed. Results saved to: %s\n', outDir);
