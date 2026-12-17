%% run_complexity_benchmark.m -- CEC2017 Algorithmic Complexity Benchmark (IKD-S vs. GSK)
%
%  Computes the standard CEC2017 empirical time complexity metrics:
%     T0 : Reference arithmetic loop (1,000,000 iterations)
%     T1 : Pure objective evaluation time for FEmax = 200,000 evaluations of F18
%     T2 : Total wall-clock runtime of the optimizer for FEmax = 200,000 on F18
%     C  = (T2 - T1) / T0
%
%  Requirements:
%     - IKD_S.m and compiled cec17_func MEX binary (+ 'input_data' folder)
%     - Optional (for GSK comparison on the same machine):
%         boundConstraint.m, Gained_Shared_Junior_R1R2R3.m, Gained_Shared_Senior_R1R2R3.m
%       If the GSK helper files are not on the MATLAB path, the script automatically
%       benchmarks IKD-S alone without raising an error.

clear; clc;
format long;

%% Configuration
Ds    = [10, 30, 50];        % Append 100 if measuring D = 100 as well
func  = 18;                  % Standard CEC2017 complexity function (F18)
FEmax = 200000;
nRun  = 5;
N     = 100;
lb    = -100;
ub    = 100;
fhd   = @cec17_func;
nCal  = 5;
outDir = 'complexity_out';

assert(mod(FEmax, N) == 0, 'FEmax must be divisible by population size N.');
if exist('cec17_func', 'file') ~= 3
    error('cec17_func MEX binary not found on the MATLAB path.');
end
if ~exist('input_data', 'dir')
    error('Folder ''input_data'' not found in the current working directory.');
end
if ~exist(outDir, 'dir'), mkdir(outDir); end

hasGSK = (exist('boundConstraint', 'file') == 2) && ...
         (exist('Gained_Shared_Junior_R1R2R3', 'file') == 2) && ...
         (exist('Gained_Shared_Senior_R1R2R3', 'file') == 2);
if ~hasGSK
    fprintf(['Note: Optional GSK helper files (boundConstraint.m, ' ...
             'Gained_Shared_Junior_R1R2R3.m, Gained_Shared_Senior_R1R2R3.m) ' ...
             'were not found.\nRunning IKD-S complexity benchmark only.\n']);
end

%% T0: Standard CEC2017 Computational Loop
t0 = zeros(nCal, 1);
for q = 1:nCal
    tic;
    for i = 1:1000000
        x = i + 0.55;
        x = x + x;
        x = x / 2;
        x = x * x;
        x = sqrt(x);
        x = log(x);
        x = exp(x);
        x = x / (x + 2);
    end
    t0(q) = toc;
end
T0 = mean(t0);
fprintf('\nT0 = %.6f s\n', T0);

%% Main Complexity Measurements
R = nan(numel(Ds), 5);  % [T1, T2_IKD, C_IKD, T2_GSK, C_GSK]

for id = 1:numel(Ds)
    D = Ds(id);
    fprintf('\n====================================\n');
    fprintf('Dimension D = %d\n', D);
    fprintf('====================================\n');

    % T1: Pure objective function evaluation time
    X  = lb + (ub - lb) * rand(D, N);
    t1 = zeros(nCal, 1);
    for q = 1:nCal
        tic;
        for k = 1:(FEmax / N)
            feval(fhd, X, func);
        end
        t1(q) = toc;
    end
    T1 = mean(t1);

    % T2: IKD-S
    tIKD = zeros(nRun, 1);
    for r = 1:nRun
        rng(1000 + r);
        tic;
        IKD_S(fhd, func, D, lb, ub, N, FEmax);
        tIKD(r) = toc;
    end
    T2_IKD = mean(tIKD);
    C_IKD  = (T2_IKD - T1) / T0;

    % T2: GSK (optional)
    T2_GSK = NaN;
    C_GSK  = NaN;
    if hasGSK
        tGSK = zeros(nRun, 1);
        for r = 1:nRun
            rng(2000 + r);
            tic;
            gsk_complexity_run(fhd, func, D, lb, ub, FEmax, N);
            tGSK(r) = toc;
        end
        T2_GSK = mean(tGSK);
        C_GSK  = (T2_GSK - T1) / T0;
    end

    R(id, :) = [T1, T2_IKD, C_IKD, T2_GSK, C_GSK];

    fprintf('T1       = %.6f s\n', T1);
    fprintf('IKD-S T2 = %.6f s | (T2-T1)/T0 = %.4f\n', T2_IKD, C_IKD);
    if hasGSK
        fprintf('GSK   T2 = %.6f s | (T2-T1)/T0 = %.4f\n', T2_GSK, C_GSK);
    end
end

%% Save Summary Table
Tab = table(Ds(:), repmat(T0, numel(Ds), 1), R(:, 1), R(:, 2), R(:, 3), R(:, 4), R(:, 5), ...
    'VariableNames', {'D', 'T0', 'T1', 'T2_IKD', 'Complexity_IKD', 'T2_GSK', 'Complexity_GSK'});
disp(Tab);

writetable(Tab, fullfile(outDir, 'IKD_GSK_complexity.csv'));
save(fullfile(outDir, 'IKD_GSK_complexity.mat'), 'Tab', 'R', 'T0', 'Ds', 'FEmax', 'nRun', 'N');
fprintf('\nComplexity experiment completed. Results saved to: %s\n', outDir);

%% =========================================================================
function gsk_complexity_run(fhd, func, D, lb, ub, max_nfes, pop_size)
% Reference GSK runner preserving original GSK operators and update equations.
    KF = 0.5;
    KR = 0.9;
    lu = [lb * ones(1, D); ub * ones(1, D)];

    popold  = repmat(lu(1, :), pop_size, 1) + ...
              rand(pop_size, D) .* repmat(lu(2, :) - lu(1, :), pop_size, 1);
    fitness = feval(fhd, popold', func);
    fitness = fitness(:);

    nfes  = pop_size;
    G_Max = fix(max_nfes / pop_size);
    K     = 10 * ones(pop_size, 1);
    g     = 0;

    while nfes < max_nfes
        g = g + 1;
        D_Junior = ceil(D * (1 - g / G_Max).^K);
        pop      = popold;

        [~, indBest] = sort(fitness, 'ascend');
        [Rg1, Rg2, Rg3] = Gained_Shared_Junior_R1R2R3(indBest);
        [R1,  R2,  R3]  = Gained_Shared_Senior_R1R2R3(indBest);

        % Junior phase
        R01 = (1:pop_size)';
        Gained_Shared_Junior = zeros(pop_size, D);
        ind1 = fitness(R01) > fitness(Rg3);
        if any(ind1)
            Gained_Shared_Junior(ind1, :) = pop(ind1, :) + KF .* ...
                (pop(Rg1(ind1), :) - pop(Rg2(ind1), :) + pop(Rg3(ind1), :) - pop(ind1, :));
        end
        ind2 = ~ind1;
        if any(ind2)
            Gained_Shared_Junior(ind2, :) = pop(ind2, :) + KF .* ...
                (pop(Rg1(ind2), :) - pop(Rg2(ind2), :) + pop(ind2, :) - pop(Rg3(ind2), :));
        end

        % Senior phase
        R0 = (1:pop_size)';
        Gained_Shared_Senior = zeros(pop_size, D);
        ind1 = fitness(R0) > fitness(R2);
        if any(ind1)
            Gained_Shared_Senior(ind1, :) = pop(ind1, :) + KF .* ...
                (pop(R1(ind1), :) - pop(ind1, :) + pop(R2(ind1), :) - pop(R3(ind1), :));
        end
        ind2 = ~ind1;
        if any(ind2)
            Gained_Shared_Senior(ind2, :) = pop(ind2, :) + KF .* ...
                (pop(R1(ind2), :) - pop(R2(ind2), :) + pop(ind2, :) - pop(R3(ind2), :));
        end

        % Boundary handling
        Gained_Shared_Junior = boundConstraint(Gained_Shared_Junior, pop, lu);
        Gained_Shared_Senior = boundConstraint(Gained_Shared_Senior, pop, lu);

        % Dimension masks & offspring (preserves exact original GSK mask logic)
        jMaskRaw   = rand(pop_size, D) <= (D_Junior(:, ones(1, D)) ./ D);
        maskJunior = jMaskRaw  & (rand(pop_size, D) <= KR);
        maskSenior = ~jMaskRaw & (rand(pop_size, D) <= KR);

        ui = pop;
        ui(maskJunior) = Gained_Shared_Junior(maskJunior);
        ui(maskSenior) = Gained_Shared_Senior(maskSenior);

        children_fitness = feval(fhd, ui', func);
        children_fitness = children_fitness(:);

        [fitness, childBetter] = min([fitness, children_fitness], [], 2);
        popold = pop;
        popold(childBetter == 2, :) = ui(childBetter == 2, :);
        nfes = nfes + pop_size;
    end
end
