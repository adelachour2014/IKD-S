function [bestFit, bestX, curve, Khist, FE] = IKD_S(fhd, func, D, lb, ub, N, FEmax, K0, Kmin, Ts, tau)
%% IKD_S : Simplified Ibn Khaldun Optimization Algorithm (IKD-S)
%
%  Usage (CEC2017):
%     [bestFit, bestX, curve, Khist, FE] = IKD_S(@cec17_func, func, D, -100, 100);
%
%  Inputs:
%     fhd    - Objective function handle (expects D x M matrix, returns 1 x M or M x 1)
%     func   - Benchmark function index passed to fhd
%     D      - Problem dimensionality
%     lb     - Lower bound (scalar or 1 x D vector)
%     ub     - Upper bound (scalar or 1 x D vector)
%     N      - Population size                                       (default: 100)
%     FEmax  - Maximum number of function evaluations                (default: 10000*D)
%     K0     - Initial number of tribes                              (default: round(N/3))
%     Kmin   - Minimum number of tribes                              (default: 2)
%     Ts     - Stagnation threshold (generations before luxury)      (default: 100)
%     tau    - Closeness threshold relative to population diversity  (default: 0.02)
%
%  Fixed internal crisis-module parameters (Algorithm 1 in the paper):
%     pLux = 0.5  - Non-leader re-creation probability under luxury (stagnation)
%     pDiv = 0.9  - Non-leader re-creation probability under low tribe diversity
%     eta  = 0.9  - Budget fraction cutoff for crisis handling (FE < eta * FEmax)
%
%  Outputs:
%     bestFit - Best objective value found
%     bestX   - Best decision vector found (1 x D)
%     curve   - Best-so-far objective value recorded after each generation
%     Khist   - Number of active tribes recorded after each generation
%     FE      - Total number of function evaluations consumed (strictly <= FEmax)
%
%  Note:
%     Numerically and RNG-wise identical to the reference implementation
%     (ikd_paperv1.m) used in the manuscript experiments.

    if nargin < 6  || isempty(N),     N     = 100;         end
    if nargin < 7  || isempty(FEmax), FEmax = 10000 * D;   end
    if nargin < 8  || isempty(K0),    K0    = round(N/3);  end
    if nargin < 9  || isempty(Kmin),  Kmin  = 2;           end
    if nargin < 10 || isempty(Ts),    Ts    = 100;         end
    if nargin < 11 || isempty(tau),   tau   = 0.02;        end

    pLux = 0.5;   % Re-creation probability when a tribe enters luxury
    pDiv = 0.9;   % Re-creation probability when a tribe is too close
    eta  = 0.9;   % Crisis module active only while FE < eta * FEmax

    if isscalar(lb), lb = lb * ones(1, D); end
    if isscalar(ub), ub = ub * ones(1, D); end
    evalf = @(P) reshape(feval(fhd, P', func), [], 1);

    %% 1. Initialization
    X        = lb + (ub - lb) .* rand(N, D);
    fit      = evalf(X);
    FE       = N;
    tribe    = mod(randperm(N)', K0) + 1;  % Initial balanced assignment to K0 tribes
    active   = true(K0, 1);                % Indicator of active tribes V_t
    stall    = zeros(K0, 1);               % Stagnation counter s_v
    leadBest = inf(K0, 1);                 % Best leader fitness per tribe

    [bestFit, ib] = min(fit);
    bestX = X(ib, :);

    estGen = max(1, ceil((FEmax - N) / N) + 5);
    curve  = nan(estGen, 1);
    Khist  = nan(estGen, 1);
    g      = 1;
    curve(g) = bestFit;
    Khist(g) = K0;

    LB = repmat(lb, N, 1);
    UB = repmat(ub, N, 1);

    %% 2. Main Optimization Loop
    while FE < FEmax
        % 2.1 Leaders L_v, rank-based asabiyyah a_v, and stagnation counters s_v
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
        asab(act(ord)) = 1 - (0:K-1)' / max(K - 1, 1);  % 1 = strongest, 0 = weakest

        for v = act'
            if fit(Lead(v)) < leadBest(v) - 1e-12
                leadBest(v) = fit(Lead(v));
                stall(v)    = 0;
            else
                stall(v)    = stall(v) + 1;
            end
        end

        % 2.2 Movement towards own leader, foreign leader, and shura difference
        a     = asab(tribe);
        own   = X(Lead(tribe), :);
        other = X(Lead(act(randi(K, N, 1))), :);
        p     = randi(N, N, 1);
        q     = randi(N, N, 1);

        V = X + a .* rand(N, 1) .* (own   - X) ...
              + (1 - a) .* rand(N, 1) .* (other - X) ...
              + rand(N, 1) .* (X(p, :) - X(q, :));

        % Binomial crossover with per-individual rate and mandatory dimension j_rand
        mask = rand(N, D) < rand(N, 1);
        mask(sub2ind([N, D], (1:N)', randi(D, N, 1))) = true;
        U = X;
        U(mask) = V(mask);

        % Halfway-to-bound boundary handling
        lo = U < LB;  U(lo) = (X(lo) + LB(lo)) / 2;
        hi = U > UB;  U(hi) = (X(hi) + UB(hi)) / 2;

        % 2.3 Budget-capped evaluation and greedy selection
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

        % 2.4 Crisis module: closeness / luxury -> re-creation and decline or re-founding
        if FE < eta * FEmax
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
                if ~(tooClose || stall(v) >= Ts), continue; end

                if tooClose
                    pRe = pDiv;
                else
                    pRe = pLux;
                end

                [~, j] = min(fit(m));
                lead   = m(j);                  % Tribe leader is preserved
                rest   = m(m ~= lead);
                re     = rest(rand(numel(rest), 1) < pRe);
                re     = re(1:min(numel(re), FEmax - FE));
                if ~isempty(re)
                    X(re, :) = lb + (ub - lb) .* rand(numel(re), D);
                    fit(re)  = evalf(X(re, :));
                    FE       = FE + numel(re);
                end

                if sum(active) > Kt             % Decline: dissolve and migrate
                    active(v) = false;
                    tg        = find(active);
                    tribe(m)  = tg(randi(numel(tg), numel(m), 1));
                else                            % Re-found in place
                    stall(v)    = 0;
                    leadBest(v) = fit(lead);
                end
            end
        end

        % 2.5 Update global best and history
        [cf, ib] = min(fit);
        if cf < bestFit
            bestFit = cf;
            bestX   = X(ib, :);
        end
        g = g + 1;
        curve(g, 1) = bestFit;
        Khist(g, 1) = sum(active);
    end

    curve = curve(1:g);
    Khist = Khist(1:g);
end
