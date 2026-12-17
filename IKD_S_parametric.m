function [bestFit, curve, feH, FE] = IKD_S_parametric(fhd, func, D, lb, ub, FEmax, par)
%% IKD_S_parametric : Parameterized IKD-S for sensitivity analysis
%
%  Executes the exact same operations, order, and RNG sequence as IKD_S.m,
%  while exposing all control parameters via the optional struct 'par'.
%
%  Optional fields of 'par' (defaults in brackets):
%     N        [100]        Population size
%     K0       [round(N/3)] Initial number of tribes
%     Kmin     [2]          Minimum number of tribes
%     Ts (or T)[100]        Stagnation patience (generations before luxury)
%     tau      [0.02]       Closeness threshold relative to population diversity
%     pLux     [0.5]        Re-creation probability under luxury
%     pDiv     [0.9]        Re-creation probability when too close
%     eta (or endFrac) [0.9] Budget fraction cutoff for crisis handling
%
%  Outputs:
%     bestFit - Best objective value found
%     curve   - Best-so-far objective value after each generation
%     feH     - Cumulative function evaluations after each generation
%     FE      - Total function evaluations consumed (strictly <= FEmax)

    if nargin < 7 || isempty(par), par = struct(); end

    N    = getf(par, 'N', 100);
    K0   = getf(par, 'K0', round(N / 3));
    Kmin = getf(par, 'Kmin', 2);
    if isfield(par, 'Ts') && ~isempty(par.Ts)
        Ts = par.Ts;
    else
        Ts = getf(par, 'T', 100);
    end
    tau  = getf(par, 'tau', 0.02);
    pLux = getf(par, 'pLux', 0.5);
    pDiv = getf(par, 'pDiv', 0.9);
    if isfield(par, 'eta') && ~isempty(par.eta)
        eta = par.eta;
    else
        eta = getf(par, 'endFrac', 0.9);
    end

    if isscalar(lb), lb = lb * ones(1, D); end
    if isscalar(ub), ub = ub * ones(1, D); end
    evalf = @(P) reshape(feval(fhd, P', func), [], 1);

    %% Initialization
    X        = lb + (ub - lb) .* rand(N, D);
    fit      = evalf(X);
    FE       = N;
    tribe    = mod(randperm(N)', K0) + 1;
    active   = true(K0, 1);
    stall    = zeros(K0, 1);
    leadBest = inf(K0, 1);

    [bestFit, ib] = min(fit); %#ok<ASGLU>
    estGen   = max(1, ceil((FEmax - N) / N) + 5);
    curve    = nan(estGen, 1);
    feH      = nan(estGen, 1);
    g        = 1;
    curve(g) = bestFit;
    feH(g)   = FE;

    LB = repmat(lb, N, 1);
    UB = repmat(ub, N, 1);

    %% Main loop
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

        a     = asab(tribe);
        own   = X(Lead(tribe), :);
        other = X(Lead(act(randi(K, N, 1))), :);
        p     = randi(N, N, 1);
        q     = randi(N, N, 1);

        V = X + a .* rand(N, 1) .* (own   - X) ...
              + (1 - a) .* rand(N, 1) .* (other - X) ...
              + rand(N, 1) .* (X(p, :) - X(q, :));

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

        cf = min(fit);
        if cf < bestFit, bestFit = cf; end
        g = g + 1;
        curve(g, 1) = bestFit;
        feH(g, 1)   = FE;
    end

    curve = curve(1:g);
    feH   = feH(1:g);
end

function v = getf(s, name, def)
    if isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = def;
    end
end
