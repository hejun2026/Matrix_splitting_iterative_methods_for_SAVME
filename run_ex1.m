function run_ex1()
%RUN_EX1  Example 1: main experiment, all methods, w-search, timing.
diary ex1.log; diary on;
fprintf('=== Example 1 started: %s ===\n', datestr(now));
rng(1);
% warm-up (JIT)
[A0,B0] = build_ex(30,0.2); I30 = eye(30);
savme_solve(A0,B0,I30,I30,ones(30),zeros(30),'L-J',[],2,1e-6,1000);
savme_solve(A0,B0,I30,I30,ones(30),zeros(30),'TA-SSOR',0.7,2,1e-6,1000);
savme_solve(A0,B0,I30,I30,ones(30),zeros(30),'Picard-GS',[],2,1e-6,20);

tk = 2; tol = 1e-6;
ns = [10 20 50 100 200 500 1000];
fixed_methods = {'L-J'; 'L-GS'; 'R-J'; 'R-GS'; 'TA-J'; 'TA-GS'; 'Picard-GS'};
omega_methods = {'L-SOR'; 'L-SSOR'; 'R-SOR'; 'R-SSOR'; 'LT-SOR'; 'LT-HSS'; ...
                 'RT-SOR'; 'RT-HSS'; 'TA-SOR'; 'TA-SSOR'};
isHSS = @(m) any(strcmp(m, {'LT-HSS','RT-HSS'}));

nrows = numel(fixed_methods) + numel(omega_methods);
tab = cell(nrows, numel(ns));   % each entry [IT CPU RES w flag]
wcache = struct();
mnames = [fixed_methods; omega_methods];

for n = ns
    fprintf('--- n = %d ---\n', n);
    [A,B] = build_ex(n,0.2); C = eye(n); D = eye(n); E = ones(n); X0 = zeros(n);
    rep = 5; if n >= 500, rep = 3; end; if n >= 1000, rep = 1; end
    % ---- fixed-parameter methods ----
    for mi = 1:numel(fixed_methods)
        m = fixed_methods{mi};
        best = timed_run(A,B,C,D,E,X0,m,[],tk,tol,rep);
        tab{mi, n==ns} = best; %#ok<*SAGROW>
        printrow(m, best, n);
    end
    % ---- parameterized methods ----
    for mj = 1:numel(omega_methods)
        mk = numel(fixed_methods)+mj;
        m = omega_methods{mj};
        mkey = strrep(m,'-','_');
        if n < 1000
            if isHSS(m), grid0 = 1.0:0.05:3.0; else, grid0 = 0.05:0.05:1.95; end
            bestw = wsearch(A,B,C,D,E,X0,m,grid0,tk,tol);
            if ~isempty(bestw)
                wfine = bestw + (-0.04:0.01:0.04);
                wfine = wfine(wfine > 0.01 & wfine < 1.99);
                if isHSS(m), wfine = wfine(wfine < 3.5); end
                wfine = unique([bestw, wfine]);
                bestw2 = wsearch(A,B,C,D,E,X0,m,wfine,tk,tol);
                if ~isempty(bestw2), bestw = bestw2; end
            end
            wcache.(mkey) = bestw;
        else
            bestw = wcache.(mkey);
        end
        if isempty(bestw)
            tab{mk, n==ns} = [NaN NaN NaN NaN 0];
            printrow(m, [NaN NaN NaN NaN 0], n);
            continue;
        end
        best = timed_run(A,B,C,D,E,X0,m,bestw,tk,tol,rep);
        best(4) = bestw;
        tab{mk, n==ns} = best;
        printrow(m, best, n);
    end
    % store wcache snapshot
    save('ex1_tab.mat','tab','mnames','ns','wcache');
end
fprintf('=== Example 1 done ===\n');
diary off;

    function printrow(m, b, nn)
        if b(5) == 1
            fprintf('%-9s n=%4d  w*= %-5.2f IT= %5d  CPU= %9.5f  RES= %8.2e\n', ...
                m, nn, b(4), b(1), b(2), b(3));
        else
            fprintf('%-9s n=%4d  w*= %-5.2f IT=   /     CPU=     /      RES= /\n', ...
                m, nn, b(4));
        end
    end
end

function best = timed_run(A,B,C,D,E,X0,m,w,tk,tol,rep)
    best = [nan nan nan nan 0];
    for r = 1:rep
        o = savme_solve(A,B,C,D,E,X0,m,w,tk,tol,100000);
        if o.flag == 1 && (isnan(best(2)) || o.CPU < best(2))
            best = [o.IT o.CPU o.RES nan 1];
        end
    end
end

function bestw = wsearch(A,B,C,D,E,X0,m,gridw,tk,tol)
    bestIT = inf; bestw = [];
    for w = gridw
        o = savme_solve(A,B,C,D,E,X0,m,w,tk,tol,300);
        if o.flag == 1 && o.IT < bestIT
            bestIT = o.IT; bestw = w;
        end
    end
end
