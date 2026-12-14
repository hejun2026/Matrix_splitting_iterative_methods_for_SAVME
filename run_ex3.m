function run_ex3()
%RUN_EX3  Example 3: large-scale comparison (n = 1000, 2000) incl. Picard-GS.
diary ex3.log; diary on;
fprintf('=== Example 3 started: %s ===\n', datestr(now));
rng(1);
tk = 2; tol = 1e-6; maxit = 100000;
[A0,B0] = build_ex(30,0.2); I30 = eye(30);
savme_solve(A0,B0,I30,I30,ones(30),zeros(30),'L-J',[],2,1e-6,1000);
savme_solve(A0,B0,I30,I30,ones(30),zeros(30),'Picard-GS',[],2,1e-6,20);

% reuse optimal parameters found in Example 1 at n=500/1000
if exist('ex1_tab.mat','file')
    ld = load('ex1_tab.mat');
    if isfield(ld,'wcache'), wtab = ld.wcache; else, wtab = []; end
else
    wtab = [];
end
getw = @(m) local_getw(wtab, m);

ns = [1000 2000];
ms = {'L-J';'L-GS';'L-SOR';'L-SSOR';'R-GS';'R-SSOR';'LT-SOR';'RT-SOR'; ...
      'TA-J';'TA-GS';'TA-SOR';'TA-SSOR';'Picard-GS'};
for n = ns
    fprintf('--- n = %d ---\n', n);
    [A,B] = build_ex(n,0.2); C = eye(n); D = eye(n); E = ones(n); X0 = zeros(n);
    rep = 2; if n>=2000, rep = 1; end
    for mi = 1:numel(ms)
        m = ms{mi};
        w = getw(m);
        best = [inf inf inf 0 0];
        for r = 1:rep
            o = savme_solve(A,B,C,D,E,X0,m,w,tk,tol,maxit);
            if o.flag==1 && o.CPU < best(2)
                best = [o.IT o.CPU o.RES w 1];
            end
        end
        if best(1)==inf
            fprintf('%-9s n=%4d  /  (not converged or overflow)\n', m, n);
        else
            fprintf('%-9s n=%4d  w=%-5.2f IT=%4d  CPU=%9.3f  RES=%8.2e\n', ...
                m, n, w, best(1), best(2), best(3));
        end
    end
end
fprintf('=== Example 3 done ===\n');
diary off;
end

function w = local_getw(wtab, m)
if ~isempty(wtab) && isfield(wtab, strrep(m,'-','_'))
    w = wtab.(strrep(m,'-','_'));
elseif contains(m,'HSS')
    w = 2.5;
else
    w = 0.75;
end
end
