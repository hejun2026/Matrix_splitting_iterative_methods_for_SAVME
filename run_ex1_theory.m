function run_ex1_theory()
%RUN_EX1_THEORY  Spectral verification table for Example 1.
diary ex1_theory.log; diary on;
ns = [10 20 50 100 200 500 1000];
tk = 3;
% use the optimal omega found by run_ex1 when available
wcache = struct();
if exist('ex1_tab.mat','file')
    ld = load('ex1_tab.mat');
    if isfield(ld,'wcache'), wcache = ld.wcache; end
end
fprintf('=== Theory table, Example 1 (C=D=I) ===\n');
for n = ns
    [A,B] = build_ex(n,0.2); C = eye(n); D = eye(n);
    q = theory_quantities(A,B,C,D,[],[],[]);
    fprintf('n=%4d  sminA*sminB=%.4f  gamma=%.4f  tau=%.4f  theta=%.4f\n', ...
        n, q.prod, q.gamma, q.tau, q.theta);
    methw = {'L-J','','L-GS','','L-SOR','','L-SSOR','','R-J','', ...
             'R-GS','','R-SOR','','R-SSOR','','LT-SOR','','LT-HSS','', ...
             'RT-SOR','','RT-HSS','','TA-J','','TA-GS','','TA-SOR','','TA-SSOR',''};
    if n >= 500
        methw = {'L-J','','L-GS','','L-SOR','','L-SSOR','','R-J','', ...
                 'R-GS','','R-SOR','','R-SSOR','','LT-SOR','','RT-SOR','', ...
                 'TA-J','','TA-GS','','TA-SOR','','TA-SSOR',''};
    end
    k = 1;
    while k <= numel(methw)
        m = methw{k};
        mk = strrep(m,'-','_');
        ws = methw{k+1};
        if isfield(wcache,mk), w = wcache.(mk);
        elseif isnumeric(ws) && ~isempty(ws), w = ws; else, w = []; end
        if isfield(wcache,mk), w = wcache.(mk); end
        if isempty(w), w = 0.8; end
        if contains(m,'HSS') && ~isfield(wcache,mk), w = 2.0; end
        qq = theory_quantities(A,B,C,D,m,w,tk);
        fprintf('   %-8s rho=%.4f  ||T||2=%.4f ||T^2||2=%.5f ||T^3||2=%.5f  S=%d\n', ...
            m, qq.rho, qq.Tn{1}, qq.Tn{2}, qq.Tn{3}, qq.S);
        k = k+2;
    end
end
fprintf('=== done ===\n');
diary off;
end
