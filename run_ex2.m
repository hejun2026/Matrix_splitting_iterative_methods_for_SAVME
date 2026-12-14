function run_ex2()
%RUN_EX2  Example 2: robustness w.r.t. data, parameters, initial guess + inexact test.
diary ex2.log; diary on;
fprintf('=== Example 2 started: %s ===\n', datestr(now));
rng(2026);
tk = 2; tol = 1e-6; maxit = 100;
n = 200;
methods = {'L-GS','','L-SSOR',0.52,'R-GS','','R-SSOR',0.69,'TA-GS','','TA-SSOR',0.33};
nseed = 20;
settings = struct('name',{},'q',{},'Ctype',{},'Dtype',{},'Etype',{},'X0type',{});
settings(1) = struct('name','S1: C=D=I, q=0.2, E=ones, X0=0','q',0.2,'Ctype','I','Dtype','I','Etype','ones','X0type','zero');
settings(2) = struct('name','S2: random C,D (smax=0.5), random E, random X0','q',0.2,'Ctype','r05','Dtype','r05','Etype','randn','X0type','randn');
settings(3) = struct('name','S3: q=0.3, random C,D (smax=0.5), random E, X0=0','q',0.3,'Ctype','r05','Dtype','r05','Etype','randn','X0type','zero');
settings(4) = struct('name','S4: q=0.1, C=0.5I, D=2I, random E, random X0','q',0.1,'Ctype','d05','Dtype','d2','Etype','randn','X0type','randn');

fid = fopen('ex2_table.txt','w');
for si = 1:numel(settings)
    S = settings(si);
    fprintf(fid, '%s\n', S.name); fprintf('%s\n', S.name);
    rng(100+si*1000);
    [A,B] = build_ex(n, S.q);
    C = mkcd(n, S.Ctype); D = mkcd(n, S.Dtype);
    fprintf(fid, '  gamma = %.4f\n', max(svd(C))*max(svd(D))/(min(svd(A))*min(svd(B))));
    fprintf('  gamma = %.4f\n', max(svd(C))*max(svd(D))/(min(svd(A))*min(svd(B))));
    k = 1;
    while k <= numel(methods)
        m = methods{k};
        ws = methods{k+1};
        if isnumeric(ws) && ~isempty(ws), w = ws; else, w = []; end
        % spectral radius of the composite iteration matrix for this setting
        try
            if strcmp(m,'L-SSOR'), wm = 0.50; elseif strcmp(m,'R-SSOR'), wm = 0.62;
            elseif strcmp(m,'TA-SSOR'), wm = 0.33; else, wm = []; end
            qq = theory_quantities(A,B,C,D,m,wm,2);
            rhostr = sprintf('rho=%.3f', qq.rho);
        catch
            rhostr = 'rho= n/a';
        end
        its = zeros(nseed,1); oks = 0;
        for s = 1:nseed
            rng(100+si*1000+s);
            if strcmp(S.Etype,'ones'), E = ones(n); else, E = randn(n); end
            if strcmp(S.X0type,'zero'), X0 = zeros(n); else, X0 = randn(n); end
            o = savme_solve(A,B,C,D,E,X0,m,w,tk,tol,maxit);
            its(s) = o.IT; if o.flag==1, oks = oks+1; end
        end
        fprintf(fid, '  %-8s  mean IT = %7.2f  max IT = %5d  conv %d/%d  %s\n', ...
            m, mean(its), max(its), oks, nseed, rhostr);
        fprintf('  %-8s  mean IT = %7.2f  max IT = %5d  conv %d/%d  %s\n', ...
            m, mean(its), max(its), oks, nseed, rhostr);
        k = k+2;
    end
end

% ---------- inexact inner solves (Theorem 2.3) ----------
fprintf(fid, '\nInexact inner solves, L-GS, n=200, seed fixed:\n');
fprintf('\nInexact inner solves (Theorem 2.3), L-GS, n=200:\n');
rng(555);
[A,B] = build_ex(n,0.2); C = eye(n); D = eye(n); E = ones(n); X0 = zeros(n);
for eta = [1e-2 1e-4 1e-6]
    [Xf,ITf,RESf] = savme_inexact(A,B,C,D,E,X0,'L-GS',[],tk,tol,5000,eta);
    fprintf(fid, '  eta=%g: IT=%d, final RES=%.3e\n', eta, ITf, RESf);
    fprintf('  eta=%g: IT=%d, final RES=%.3e\n', eta, ITf, RESf);
end
[Xe,ITe,RESe] = savme_solve(A,B,C,D,E,X0,'L-GS',[],tk,tol,5000); %#ok<ASGLU>
fprintf(fid, '  eta=0  (exact): IT=%d, final RES=%.3e\n', ITe, RESe);
fprintf('  eta=0  (exact): IT=%d, final RES=%.3e\n', ITe, RESe);
fclose(fid);
save('ex2_done.mat','done_flag');
fprintf('=== Example 2 done ===\n');
diary off;
end

function M = mkcd(n, type)
switch type
    case 'I',  M = eye(n);
    case 'r05'
        M = randn(n);
        M = 0.5*M/norm(M,2);
    case 'd05', M = 0.5*eye(n);
    case 'd2',  M = 2*eye(n);
end
end
