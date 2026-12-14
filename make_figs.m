function make_figs()
%MAKE_FIGS  Generate all figures for the revised paper (PDF, vector).
diary figs.log; diary on;
if ~exist('figs','dir'), mkdir('figs'); end
rng(1);
set(0,'DefaultAxesFontSize',12,'DefaultLineLineWidth',1.4);

% ---------------- Fig 1: eigenvalue spectra of iteration matrices (n=100) ----
n = 100; q = 0.2;
[A,B] = build_ex(n,q); C = eye(n); D = eye(n); E = ones(n); X0 = zeros(n);
meths = {'L-J','','L-GS','','L-SOR','','L-SSOR','','LT-SOR','','TA-SSOR',''};
% w values: take from ex1_tab if available, else defaults (legal field names only)
wdef = struct('L_SOR',0.8,'L_SSOR',0.9,'LT_SOR',0.8,'TA_SSOR',0.9);
if exist('ex1_tab.mat','file')
    ld = load('ex1_tab.mat');
    if isfield(ld,'wcache')
        wdef = ld.wcache;
    end
end
figure('Position',[100 100 1100 620],'Color','w');
tt = {'L-J','L-GS','L-SOR','L-SSOR','LT-SOR','TA-SSOR'};
for p = 1:6
    m = meths{2*p-1};
    mk = strrep(m,'-','_');
    if isfield(wdef,mk), w = wdef.(mk); else, w = []; end
    [ll, rhol] = iter_eigs(A,B,m,w);
    subplot(2,3,p);
    th = linspace(0,2*pi,200);
    plot(cos(th),sin(th),'k-','LineWidth',0.8); hold on;
    plot(real(ll),imag(ll),'bo','MarkerSize',3,'MarkerFaceColor',[0.2 0.4 0.8]);
    axis equal; axis([-1.2 1.2 -1.2 1.2]);
    title(sprintf('%s  (\\rho=%.3f)', tt{p}, rhol));
    if p > 3, xlabel('Re'); end
    if mod(p-1,3)==0, ylabel('Im'); end
    grid on;
end
print(gcf,'figs/fig_spectra.pdf','-dpdf','-painters','-bestfit');

% ---------------- Fig 2: convergence histories n=100 ---------------------------
hists = {};
mnames = {};
mlist = {'Picard-GS','','L-J','','L-GS','','L-SOR','','L-SSOR','','R-J','', ...
         'R-GS','','R-SOR','','R-SSOR','','LT-SOR','','LT-HSS','', ...
         'RT-SOR','','RT-HSS','','TA-J','','TA-GS','','TA-SOR','','TA-SSOR',''};
k = 1;
while k <= numel(mlist)
    m = mlist{k};
    ws = mlist{k+1};
    mk = strrep(m,'-','_');
    if isfield(wdef,mk), w = wdef.(mk); else, w = []; end
    [rv, ok] = run_hist(A,B,C,D,E,X0,m,w,2,1e-8,300);
    if ok
        hists{end+1} = rv; %#ok<SAGROW>
        mnames{end+1} = m; %#ok<SAGROW>
    end
    k = k+2;
end
mkfig(hists, mnames, 'figs/fig_hist100.pdf', 'n = 100');

% ---------------- Fig 3: convergence histories n=1000 --------------------------
figure('Position',[100 100 900 560],'Color','w');
n = 1000;
[A,B] = build_ex(n,q); C = eye(n); D = eye(n); E = ones(n); X0 = zeros(n);
mlist2 = {'Picard-GS','','L-J','','L-GS','','L-SSOR','','R-GS','','TA-J','','TA-GS','','TA-SSOR',''};
hists = {}; mnames = {};
k = 1;
while k <= numel(mlist2)
    m = mlist2{k};
    mk = strrep(m,'-','_');
    if isfield(wdef,mk), w = wdef.(mk); else, w = []; end
    [rv, ok] = run_hist(A,B,C,D,E,X0,m,w,2,1e-8,300);
    if ok
        hists{end+1} = rv; mnames{end+1} = m;
    end
    k = k+2;
end
mkfig(hists, mnames, 'figs/fig_hist1000.pdf', 'n = 1000');

% ---------------- Fig 4: CPU time vs n -----------------------------------------
if exist('ex1_tab.mat','file')
    ld = load('ex1_tab.mat');
    tab = ld.tab; ns = ld.ns; mnames = ld.mnames;
    figure('Position',[100 100 900 560],'Color','w');
    pick = {'Picard-GS','L-J','L-GS','L-SSOR','R-SSOR','TA-GS','TA-SSOR'};
    col = lines(numel(pick));
    for pp = 1:numel(pick)
        mi = find(strcmp(mnames,pick{pp}));
        if isempty(mi), continue; end
        y = arrayfun(@(j) tab{mi,j}(2), 1:numel(ns));
        f = arrayfun(@(j) tab{mi,j}(5), 1:numel(ns));
        y(f==0) = NaN;
        semilogy(ns, y*1000, '-o', 'Color', col(pp,:), 'MarkerFaceColor', col(pp,:), ...
            'MarkerSize', 5, 'DisplayName', pick{pp}); hold on;
    end
    grid on; xlabel('n'); ylabel('CPU time (ms)');
    legend('Location','northwest','FontSize',10);
    title('CPU time versus problem size (Example 1)');
    print(gcf,'figs/fig_cost.pdf','-dpdf','-painters','-bestfit');
end
fprintf('=== figures done ===\n');
diary off;
end

function [rv, ok] = run_hist(A,B,C,D,E,X0,m,w,tk,tol,maxit)
rv = []; ok = false;
n = size(A,1); invB = B\eye(n);
ne = norm(E,'fro');
try
    if strcmp(m,'Picard-GS')
        P = kron(sparse(B'),sparse(A)); Q = kron(sparse(D'),sparse(C));
        Mp = tril(P); Np = Mp-P;
        x = X0(:); e = E(:); it = 0;
        rv(1) = norm(A*X0*B + C*abs(X0)*D - E,'fro')/ne;
        while it < maxit
            x = Mp\(Np*x + e - Q*abs(x));
            X = reshape(x,n,n);
            it = it+1;
            rv(end+1) = norm(A*X*B + C*abs(X)*D - E,'fro')/ne; %#ok<SAGROW>
            if rv(end) < tol, ok = true; break; end
            if ~isfinite(rv(end)) || rv(end) > realmax/10, break; end
        end
        return;
    end
    [fam, rem0] = strtok(m,'-'); spl = rem0(2:end);
    switch fam
        case 'L', [M1,N1] = split_of(A,spl,w); T = M1\N1;
        case 'R', [M2,N2] = split_of(B,spl,w); T = N2*(M2\eye(n)); invM = M2\eye(n);
        case 'LT'
            [M1,N1] = split_of(A,spl,w); [Mb,Nb] = split_of_bar(A,spl,w);
            T1a = M1\N1; Tb = Mb\Nb; G = Tb*T1a;
        case 'RT'
            [M2,N2] = split_of(B,spl,w); [Mb,Nb] = split_of_bar(B,spl,w);
            invM = M2\eye(n); invMb = Mb\eye(n);
            T2a = N2*invM; Tbar = Nb*invMb; R = T2a*Tbar;
        case 'TA'
            [M1,~] = split_of(A,spl,w); [M2,N2] = split_of(B,spl,w);
            T1a = M1\(M1-A); invM = M2\eye(n); T2a = N2*invM;
    end
    X = X0; it = 0;
    rv(1) = norm(A*X*B + C*abs(X)*D - E,'fro')/ne;
    while it < maxit
        if strcmp(fam,'L'), F=(E-C*abs(X)*D)*invB; c=M1\F;
            for t=1:tk, X = T*X + c; end
        elseif strcmp(fam,'R'), r=A\(E-C*abs(X)*D); c=r*invM;
            for t=1:tk, X = X*T + c; end
        elseif strcmp(fam,'LT'), u=(E-C*abs(X)*D)*invB; g=Tb*(M1\u)+Mb\u;
            for t=1:tk, X = G*X + g; end
        elseif strcmp(fam,'RT'), r=A\(E-C*abs(X)*D); c=r*(invM*Tbar+invMb);
            for t=1:tk, X = X*R + c; end
        else
            Fk = E-C*abs(X)*D; c1 = M1\(Fk*invB); c2=(A\Fk)*invM;
            for t=1:tk, Xh = T1a*X + c1; X = Xh*T2a + c2; end
        end
        it = it+1;
        rv(end+1) = norm(A*X*B + C*abs(X)*D - E,'fro')/ne; %#ok<SAGROW>
        if rv(end) < tol, ok = true; break; end
        if ~isfinite(rv(end)) || rv(end) > realmax/10, break; end
    end
catch ME
    warning('hist failed for %s: %s', m, ME.message);
end
end

function mkfig(hists, mnames, fname, ttl)
figure('Position',[100 100 900 560],'Color','w');
col = lines(numel(hists));
for i = 1:numel(hists)
    semilogy(0:numel(hists{i})-1, hists{i}, '-o', 'Color', col(i,:), ...
        'MarkerFaceColor', col(i,:), 'MarkerSize', 4, 'DisplayName', mnames{i}); hold on;
end
grid on; xlabel('Outer iteration $k$', 'Interpreter','latex');
ylabel('RES'); legend('Location','northeast','FontSize',9, 'NumColumns', 2);
title(['Convergence histories, ' ttl]);
print(gcf, fname, '-dpdf','-painters','-bestfit');
end

function T = iter_matrix(A, B, method, w)
n = size(A,1);
[fam, rem0] = strtok(method, '-'); spl = rem0(2:end);
switch fam
    case 'L', [M1, N1] = split_of(A, spl, w); T = M1\N1;
    case 'R', [M2, N2] = split_of(B, spl, w); T = N2*(M2\eye(n));
    case 'LT'
        [M1, N1] = split_of(A, spl, w); [Mb, Nb] = split_of_bar(A, spl, w);
        T = (Mb\Nb)*(M1\N1);
    case 'RT'
        [M2, N2] = split_of(B, spl, w); [Mb, Nb] = split_of_bar(B, spl, w);
        T = (N2*(M2\eye(n)))*(Nb*(Mb\eye(n)));
    otherwise
        error('use iter_eigs for TA methods');
end
end

function [lam, rho] = iter_eigs(A, B, method, w)
% eigenvalues of the composite iteration matrix (TA: pairwise products)
n = size(A,1);
[fam, rem0] = strtok(method, '-'); spl = rem0(2:end);
switch fam
    case 'TA'
        [M1, ~] = split_of(A, spl, w); [M2, N2] = split_of(B, spl, w);
        l1 = eig(M1\(M1-A)); l2 = eig(N2*(M2\eye(n)));
        lam = (l1(:)*l2(:).').'; lam = lam(:);
        rho = max(abs(lam));
    otherwise
        T = iter_matrix(A, B, method, w);
        lam = eig(T); rho = max(abs(lam));
end
end

function [M, N] = split_of(Amat, spl, w)
n = size(Amat,1);
switch spl
    case 'J', M = diag(diag(Amat)); N = M - Amat;
    case 'GS', M = tril(Amat); N = M - Amat;
    case 'SOR'
        Dm = diag(diag(Amat)); L = -tril(Amat,-1); U = -triu(Amat,1);
        M = (Dm-w*L)/w; N = M - Amat;
    case 'SSOR'
        d = diag(Amat); Dm = diag(d); L = -tril(Amat,-1); U = -triu(Amat,1);
        M = (Dm-w*L)*diag(1./d)*(Dm-w*U)/(w*(2-w)); N = M - Amat;
    case 'HSS'
        H = (Amat+Amat')/2; S = (Amat-Amat')/2;
        M = w*eye(n)+H; N = M - Amat;
end
end

function [Mb, Nb] = split_of_bar(Amat, spl, w)
switch spl
    case 'SOR'
        Dm = diag(diag(Amat)); L = -tril(Amat,-1); U = -triu(Amat,1);
        Mb = (Dm-w*U)/w; Nb = Mb - Amat;
    case 'HSS'
        H = (Amat+Amat')/2; S = (Amat-Amat')/2;
        Mb = w*eye(n)+S; Nb = Mb - Amat;
end
end
