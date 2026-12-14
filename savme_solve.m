function out = savme_solve(A, B, C, D, E, X0, method, w, tk, tol, maxit)
%SAVME_SOLVE  Unified driver for all matrix splitting methods for the SAVME
%   AXB + C|X|D = E.
%   method examples: 'L-J','L-GS','L-SOR','L-SSOR','R-J','R-GS','R-SOR',
%   'R-SSOR','LT-SOR','LT-HSS','RT-SOR','RT-HSS','TA-J','TA-GS','TA-SOR',
%   'TA-SSOR','Picard-GS'.
%   out: struct with fields IT, CPU, RES, flag (1 = converged, 0 = fail),
%   Titer (the composite iteration matrix or [] for Picard-GS).
%   Inner linear systems are solved exactly (Remark: this satisfies the
%   hypotheses of the exact-solve theorems; the inexact theorem covers the
%   general case).

n = size(A,1);
maxres = realmax;
invB = B \ eye(n);
ne = norm(E,'fro');

% ---------- construct splitting factors and composite iteration matrix ----
[T1, T2, G, Rmat] = deal([]);
switch method
    case 'Picard-GS'
        % nothing precomputed here
    otherwise
        [fam, rem] = strtok(method, '-');
        spl = rem(2:end);
        if strcmp(fam,'L')
            [M1, N1] = split_of(A, spl, w);      T = M1 \ N1;
        elseif strcmp(fam,'R')
            [M2, N2] = split_of(B, spl, w);      invM = M2 \ eye(n); T = N2 * invM; T2 = T;
        elseif strcmp(fam,'LT')
            [M1, N1] = split_of(A, spl, w);
            [Mb, Nb] = split_of_bar(A, spl, w);
            Ta = M1 \ N1;  Tb = Mb \ Nb;  T1 = Ta; G = Tb * Ta; T = G;
        elseif strcmp(fam,'RT')
            [M2, N2] = split_of(B, spl, w);
            [Mb, Nb] = split_of_bar(B, spl, w);
            invM = M2 \ eye(n); invMb = Mb \ eye(n);
            T2 = N2 * invM;  Tbar = Nb * invMb;  Rmat = T2 * Tbar; T = Rmat;
        elseif strcmp(fam,'TA')
            [M1, N1] = split_of(A, spl, w);
            [M2, N2] = split_of(B, spl, w);
            T1 = M1 \ N1;  invM = M2 \ eye(n);  T2 = N2 * invM;  T = T1; %#ok<NASGU>
        end
end

% keep full factorization info needed for constants
% ---------- run the outer iteration ----------
X = X0;
it = 0;
flag = 0;
cpu0 = tic;
resv = resfun(X);
switch method
    case 'Picard-GS'
        P = kron(sparse(B'), sparse(A));
        Q = kron(sparse(D'), sparse(C));
        Mp = tril(P);  Np = Mp - P;
        AinvE = []; %#ok<NASGU>
        e = E(:);
        x = X(:);
        while it < maxit
            if resv < tol, flag = 1; break; end
            x = Mp \ (Np*x + e - Q*abs(x));
            X = reshape(x, n, n);
            resv = resfun(X);
            it = it + 1;
            if resv > maxres || ~isfinite(resv), break; end
        end
    case {'L-J','L-GS','L-SOR','L-SSOR'}
        while it < maxit
            if resv < tol, flag = 1; break; end
            F = (E - C*abs(X)*D) * invB;      % rhs of inner fixed point
            c = M1 \ F;                        % M1^{-1}(E-C|X|D)B^{-1}
            for t = 1:tk
                X = T*X + c;
            end
            resv = resfun(X);
            it = it + 1;
            if resv > maxres || ~isfinite(resv), break; end
        end
    case {'R-J','R-GS','R-SOR','R-SSOR'}
        while it < maxit
            if resv < tol, flag = 1; break; end
            r = A \ (E - C*abs(X)*D);
            c = r * invM;                      % A^{-1}(E-C|X|D)M2^{-1}
            for t = 1:tk
                X = X*T2 + c;
            end
            resv = resfun(X);
            it = it + 1;
            if resv > maxres || ~isfinite(resv), break; end
        end
    case {'LT-SOR','LT-HSS'}
        while it < maxit
            if resv < tol, flag = 1; break; end
            u = (E - C*abs(X)*D) * invB;
            g = Tb*(M1\u) + Mb\u;              % (I-G)A^{-1}(...) constant
            for t = 1:tk
                X = G*X + g;
            end
            resv = resfun(X);
            it = it + 1;
            if resv > maxres || ~isfinite(resv), break; end
        end
    case {'RT-SOR','RT-HSS'}
        while it < maxit
            if resv < tol, flag = 1; break; end
            r = A \ (E - C*abs(X)*D);
            c = r*(invM*Tbar + invMb);          % right two-step constant
            for t = 1:tk
                X = X*Rmat + c;
            end
            resv = resfun(X);
            it = it + 1;
            if resv > maxres || ~isfinite(resv), break; end
        end
    case {'TA-J','TA-GS','TA-SOR','TA-SSOR'}
        c2b = A \ eye(n);                       % A^{-1}
        while it < maxit
            if resv < tol, flag = 1; break; end
            Fk = E - C*abs(X)*D;
            c1 = M1 \ (Fk * invB);
            c2 = (A \ Fk) * invM;
            for t = 1:tk
                Xh = T1*X + c1;                 % left step
                X  = Xh*T2 + c2;                % right step
            end
            resv = resfun(X);
            it = it + 1;
            if resv > maxres || ~isfinite(resv), break; end
        end
end
out.IT = it; out.CPU = toc(cpu0); out.RES = resv; out.flag = flag;
if exist('T','var'), out.Titer = T; else, out.Titer = []; end

    function r = resfun(Y)
        r = norm(A*Y*B + C*abs(Y)*D - E, 'fro')/ne;
    end
end

function [M, N] = split_of(Amat, spl, w)
n = size(Amat,1);
switch spl
    case 'J'
        M = diag(diag(Amat)); N = M - Amat;
    case 'GS'
        M = tril(Amat);      N = M - Amat;
    case 'SOR'
        Dm = diag(diag(Amat)); L = -tril(Amat,-1); U = -triu(Amat,1);
        M = (Dm - w*L)/w;    N = M - Amat;   % = ((1-w)D+wU)/w
    case 'SSOR'
        d = diag(Amat); Dm = diag(d); L = -tril(Amat,-1); U = -triu(Amat,1);
        M = (Dm - w*L) * diag(1./d) * (Dm - w*U) / (w*(2-w));
        N = M - Amat;
    case 'HSS'
        H = (Amat+Amat')/2;  S = (Amat-Amat')/2;
        M = w*eye(n) + H;    N = M - Amat;    % = w*I - S
    otherwise
        error('unknown splitting %s', spl);
end
end

function [Mb, Nb] = split_of_bar(Amat, spl, w)
% second (reversed) splitting of a two-step scheme
n = size(Amat,1);
switch spl
    case 'SOR'
        Dm = diag(diag(Amat)); L = -tril(Amat,-1); U = -triu(Amat,1);
        Mb = (Dm - w*U)/w;    Nb = Mb - Amat; % = ((1-w)D+wL)/w
    case 'HSS'
        H = (Amat+Amat')/2;  S = (Amat-Amat')/2;
        Mb = w*eye(n) + S;    Nb = Mb - Amat;  % = w*I - H
    otherwise
        error('no bar split for %s', spl);
end
end
