function q = theory_quantities(A, B, C, D, method, w, tk)
%THEORY_QUANTITIES  Spectral quantities used by the new convergence theory.
%   q.sminA etc. : extremal singular values;  q.gamma = smaxC*smaxD/(sminA*sminB)
%   q.tau = norm(A\C,2)*norm(D/B,2);  q.theta = (1-tau)/(1+tau)
%   q.rho : spectral radius of the composite iteration matrix
%           (for TA methods of the Kronecker matrix H = kron(T2',T1))
%   q.Tn{t} : ||T^t||_2, t = 1..tk
%   q.S : minimal S with max_{S<=t<=S+50} ||T^t||_2 < theta
n = size(A,1);
svA = svd(A); svB = svd(B); svC = svd(C); svD = svd(D);
q.sminA = svA(end); q.sminB = svB(end); q.smaxC = svC(1); q.smaxD = svD(1);
q.prod = q.sminA*q.sminB;
q.gamma = q.smaxC*q.smaxD / q.prod;
q.tau = norm(A\C, 2)*norm(D/B, 2);
q.theta = (1-q.tau)/(1+q.tau);

if nargin < 5 || isempty(method), return; end
[fam, rem0] = strtok(method, '-');
spl = rem0(2:end);

switch fam
    case 'L'
        [M1, N1] = split_of(A, spl, w);   T = M1\N1;
    case 'R'
        [M2, N2] = split_of(B, spl, w);   T = N2*(M2\eye(n));
    case 'LT'
        [M1, N1] = split_of(A, spl, w);
        [Mb, Nb] = split_of_bar(A, spl, w);
        T = (Mb\Nb)*(M1\N1);
    case 'RT'
        [M2, N2] = split_of(B, spl, w);
        [Mb, Nb] = split_of_bar(B, spl, w);
        T = (N2*(M2\eye(n)))*(Nb*(Mb\eye(n)));
    case 'TA'
        [M1, ~]  = split_of(A, spl, w);  M1invN1 = M1 \ (M1 - A);
        [M2, N2] = split_of(B, spl, w);  N2M2inv = N2*(M2\eye(n));
        % H = kron(T2', T1); all needed quantities factorize
        q.rho = max(abs(eig(M1invN1))) * max(abs(eig(N2M2inv)));
        q.Tn = cell(tk,1);
        P1 = M1invN1; P2 = N2M2inv;
        for t = 1:tk
            q.Tn{t} = norm(P1,2)*norm(P2,2);
            if t < tk, P1 = P1*M1invN1; P2 = P2*N2M2inv; end
        end
        q.S = 0;
        for S = 1:60
            Q1 = eye(n); Q2 = eye(n); okS = true;
            for t = 1:(S+50)
                Q1 = M1invN1*Q1; Q2 = N2M2inv*Q2;
                if t >= S && norm(Q1,2)*norm(Q2,2) >= q.theta, okS = false; break; end
            end
            if okS, q.S = S; break; end
        end
        q.T1 = M1invN1; q.T2 = N2M2inv;
        return
    otherwise
        error('unknown family');
end

q.T = T;
q.rho = max(abs(eig(T)));
q.Tn = cell(tk,1);
P = T;
for t = 1:tk
    q.Tn{t} = norm(P,2);
    if t < tk, P = P*T; end
end
q.S = 0;
for S = 1:60
    Pw = eye(n); okS = true;
    for t = 1:(S+50)
        Pw = T*Pw;
        if t >= S && norm(Pw,2) >= q.theta, okS = false; break; end
    end
    if okS, q.S = S; break; end
end
q.S = q.S;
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
        M = (Dm - w*L)/w;    N = M - Amat;
    case 'SSOR'
        d = diag(Amat); Dm = diag(d); L = -tril(Amat,-1); U = -triu(Amat,1);
        M = (Dm - w*L) * diag(1./d) * (Dm - w*U) / (w*(2-w));
        N = M - Amat;
    case 'HSS'
        H = (Amat+Amat')/2;  S = (Amat-Amat')/2;
        M = w*eye(n) + H;    N = M - Amat;
    otherwise
        error('unknown splitting %s', spl);
end
end

function [Mb, Nb] = split_of_bar(Amat, spl, w)
n = size(Amat,1);
switch spl
    case 'SOR'
        Dm = diag(diag(Amat)); L = -tril(Amat,-1); U = -triu(Amat,1);
        Mb = (Dm - w*U)/w;    Nb = Mb - Amat;
    case 'HSS'
        H = (Amat+Amat')/2;  S = (Amat-Amat')/2;
        Mb = w*eye(n) + S;    Nb = Mb - Amat;
    otherwise
        error('no bar split for %s', spl);
end
end
