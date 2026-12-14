function [X, IT, RESv] = savme_inexact(A,B,C,D,E,X0,method,w,tk,tol,maxit,eta)
%SAVME_INEXACT  Exact outer iteration with deliberately perturbed inner solves.
%   Each inner solve is corrupted by a random matrix of Frobenius norm eta,
%   modelled as xi_t in Theorem 2.3 (inexact variant).
n = size(A,1);
invB = B\eye(n);
[M1, N1] = split_of(tril(A), 'GS', []); %#ok<NASGU>
% build GS splitting of A explicitly
M1 = tril(A); N1 = M1 - A;
T1 = M1\N1;
X = X0; IT = 0; RESv = inf;
while IT < maxit
    RESv = norm(A*X*B + C*abs(X)*D - E,'fro')/norm(E,'fro');
    if RESv < tol, break; end
    F = (E - C*abs(X)*D)*invB;
    c = M1\F;
    for t = 1:tk
        Xi = randn(n);
        Xi = eta*Xi/norm(Xi,'fro');
        X = T1*X + c + Xi;
    end
    IT = IT + 1;
end
end

function [M, N] = split_of(Amat, spl, w) %#ok<DEFNU>
M = Amat; N = [];
end
