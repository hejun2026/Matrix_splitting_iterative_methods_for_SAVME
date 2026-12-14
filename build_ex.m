function [A,B] = build_ex(n, q)
%BUILD_EX  Test matrices of Example 1.
M_A = tridiagm(-1, 7, -1, n); N_A = tridiagm(1.5, 0, -1.5, n);
M_B = tridiagm(-1, 3, -1, n); N_B = tridiagm(3, 0, -3, n);
A = M_A + 2*q*N_A + 100/(n+1)^2 * eye(n);
B = M_B + 2*q*N_B + 100/(n+1)^2 * eye(n);
end

function T = tridiagm(a,b,c,n)
T = diag(b*ones(n,1)) + diag(a*ones(n-1,1),1) + diag(c*ones(n-1,1),-1);
end
