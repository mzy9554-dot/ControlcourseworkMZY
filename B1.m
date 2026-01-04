%% B1 (Paper convention): Full-information regulator design
clear; clc;
g = 9.81;
A = [ 0  1   0   0;
      0 -1   0   0;
      0  0   0   1;
      0  1   g   0 ];

B  = [0; 1; 0; -1];
P1 = [0; 1; 0; -1];    
n = 4; m = 1;
% 2) Given in B1

alpha = 1;
omega = 0.1;            
S = [ 0   0     0;
      0   0   omega;
      0 -omega  0 ];
q = 3;
Ce = [1 0 0 0];           
Q  = [0 -alpha 0];       
Pd = [P1 zeros(n,2)];   

% 3) Solve FBI equations for Pi (n×q) and Gamma (m×q)

M1 = kron(S.', eye(n)) - kron(eye(q), A);  
M2 = -kron(eye(q), B);                    
b1 = Pd(:);

M3 = kron(eye(q), Ce);                      
M4 = zeros(q, m*q);                        
b2 = -Q(:);

M   = [M1 M2;
       M3 M4];
rhs = [b1; b2];

sol   = M \ rhs;

Pi    = reshape(sol(1:n*q), n, q);
Gamma = reshape(sol(n*q+1:end), m, q);      % 1x3
res1 = Pi*S - (A*Pi + B*Gamma + Pd);
res2 = Ce*Pi + Q;
fprintf("=== FBI check ===\n");
fprintf("max|PiS-(APi+BGamma+Pd)| = %.2e\n", max(abs(res1(:))));
fprintf("max|CePi+Q|             = %.2e\n\n", max(abs(res2(:))));

% 4) Choose stabilising K (paper convention: A + B K stable)
Qx = diag([200, 20, 2000, 200]);   
R  = 1;
K_lqr = lqr(A, B, Qx, R);   
K     = -K_lqr;             
Acl = A + B*K;
fprintf("=== Stability check ===\n");
disp("eig(A + B*K) = "); disp(eig(Acl).');

% 5) Full-information regulator (paper form)
L = (Gamma - K*Pi);    

fprintf("\n=== Gains (paper form) ===\n");
disp("Pi = ");    disp(Pi);
disp("Gamma = "); disp(Gamma);
disp("K_lqr (MATLAB, u=-K_lqr*x) = "); disp(K_lqr);
disp("K (paper, u=K*x+...)      = "); disp(K);
disp("L = Gamma - K*Pi          = "); disp(L);




