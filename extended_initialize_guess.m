function x0 = extended_initialize_guess(N, x_init, Adyn, A_g, C_g)
% Initialize the extended optimization vector.
%
% Decision vector:
% [z1,rho1,u1,x2, z2,rho2,u2,x3, ..., zN,rhoN,uN,xN+1]
%
% Initialization:
%   z_k   = 0
%   rho_k = 0
%   u_k   = 0
%
% Explicit states are propagated using the equality constraints.
x0 = zeros(7*N,1);
x_current = x_init;
for k = 1:N
    idx = 7*(k-1);
    % Initialize first five variables of stage k
    x0(idx+(1:5)) = 0;
    % Propagate state according to the equality constraints
    x_next = Adyn*x0(idx+(1:5)) + A_g*x_current + C_g;
    % Store explicit next state
    x0(idx+(6:7)) = x_next;
    % Update current state
    x_current = x_next;
end
end
