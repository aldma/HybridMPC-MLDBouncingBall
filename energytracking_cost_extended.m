function [J, gradJ] = energytracking_cost_extended(y, xnow, N, p)
% Energy-tracking objective for extended hybrid MPC
% Control u is applied ONLY during jumps.
%
% Decision vector:
% y_i = [z1; z2; w; rho; u; x1_next; x2_next]
% rho = 1: flow
% rho = 0: jump
% Auxiliary constraints:
% z = rho*x
% w = rho*u
% Flow cost:
% LC(x) = qC*(W(x)-Wstar)^2
% Jump cost:
% LD(x,u) = qD*(W(xplus)-Wstar)^2 + rD*u^2
% Terminal cost:
% V(x) = pT*(W(x)-Wstar)^2
%
% Parameters
gamma  = p.gamma;
Wstar  = p.Wstar;
lambda = p.lambda;
Ts     = p.Ts;
qC = p.qC;
qD = p.qD;
rD = p.rD;
pT = p.pT;
% check columns
y = y(:);
xnow = xnow(:);
% initialize
J = 0;
gradJ = zeros(size(y));

% Stage costs
for i = 1:N
    idx = 7*(i-1);
    % Lifted state
    z = y(idx+(1:2));
    % Jump control
    u = y(idx+5);
    % Actual state before transition
    if i == 1
        xi = xnow;
    else
        idx_prev = 7*(i-2);
        state_idx = idx_prev+(6:7);
        xi = y(state_idx);
    end
    % Flow cost evaluated at lifted state z
    Wz = gamma*z(1) + 0.5*z(2)^2;
    ez = Wz-Wstar;
    LCz = qC*ez^2;
    gradLCz = 2*qC*ez*[gamma; z(2)];
    % Jump cost evaluated at actual state xi and control u
    xplus = [xi(1)-Ts*xi(2); -lambda*xi(2)+u];
    Wplus = gamma*xplus(1) + 0.5*xplus(2)^2;
    eplus = Wplus-Wstar;
    LD = qD*eplus^2 + rD*u^2;
    % Derivative of post-jump energy
    dWplus_dxi = [gamma; -gamma*Ts-lambda*xplus(2)];
    dWplus_du = xplus(2);
    % Jump cost derivatives
    gradLD_xi = 2*qD*eplus*dWplus_dxi;
    gradLD_u = 2*qD*eplus*dWplus_du + 2*rD*u;
    % Lifted objective
    % Exact binary identity:
    %    rho*LC(x) + (1-rho)*LD(x,u) = LD(x,u) + LC(z) - LD(z,u)
    % when z=rho*x and u is selected only at jumps.
    % The jump-control term must be lifted consistently.
    % Here we use w=rho*u, so jump control is u-w.
    ujump = u - y(idx+3);
    xplus_z = [z(1)-Ts*z(2); -lambda*z(2)+ujump];
    Wplus_z = gamma*xplus_z(1) + 0.5*xplus_z(2)^2;
    eplus_z = Wplus_z-Wstar;
    LDz = qD*eplus_z^2 + rD*ujump^2;
    % Derivatives with respect to z
    dWplus_z_dz = [gamma; -gamma*Ts-lambda*xplus_z(2)];
    gradLDz_z = 2*qD*eplus_z*dWplus_z_dz;
    % Derivative with respect to jump control ujump
    gradLDz_u = 2*qD*eplus_z*xplus_z(2) + 2*rD*ujump;
    % Stage cost
    stageCost = LD + LCz - LDz;
    J = J + stageCost;
    % Gradient with respect to z
    gradJ(idx+(1:2)) = gradJ(idx+(1:2)) + gradLCz - gradLDz_z;
    % Gradient with respect to w
    gradJ(idx+3) = gradJ(idx+3) + gradLDz_u;
    % Gradient with respect to rho = 0
    % Gradient with respect to u
    gradJ(idx+5) = gradJ(idx+5) + gradLD_u - gradLDz_u;
    % Gradient with respect to actual state xi
    if i > 1
        gradJ(state_idx) = gradJ(state_idx) + gradLD_xi;
    end
end
% Terminal cost
idx_terminal = 7*(N-1);
terminal_idx = idx_terminal+(6:7);
xterminal = y(terminal_idx);
Wt = gamma*xterminal(1) + 0.5*xterminal(2)^2;
Et = Wt-Wstar;
V = pT*Et^2;
J = J+V;
gradV = 2*pT*Et*[gamma; xterminal(2)];
gradJ(terminal_idx) = gradJ(terminal_idx)+gradV;
end