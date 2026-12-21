clear all %#ok
close all
clc

%% flow map parameters
T_s = 0.01;
gravity = 9.81;
lambda = 0.7;
A_f = [1, T_s; 0, 1];
B_f = [0; 0];
C_f = [-T_s^2*gravity; -T_s*gravity];

% target energy
hstar = 2;
Wstar = gravity*hstar;

%% jump map parameters
A_g = [1, -T_s; 0, -lambda];
B_g = [0; 1];
C_g = [0; 0];

%% jump and flow set  parameters
h = [-1, 0];
sigma = 0;

%% feasibility set
x_1max = 10;
x_1min = -10;
x_2max = 10;
x_2min = -10;
u_max =  10;
u_min = -10;
xmax=[x_1max; x_2max];
xmin=[x_1min; x_2min];

%% finding max and min of flow map
M11=x_1max;
M12=x_2max;
m11=x_1min;
m12=x_2min;
m1=[m11; m12];
M1=[M11; M12];

%% finding max and min of jump map
M2=u_max;
m2=u_min;

%% max and min on h(x)
cc8 = [h(1);h(2)]>=0;
M3  = h(1)*(cc8(1)*x_1max+(1-cc8(1))*x_1min)+h(2)*(cc8(2)*x_2max+(1-cc8(2))*x_2min);
cc9 = [h(1);h(2)]<=0;
m3  = h(1)*(cc9(1)*x_1max+(1-cc9(1))*x_1min)+h(2)*(cc9(2)*x_2max+(1-cc9(2))*x_2min);

%% calculating AA for x(\ell)=AA*[z(\ell-1),u_f(\ell-1),u(\ell-1)]
Adyn = AA(A_f,A_g,B_f,B_g,C_f,C_g);

%% cost function parameters
Q_c = 2e-1*eye(2);
Q_d = 2e-1*eye(2);
P   = 1e-1*eye(2);
R_c = 1e-2;
R_d = 1e-2;

%% initial value
x1_init = 2; % initial height
x2_init = 0; % initial velocity
T_f = 349; % simulation time 349
T_p = 1; % control horizon

% solver configuration
options = struct();
options.verbose = 0;

%% extended formulation
N = 4;
noptx = 7*N;
ivar = 4:7:noptx;
idxx = sort([6:7:noptx, 7:7:noptx]);
idxa = setdiff(1:noptx,idxx);
[A, b] = extended_make_A_b(N,M1,M2,m1,m2,M3,m3,h,sigma);
[Aeq, beq] = extended_make_Aeq_beq(N,Adyn,A_g,C_g);
lb = -inf(noptx,1);
ub = inf(noptx,1);
lb(idxx) = repmat(xmin,N,1);
ub(idxx) = repmat(xmax,N,1);
% allocation
history_x1 = nan(1,T_f+1);
history_x2 = nan(1,T_f+1);
history_rho = nan(1,T_f);
history_u = nan(1,T_f);
% initialization
history_x1(1) = x1_init;
history_x2(1) = x2_init;
x0 = zeros(noptx,1);
% parameters
cost_p = struct();
cost_p.Ts = T_s;
cost_p.gamma = gravity;
cost_p.Wstar = Wstar;
cost_p.lambda = lambda;
cost_p.qC = 1;
cost_p.qD = 0;
cost_p.rD = 0;
cost_p.pT = 0;
cost_opts = optimoptions("fminunc","FiniteDifferenceType","central");

for i = 1:T_f
    % current state
    x = [history_x1(i); history_x2(i)];

    %============================================================%
    % extended decision vector: explicit state x
    % optvec = [z1,rho1,u1,x2, z2,rho2,u2,x3, ..., zN,rhoN,uN,xN+1]
    %============================================================%
    obj = @(y) energytracking_cost_extended(y, x, N, cost_p);
    % % check derivatives
    % assert( checkGradients(obj, x0, cost_opts) );
    b = extended_update_b(b,M1,M2,m1,m2,M3,h,sigma,x);
    beq = extended_update_beq(beq,A_g,C_g,x);
    % solver call
    %... misolver: MISO-based solver with wrapper for nonlinear cost
    optsol = misolver(obj, A, b, Aeq, beq, ...
        ivar, lb, ub, x0, options);

    history_rho(i) = optsol(4);
    history_u(i) = optsol(5);
    history_x1(i+1) = optsol(6);
    history_x2(i+1) = optsol(7);
    x0 = optsol;
end

%% plotting
figure("Name","extended")
plotting(T_p,T_f,history_rho,history_x1,history_x2,history_u)
drawnow

t=0:(T_p*T_f);
figure
energytracking_plot_totalenergy(t, history_x1, history_x2, gravity)
hold on;
yline(Wstar, '--r', 'Target energy');
legend('W(x(t))', 'Target energy');
