clear all %#ok
close all
clc

data_folder = fullfile(pwd, "paper-data");
if ~isfolder(data_folder)
    mkdir(data_folder);
end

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
M3 = sum(max(h(:).*xmin, h(:).*xmax));
m3 = sum(min(h(:).*xmin, h(:).*xmax));

%% calculating AA for x(\ell)=AA*[z(\ell-1),u_f(\ell-1),u(\ell-1)]
Adyn = AA(A_f,A_g,B_f,B_g,C_f,C_g);

%% initial value
x1_init = 2; % initial height
x2_init = 0; % initial velocity
T_f = 499; % simulation time
T_p = 1; % control horizon

% solver configuration
options = struct();
options.verbose = 0;

%% extended formulation
N = 4;
noptx = 7*N;
ivar = 4:7:noptx;
idxx = sort([6:7:noptx, 7:7:noptx]);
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
% cost_opts = optimoptions("fminunc","FiniteDifferenceType","central");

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
    [optsol, fsol, ~, out] = misolver(obj, A, b, Aeq, beq, ...
        ivar, lb, ub, x0, options);
    res.i(i) = i;
    res.f(i) = fsol;
    res.runtime(i) = out.runtime;
    res.optimality(i) = out.dL;
    res.iterations(i) = out.iterations;
    res.milp_subproblems(i) = out.milp_subproblems;
    res.nlp_subproblems(i) = out.nlp_subproblems;

    history_rho(i) = optsol(4);
    history_u(i) = optsol(5);
    history_x1(i+1) = optsol(6);
    history_x2(i+1) = optsol(7);
    x0 = optsol;
end

history_t = 0:(T_p*T_f);
history_W = gravity * history_x1 + 0.5 * history_x2.^2;

%% plotting
figure("Name","extended")
plotting(T_p,T_f,history_rho,history_x1,history_x2,history_u)
drawnow

% energy tracking and solver performance
figure
subplot(3,1,1)
plot(res.i, history_W(2:end),'.-')
hold on, grid on
yline(Wstar, '--r', 'target')
ylabel('total energy W(x)')

subplot(3,1,2)
hold on, grid on
plot(res.i, res.f,'.-')
set(gca,"YScale","log")
ylabel("objective")

subplot(3,1,3)
hold on, grid on
plot(res.i, res.runtime,'.-')
set(gca,"YScale","log")
ylabel("runtime [s]")
xlabel("time step")
drawnow

%% storing results
k = (0:T_f)';
time_s = k*T_s;
j = [1; 1 + cumsum(history_rho(:) < 0.5)];
x1 = history_x1(:);
x2 = history_x2(:);
W = gravity * x1 + 0.5 * x2.^2;
Wstar_plot = 0.*W;
Wstar_plot(:) = Wstar;

states = table( ...
    k,time_s,j,x1,x2,W,Wstar_plot, ...
    'VariableNames', ...
    {'k','time_s','j','x1','x2','W','Wstar'});
writetable(states, ...
    fullfile(data_folder,"energytracking_states-energy.csv"));

% control signals
rho_plot = [history_rho(:); history_rho(end)];
u_plot = [history_u(:); history_u(end)];

inputs = table( ...
    k,time_s,rho_plot,u_plot, ...
    'VariableNames', ...
    {'k','time_s','rho','u'});
writetable(inputs, ...
    fullfile(data_folder,"energytracking_inputs.csv"));

% solver performance
performance = table( ...
    k(2:end), ...
    time_s(2:end), ...
    res.f(:), ...
    res.runtime(:), ...
    res.optimality(:), ...
    res.iterations(:), ...
    res.milp_subproblems(:), ...
    res.nlp_subproblems(:), ...
    'VariableNames', ...
    {'k','time_s','objective','runtime_s', ...
    'optimality','iterations', ...
    'milp_subproblems','nlp_subproblems'});
writetable(performance, ...
    fullfile(data_folder,"energytracking_solver-performance.csv"));