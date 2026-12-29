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
u_max =  0.01;
u_min = -0.01;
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

%% calculating A for F1*X<b
A = F1(Adyn,A_g,h,M1,M2,M3,m1,m2,m3,sigma);

%% cost function parameters
Q_c = 2e-1*eye(2);
Q_d = 2e-1*eye(2);
P   = 1e-1*eye(2);
R_c = 1e-2;
R_d = 1e-2;

%% initial value
x1_init = 2; % initial height
x2_init = 0; % initial velocity
T_f = 299; % simulation time
T_p = 1; % control horizon

% solver configuration
options = struct();
options.verbose = 0;

N = 4;
% allocation
history_x1 = nan(1,T_f+1);
history_x2 = nan(1,T_f+1);
history_rho = nan(1,T_f);
history_u = nan(1,T_f);

%% original formulation (single shooting)
% initialization
history_x1(1) = x1_init;
history_x2(1) = x2_init;
x0 = zeros(5*N,1);
% binary variables
ivar = 4:5:(5*N);

for i = 1:T_f
    % current state
    x = [history_x1(i); history_x2(i)];

    %============================================================%
    % original decision vector: implicit state x
    % optvec = [z1,rho1,u1, z2,rho2,u2, ..., zN,rhoN,uN]
    %============================================================%
    [S1,S2] = costfunction(Adyn,Q_c,A_g,Q_d,R_d,R_c,P,x);
    bb = b(A_g,x,m2,M1,M2,h,sigma,M3,xmax,xmin,m1);
    % solver call
    %... miqp: implicit formulation
    [optsol, fsol, ~, out] = miqp(S1,S2,A,bb,[],[],ivar,[],[],x0,options);
    res1.i(i) = i;
    res1.f(i) = fsol;
    res1.runtime(i) = out.runtime;

    x_11 = Adyn*optsol(1:5) + A_g*x + C_g;
    history_x1(i+1) = x_11(1);
    history_x2(i+1) = x_11(2);
    history_rho(i) = optsol(4);
    history_u(i) = optsol(5);
    x0 = optsol;
end

write_trajectory_csv(data_folder, "miqp-original", ...
    T_s, history_rho, history_x1, history_x2, history_u);

% plotting
figure("Name","original")
plotting(T_p,T_f,history_rho,history_x1,history_x2,history_u)
drawnow

%% original formulation, nonlinear solver
% initialization
x0 = zeros(5*N,1);

for i = 1:T_f
    % current state
    x = [history_x1(i); history_x2(i)];

    %============================================================%
    % original decision vector: implicit state x
    % optvec = [z1,rho1,u1, z2,rho2,u2, ..., zN,rhoN,uN]
    %============================================================%
    [S1,S2] = costfunction(Adyn,Q_c,A_g,Q_d,R_d,R_c,P,x);
    bb = b(A_g,x,m2,M1,M2,h,sigma,M3,xmax,xmin,m1);
    obj = make_quad_cost(S1, S2);
    % solver call
    %... misolver: extended formulation, mixed-integer nonlinear solver
    [optsol, fsol, ~, out] = misolver(obj, A, bb, [], [], ivar, [], [], x0, options);
    res2.i(i) = i;
    res2.f(i) = fsol;
    res2.runtime(i) = out.runtime;
    res2.optimality(i) = out.dL;
    res2.iterations(i) = out.iterations;
    res2.milp_subproblems(i) = out.milp_subproblems;
    res2.nlp_subproblems(i) = out.nlp_subproblems;

    x_11 = Adyn*optsol(1:5) + A_g*x + C_g;
    history_x1(i+1) = x_11(1);
    history_x2(i+1) = x_11(2);
    history_rho(i) = optsol(4);
    history_u(i) = optsol(5);
    x0 = optsol;
end

write_trajectory_csv(data_folder, "miso-original", ...
    T_s, history_rho, history_x1, history_x2, history_u);

% plotting
figure("Name","original-nl")
plotting(T_p,T_f,history_rho,history_x1,history_x2,history_u)
drawnow

%% extended formulation, quadratic solver
EXT_noptx = 7*N;
EXT_ivar = 4:7:EXT_noptx;
EXT_idxx = sort([6:7:EXT_noptx, 7:7:EXT_noptx]);
EXT_idxa = setdiff(1:EXT_noptx,EXT_idxx);
[EXT_A, EXT_b] = extended_make_A_b(N,M1,M2,m1,m2,M3,m3,h,sigma);
[EXT_Aeq, EXT_beq] = extended_make_Aeq_beq(N,Adyn,A_g,C_g);
[EXT_S1, EXT_S2] = extended_make_cost(Q_c,R_c,Q_d,R_d,P,EXT_noptx,EXT_idxa,Adyn,A_g);
EXT_lb = -inf(EXT_noptx,1);
EXT_ub = inf(EXT_noptx,1);
EXT_lb(EXT_idxx(1:end-2)) = repmat(xmin,N-1,1);
EXT_ub(EXT_idxx(1:end-2)) = repmat(xmax,N-1,1);
% initialization
EXT_x0 = extended_initialize_guess(N, [x1_init; x2_init], Adyn, A_g, C_g);

for i = 1:T_f
    % current state
    EXT_x = [history_x1(i); history_x2(i)];

    %============================================================%
    % extended decision vector: explicit state x
    % EXT_optvec = [z1,rho1,u1,x2, z2,rho2,u2,x3, ..., zN,rhoN,uN,xN+1]
    %============================================================%
    EXT_S2 = extended_update_cost(EXT_S2,Q_c,R_c,Q_d,R_d,P,EXT_x,EXT_idxa,Adyn,A_g);
    EXT_b = extended_update_b(EXT_b,M1,M2,m1,m2,M3,h,sigma,EXT_x);
    EXT_beq = extended_update_beq(EXT_beq,A_g,C_g,EXT_x);
    % solver call
    %... miqp: same solver, extended formulation
    [EXT_optsol, fsol, ~, out] = miqp(EXT_S1,EXT_S2,EXT_A,EXT_b,EXT_Aeq,EXT_beq,...
       EXT_ivar,EXT_lb,EXT_ub,EXT_x0,options);
    res3.i(i) = i;
    res3.f(i) = fsol;
    res3.runtime(i) = out.runtime;

    history_x1(i+1) = EXT_optsol(6);
    history_x2(i+1) = EXT_optsol(7);
    history_rho(i) = EXT_optsol(4);
    history_u(i) = EXT_optsol(5);
    EXT_x0 = EXT_optsol;
end

write_trajectory_csv(data_folder, "miqp-extended", ...
    T_s, history_rho, history_x1, history_x2, history_u);

% plotting
figure("Name","extended-quad")
plotting(T_p,T_f,history_rho,history_x1,history_x2,history_u)
drawnow

%% extended formulation, nonlinear solver
% initialization
EXT_x0 = extended_initialize_guess(N, [x1_init; x2_init], Adyn, A_g, C_g);

for i = 1:T_f
    % current state
    EXT_x = [history_x1(i); history_x2(i)];

    %============================================================%
    % extended decision vector: explicit state x
    % EXT_optvec = [z1,rho1,u1,x2, z2,rho2,u2,x3, ..., zN,rhoN,uN,xN+1]
    %============================================================%
    EXT_S2 = extended_update_cost(EXT_S2,Q_c,R_c,Q_d,R_d,P,EXT_x,EXT_idxa,Adyn,A_g);
    EXT_obj = make_quad_cost(EXT_S1, EXT_S2);
    EXT_b = extended_update_b(EXT_b,M1,M2,m1,m2,M3,h,sigma,EXT_x);
    EXT_beq = extended_update_beq(EXT_beq,A_g,C_g,EXT_x);
    % solver call
    %... misolver: extended formulation, mixed-integer nonlinear solver
    [EXT_optsol, fsol, ~, out] = misolver(EXT_obj, EXT_A, EXT_b, EXT_Aeq, EXT_beq, ...
        EXT_ivar, EXT_lb, EXT_ub, EXT_x0, options);
    res4.i(i) = i;
    res4.f(i) = fsol;
    res4.runtime(i) = out.runtime;
    res4.optimality(i) = out.dL;
    res4.iterations(i) = out.iterations;
    res4.milp_subproblems(i) = out.milp_subproblems;
    res4.nlp_subproblems(i) = out.nlp_subproblems;

    history_rho(i) = EXT_optsol(4);
    history_u(i) = EXT_optsol(5);
    history_x1(i+1) = EXT_optsol(6);
    history_x2(i+1) = EXT_optsol(7);
    EXT_x0 = EXT_optsol;
end

write_trajectory_csv(data_folder, "miso-extended", ...
    T_s, history_rho, history_x1, history_x2, history_u);

% plotting
figure("Name","extended-nl")
plotting(T_p,T_f,history_rho,history_x1,history_x2,history_u)
drawnow

%% compare solver performance
write_solver_performance_csv(data_folder, T_s, res1, res2, res3, res4);
write_ratio_cdf_csv(data_folder, res1, res2, res3, res4);

figure("Name","solver-performance")
subplot(2,1,1)
hold on, grid on
plot(res1.i, res1.f,'.-',"DisplayName","miqp")
plot(res2.i, res2.f,'x-',"DisplayName","miso")
plot(res3.i, res3.f,'o-',"DisplayName","miqp-ext")
plot(res4.i, res4.f,'.-',"DisplayName","miso-ext")
ylabel("objective")
set(gca,"YScale","log")
legend show
subplot(2,1,2)
hold on, grid on
plot(res1.i, res1.runtime,'.-',"DisplayName","miqp")
plot(res2.i, res2.runtime,'x-',"DisplayName","miso")
plot(res3.i, res3.runtime,'o-',"DisplayName","miqp-ext")
plot(res4.i, res4.runtime,'.-',"DisplayName","miso-ext")
set(gca,"YScale","log")
ylabel("runtime [s]")
xlabel("time step")
legend show
drawnow

% statistics
fprintf("wall-clock runtime [s]:\n")
fprintf("MIQP original median / 95%%: %g \t/ %g\n", median(res1.runtime), prctile(res1.runtime,95));
fprintf("MISO original median / 95%%: %g \t/ %g\n", median(res2.runtime), prctile(res2.runtime,95));
fprintf("MIQP extended median / 95%%: %g \t/ %g\n", median(res3.runtime), prctile(res3.runtime,95));
fprintf("MISO extended median / 95%%: %g \t/ %g\n", median(res4.runtime), prctile(res4.runtime,95));

r21 = res2.runtime ./ res1.runtime;
r43 = res4.runtime ./ res3.runtime;
r31 = res3.runtime ./ res1.runtime;
r42 = res4.runtime ./ res2.runtime;
fprintf("median slowdown miso/miqp     with original: %f\n", median(r21))
fprintf("                              with extended: %f\n", median(r43))
fprintf("median slowdown extended/original with miqp: %f\n", median(r31))
fprintf("                                  with miso: %f\n", median(r42))

figure("Name","runtime-ratio")
hold on, box on, grid on
cdfplot(r21)
cdfplot(r43)
cdfplot(r31)
cdfplot(r42)
set(gca,"XScale","log")
legend("miso-orig/miqp-orig","miso-exte/miqp-exte",...
    "miqp-exte/miqp-orig","miso-exte/miso-orig")
drawnow

%% helpers
function write_solver_performance_csv(outDir, T_s, res1, res2, res3, res4)

step = res1.i(:);
time_s = step * T_s;

performance = table( ...
    step, time_s, ...
    res1.f(:), res2.f(:), res3.f(:), res4.f(:), ...
    res1.runtime(:), res2.runtime(:), ...
    res3.runtime(:), res4.runtime(:), ...
    'VariableNames', { ...
    'step', ...
    'time_s', ...
    'obj_miqp_orig', ...
    'obj_miso_orig', ...
    'obj_miqp_ext', ...
    'obj_miso_ext', ...
    'rt_miqp_orig', ...
    'rt_miso_orig', ...
    'rt_miqp_ext', ...
    'rt_miso_ext'});

writetable(performance, ...
    fullfile(outDir, "solver-performance.csv"));

end

function write_ratio_cdf_csv(outDir, res1, res2, res3, res4)

r21 = res2.runtime(:) ./ res1.runtime(:);
r43 = res4.runtime(:) ./ res3.runtime(:);
r31 = res3.runtime(:) ./ res1.runtime(:);
r42 = res4.runtime(:) ./ res2.runtime(:);

% Sort the observations
r21 = sort(r21);
r43 = sort(r43);
r31 = sort(r31);
r42 = sort(r42);

n = numel(r21);

assert(all([numel(r43), numel(r31), numel(r42)] == n), ...
    "Runtime ratio sample sizes do not match.");

assert(all(isfinite([r21; r43; r31; r42])) && ...
    all([r21; r43; r31; r42] > 0), ...
    "CDF data must be finite and positive for a log axis.");

% Empirical CDF, including the initial zero-probability point.
F = (0:n)' / n;

cdfData = table( ...
    F, ...
    [r21(1); r21], ...
    [r43(1); r43], ...
    [r31(1); r31], ...
    [r42(1); r42], ...
    'VariableNames', { ...
    'F', ...
    'miso_over_miqp_orig', ...
    'miso_over_miqp_ext', ...
    'miqp_ext_over_miqp_orig', ...
    'miso_ext_over_miso_orig'});

writetable(cdfData, ...
    fullfile(outDir, "runtime-ratios-cdf.csv"));

end