clear all %#ok
close all
clc

%% flow map parameters
T_s = 0.01;
g = 9.8;
lambda = 0.7;
A_f = [1, T_s; 0, 1];
B_f = [0; 0];
C_f = [-T_s^2*g; -T_s*g];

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
u_max = 0.01;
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
cc8 = [h(1);h(2)]>=0;
M3  = h(1)*(cc8(1)*x_1max+(1-cc8(1))*x_1min)+h(2)*(cc8(2)*x_2max+(1-cc8(2))*x_2min);
cc9 = [h(1);h(2)]<=0;
m3  = h(1)*(cc9(1)*x_1max+(1-cc9(1))*x_1min)+h(2)*(cc9(2)*x_2max+(1-cc9(2))*x_2min);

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
N = 4;
x0 = zeros(5*N,1);
x1 = 2;
x2 = 0;
T_f = 349; % simulation time
T_p = 1; % control horizon
% allocation
x_1 = nan(1,T_f+1);
x_2 = nan(1,T_f+1);
u_f = nan(1,T_f);
u_ = nan(1,T_f);

x_1(1) = x1;
x_2(1) = x2;

% lower and upper bounds
lb = -inf(5*N,1);
ub = inf(5*N,1);
lb(5:5:end) = u_min;
ub(5:5:end) = u_max;

% binary variables
ivar = 4:5:(5*N);

% solver configuration
options = struct();
options.verbose = 0;

for i = 1:T_f
    % current state
    x = [x1; x2];

    [S1,S2] = costfunction(Adyn,Q_c,A_g,Q_d,R_d,R_c,P,x);
    bb = b(A_g,x,m2,M1,M2,h,sigma,M3,xmax,xmin,m1);
    % solver call
    optsol = miqp(S1,S2,A,bb,[],[],ivar,[],[],x0,options); % could pass also bounds lb, ub

    x_11 = Adyn*optsol(1:5)+A_g*x+C_g;
    x_1(i+1) = x_11(1);
    x_2(i+1) = x_11(2);
    u_f(i) = optsol(4);
    u_(i) = optsol(5);
    x0 = optsol;
    x1 = x_11(1);
    x2 = x_11(2);
end

%% plotting
figure
plotting(T_p,T_f,u_f,x_1,x_2,u_)