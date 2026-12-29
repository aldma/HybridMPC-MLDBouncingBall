function write_trajectory_csv(outDir, tag, Ts, rho, x1, x2, u)

rho = rho(:);
u   = u(:);
x1  = x1(:);
x2  = x2(:);

n = numel(rho);

assert(numel(u) == n, ...
    "Input dimensions do not match.");

assert(numel(x1) == n+1 && numel(x2) == n+1, ...
    "State dimensions do not match.");

% Sample indices
k = (0:n)';

% Hybrid index
% rho = 1: retain current hybrid index
% rho = 0: increment hybrid index
j = [1; 1 + cumsum(rho < 0.5)];

% Export state trajectory
states = table(k, k*Ts, j, x1, x2, ...
    'VariableNames', ...
    {'k', 'time_s', 'j', 'x1', 'x2'});

writetable(states, ...
    fullfile(outDir, tag + "_states.csv"));

% Zero-order-hold representation of input signals.
% Repeat the final value to define the final interval.
rho_plot = [rho; rho(end)];
u_plot   = [u; u(end)];

inputs = table(k, k*Ts, rho_plot, u_plot, ...
    'VariableNames', ...
    {'k', 'time_s', 'rho', 'u'});

writetable(inputs, ...
    fullfile(outDir, tag + "_inputs.csv"));

end