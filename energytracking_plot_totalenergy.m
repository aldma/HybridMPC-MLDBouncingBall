function energytracking_plot_totalenergy(t, x1, x2, gravity)
% Plot bouncing-ball total energy versus time.
% Inputs:
%   t     - time vector, N x 1
%   x1    - height trajectory, N x 1
%   x2    - velocity trajectory, N x 1
%   gamma - gravitational acceleration (e.g. 9.81)
% Total energy:
%   W(x) = gamma*x(1) + 0.5*x(2)^2
%
t = t(:);
x1 = x1(:);
x2 = x2(:);
assert(length(x1) == length(t))
assert(length(x2) == length(t))
% Compute total energy
W = gravity * x1 + 0.5 * x2.^2;
% Plot
plot(t, W, 'LineWidth', 1.8);
grid on;
xlabel('Time (s)');
ylabel('Total energy W(x)');
title('Bouncing-ball total energy versus time');
end