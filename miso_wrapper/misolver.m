function [xmin, fmin, flag, output] = ...
    misolver(fun, A, b, Aeq, beq, vartype, lb, ub, x0, options)
%MISOLVER a thin MISO wrapper for nonlinear optimization with mixed-integer
%linear constraints
%
% [xmin, fmin, flag, output] = ...
%           MISOLVER(objfun, A, b, Aeq, beq, vartype, lb, ub, x0, options)
%
% solves the following MINLP
% 
%             min         fun(x)
%             subject to  A   x <= b
%                         Aeq x  = beq
%                         lb <= x <= ub.
%
% If x0 is supplied, then x0 is taken as initial condition for the search
% of the optimum xmin. The variables indexed by vartype are binary, or more
% precisely
%             x(vartype) in {0,1} 
% where {0,1} is understood as subset of the real numbers.
%
% SEE ALSO quadprog, intlinprog

nx = size(A,2);
X = make_feas_set(A,b,Aeq,beq,vartype,lb,ub,nx);
miso_opts = options;

objfun = struct();
if isstruct(fun)
    assert(isfield(fun,"eval"))
    assert(isfield(fun,"grad"))
    objfun.eval = fun.eval;
    objfun.grad = fun.grad;
else
    objfun.eval = @(x) fun(x);
    objfun.grad = @fungrad;
end

problem = struct();
problem.f = objfun;
problem.X = X;
[xmin, fmin, flag, output] = miso(problem, x0, miso_opts);

    function dfx = fungrad(x)
        [~,dfx] = fun(x);
    end
end