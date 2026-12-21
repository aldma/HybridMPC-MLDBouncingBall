function [x,exitflag,output] = project_mil_constraints( x0, X )
%PROJECT_MIL_CONSTRAINTS projection onto mixed-integer linear constraints
%
% [z, exitflag, out] = project_mil_constraints( x, X )
%
% x             point
% X             constraints structure
% 
% z             projected point
% exitflag      reason for termination
% out           information structure
%
% 2023.10.16  Alberto De Marchi  (UniBw M)

    % minimize 1-norm on all variables, adding auxiliary variables to
    % capture the abs value
    n = length(x0);
    % import MIL constraints
    milp = X;
    % add objective
    milp.f = [zeros(n,1); ones(2*n,1)];
    % expand constraint for auxiliary variables
    % inequality constraints
    if isfield(milp,'Aineq') && ~isempty(milp.Aineq)
        milp.Aineq = sparse(milp.Aineq); % sparsify
        milp.Aineq = [milp.Aineq, sparse(size(milp.Aineq,1), 2*n)];
    end
    % lower bounds
    if isempty(milp.lb)
        milp.lb = -inf(n,1);
    end
    milp.lb = [milp.lb; zeros(2*n, 1)];
    % upper bounds
    if isfield(milp,'ub') && ~isempty(milp.ub)
        milp.ub = [milp.ub; inf(2*n, 1)];
    end
    % equality constraints
    if ~isfield(milp,'Aeq')
        milp.Aeq = [];
    end
    if ~isfield(milp,'beq')
        milp.beq = [];
    end
    milp.Aeq = sparse(milp.Aeq); % sparsify
    milp.Aeq = [milp.Aeq, sparse(size(milp.Aeq,1), 2*n)];
    milp.Aeq = [milp.Aeq; speye(n,n), -speye(n,n), speye(n,n)];
    milp.beq = [milp.beq; x0];
    % solve MILP
    [xs,~,exitflag,output] = intlinprog( milp );
    x = xs(1:n);
    return
end