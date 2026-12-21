function [x,exitflag,output] = solve_tr_milp( x0, df_x0, X, delta )
%SOLVE_TR_MILP mixed-integer trust region subproblem
%
% [z, exitflag, out] = solve_tr_milp( x, dfx, X, delta )
%
% x             point
% dfx           cost vector
% X             constraints structure
% delta         trust region radius
% 
% z             solution
% exitflag      reason for termination
% out           information structure
%
% The trust region constraint considers the infty-norm of real-valued 
% variables only.
%
% 2023.10.16  Alberto De Marchi  (UniBw M)

    % import MIL constraints
    milp = X;
    % add objective
    milp.f = df_x0;
    % add bounds
    n = length(x0);
    if ~isfield(X,"lb") || isempty(X.lb)
        milp.lb = -inf(n,1);
    end
    if ~isfield(X,"ub") || isempty(X.ub)
        milp.ub = inf(n,1);
    end
    % add TR constraint
    % infty-norm on real-valued only
    idxreal = setdiff( 1:n, X.intcon );
    for i = idxreal
        lbtmp = x0(i) - delta;
        if isfinite( milp.lb(i) )
            milp.lb(i) = max( X.lb(i), lbtmp );
        else
            milp.lb(i) = lbtmp;
        end
        ubtmp = x0(i) + delta;
        if isfinite( milp.ub(i) )
            milp.ub(i) = min( X.ub(i), ubtmp );
        else
            milp.ub(i) = ubtmp;
        end
    end
    % solve MILP
    [x,~,exitflag,output] = intlinprog( milp );
    return
end