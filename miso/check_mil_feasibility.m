function bool = check_mil_feasibility( x, X, delta, verbose )
%CHECK_MIL_FEASIBILITY check feasibility for mixed-integer linear constraints
%
% bool = check_mil_feasibility( x, X )
%
% x             point
% X             constraints structure
% 
% bool          Boolean(x is feasible for X)
%
% 2023.11.12  Alberto De Marchi  (UniBw M)

idxinte = X.intcon;

with_tr = (nargin > 2 && ~isempty(delta) && isfinite(delta));
if with_tr
    warning("feasibility check with TR not implemented yet")
end
if nargin < 4 || isempty(verbose)
    verbose = 0;
end

% tolerances
IntegerTolerance    = 1e-6;%X.options.IntegerTolerance;
ConstraintTolerance = X.options.ConstraintTolerance;

% integrality
if ~isempty(X.intcon)
    maxviol = max( abs( round(x(idxinte)) - x(idxinte) ) );
    bool = ( maxviol <= IntegerTolerance );
    if ~bool
        if verbose > 0
            fprintf("failed integrality constraints\n")
            fprintf("max violation %6.4e\n", maxviol)
        end
        return
    end
end
% linear equality constraints
if isfield(X,"Aeq") && ~isempty(X.Aeq)
    tmp = X.Aeq * x - X.beq;
    maxviol = max( abs( tmp ) );
    bool = ( maxviol <= ConstraintTolerance );
    if ~bool
        if verbose > 0
            fprintf("failed linear equality constraints\n")
            fprintf("max violation %6.4e\n", maxviol)
        end
        return
    end
end
% linear inequality constraints
if isfield(X,"Aineq") && ~isempty(X.Aineq)
    tmp = X.Aineq * x - X.bineq;
    maxviol = max( max( tmp, 0 ) );
    bool = ( maxviol <= ConstraintTolerance );
    if ~bool
        if verbose > 0
            fprintf("failed linear inequality constraints\n")
            fprintf("max violation %6.4e\n", maxviol)
        end
        return
    end
end
% bounds
if isfield(X,"lb") && ~isempty(X.lb)
    maxviol = max( max( X.lb - x, 0 ) );
    bool = ( maxviol <= ConstraintTolerance );
    if ~bool
        if verbose > 0
            fprintf("failed lower bounds\n")
            fprintf("max violation %6.4e\n", maxviol)
        end
        return
    end
end
if isfield(X,"ub") && ~isempty(X.ub)
    maxviol = max( max( x - X.ub, 0 ) );
    bool = ( maxviol <= ConstraintTolerance );
    if ~bool
        if verbose > 0
            fprintf("failed upper bounds\n")
            fprintf("max violation %6.4e\n", maxviol)
        end
        return
    end
end

end