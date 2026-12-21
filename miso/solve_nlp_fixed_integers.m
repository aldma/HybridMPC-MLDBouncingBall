function [x, exitflag, output, lambda] = solve_nlp_fixed_integers( x0, f, X, delta, opts )
%SOLVE_NLP_FIXED_INTEGERS nonlinear programming with fixed integers
%
% [z, exitflag, out] = solve_nlp_fixed_integers( x, f, X, delta, opts )
%
% x             point
% f             objective function to minimize
% X             constraints structure
% delta         trust region radius
% opts          options structure
% 
% z             solution
% exitflag      reason for termination
% out           information structure
%
% The trust region constraint considers the infty-norm of real-valued 
% variables only.
%
% 2023.10.16  Alberto De Marchi  (UniBw M)

    % options
    defaults = struct(...
        "algorithm","sqp",...
        "tol", 1e-8,...
        "maxiter", 1000,...
        "display","none");
    if nargin < 5 || isempty(opts)
        opts = defaults;
    else
        opts = set_options( defaults, opts );
    end
    with_delta = (nargin > 3 && ~isempty(delta) && isfinite(delta));
    ConstraintTolerance = X.options.ConstraintTolerance;
    OptimalityTolerance = opts.tol;
    StepTolerance       = opts.tol;
    % check feasibility of integers
    xbase = x0;
    if ~check_integer_feasibility( xbase, X )
        warning("base point infeasible")
        x = [];
        exitflag = -99;
        output = [];
        lambda = [];
        return
    end
    % build problem with fixed integer-valued variables
    idxinte = X.intcon;
    idxreal = setdiff( 1:length(x0), idxinte );
    nlp = struct();
    % add objective
    nlp.objective = make_objective();
    % add options
    nlp.solver = "fmincon";
    nlp.options = optimoptions(nlp.solver,...
        "Algorithm",opts.algorithm,...
        "MaxIterations",opts.maxiter,...
        "SpecifyObjectiveGradient",true,...
        "CheckGradients", false,...
        "FiniteDifferenceStepSize",1e-8,...
        "FiniteDifferenceType","central",...
        "ConstraintTolerance",ConstraintTolerance,...
        "OptimalityTolerance",OptimalityTolerance,...
        "StepTolerance",StepTolerance,...
        "Display",opts.display);
    % add linear constraints
    if isfield(X,"Aeq") && ~isempty(X.Aeq)
        nlp.Aeq = X.Aeq(:,idxreal);
        nlp.Aeq = full(nlp.Aeq); % to avoid warning...
        nlp.beq = X.beq(:) - X.Aeq(:,idxinte) * xbase(idxinte);
    end
    if isfield(X,"Aineq") && ~isempty(X.Aineq)
        nlp.Aineq = X.Aineq(:,idxreal);
        nlp.Aineq = full(nlp.Aineq); % to avoid warning...
        nlp.bineq = X.bineq(:) - X.Aineq(:,idxinte) * xbase(idxinte);
    end
    % add bounds
    if with_delta
        fprintf("including TR in NLP refinement\n")
        % include TR constraint
        % infty-norm on real-valued only
        nreal = length(idxreal);
        if ~isfield(X,"lb") || isempty(X.lb)
            nlp.lb = -inf(nreal,1);
        else
            nlp.lb = X.lb(idxreal);
        end
        for i = idxreal
            lbtmp = xbase(i) - delta;
            if isfinite( nlp.lb(i) )
                nlp.lb(i) = max( nlp.lb(i), lbtmp );
            else
                nlp.lb(i) = lbtmp;
            end
        end
        if ~isfield(X,"ub") || isempty(X.ub)
            nlp.ub = inf(nreal,1);
        else
            nlp.ub = X.ub(idxreal);
        end
        for i = idxreal
            ubtmp = xbase(i) + delta;
            if isfinite( nlp.ub(i) )
                nlp.ub(i) = min( nlp.ub(i), ubtmp );
            else
                nlp.ub(i) = ubtmp;
            end
        end
    else
        if isfield(X,"lb") && ~isempty(X.lb)
            nlp.lb = X.lb(idxreal);
        end
        if isfield(X,"ub") && ~isempty(X.ub)
            nlp.ub = X.ub(idxreal);
        end
    end
    % add starting point
    nlp.x0 = xbase(idxreal);
    % solve nonlinear problem
    [u,~,exitflag,output,lambda] = fmincon( nlp );
    % output
    x = xbase;
    x(idxreal) = u;
    output.nlp = nlp;
    return
    function obj = make_objective()
        obj = @objective;
        function [Fu, dFu] = objective(u)
            xtmp = xbase;
            xtmp(idxreal) = u;
            [Fu, dfx] = f.eval(xtmp);
            dFu = 0 * u;
            dFu(:) = dfx(idxreal);
        end
    end
end