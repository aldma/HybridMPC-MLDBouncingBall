function [x, fx, exitflag, out] = miso(problem, x0, opts)
%MISO mixed-integer sequential optimization
%   Iterative numerical method for finding "local" solutions to nonlinear
%   optimization problems with mixed-integer linear constraints.
%
% ***  Problem  ***
%
% minimize      f(x)
% over          x in X
%
% where the objective f is smooth and
% set X has mixed-integer linear structure.
%
% ***  Problem ***
% .f            objective function
%       .eval           [fx, dfx] = f.eval(x)
%       .grad           dfx = f.grad(x)
% .X            feasible set
%       .intcon         [see INTLINPROG problem structure)
%       .Aineq
%       .bineq
%       .Aeq
%       .beq
%       .lb
%       .ub
%       .solver         'intlinprog'
%       .options        [see INTLINPROG]
%
%
% ***  Options  ***
% .tol                      tolerance [1e-8]
% .neg_tol                  tolerance for negative criticality [1e-12]
% .maxiter                  max iterations [1000]
% .radius_init              initial search radius [1]
% .radius_decrease_factor   factor to reduce search radius [0.5]
% .monotonicity             [0.5]
% .radius_strategy          ['tr']
% .suff_reduction           [0.1]
% .very_good_reduction      [0.2]
% .nlp_refinement           [0]
%           0 => off
%           1 => active, invoked only if step accepted and no integer changes
% .verbose                  verbosity level [1]
%           0 => off
%           1 => every iteration
%           2 => every subproblem
% .logging                  logging level [0]
%           0 => off
%           1 => scalar quantities
%           2 => also decision variables
%
%
% ***  Exitflag  ***
%  1: solution found: optimality reached
%  0: running
% -1: max iterations
% -2: stopped by user
% -4: failed subproblem: no feasible solution found
% -5: failed subproblem: negative criticality measure
%
%
% 2024.08.05  Alberto De Marchi  (UniBw M) v0.1.5
% 2023.10.16  Alberto De Marchi  (UniBw M) v0.1.3

tictoc = tic();

defaults = struct(...
    'tol', 1e-8,...
    'neg_tol', 1e-12,...
    'maxiter', 1000,...
    'radius_init', 1.0,...
    'radius_decrease_factor', 0.5,...
    'monotonicity', 0.5,... % 1 = monotone
    'radius_strategy', 'tr',... % reset, trustregion=tr, linesearch=ls
    'suff_reduction', 0.1,...
    'very_good_reduction', 0.2,...
    'nlp_refinement', 0,... % 0: off, 1: on
    'verbose', 1,... % 0: none, 1: iter, 2: inner iter
    'logging_userfn', [],...
    'logging', 0);

if nargin < 3 || isempty(opts)
    opts = defaults;
else
    opts = set_options( defaults, opts );
end

% parameters
tol = opts.tol;
assert(tol <= 1)
assert(tol >= 0)
maxiter = opts.maxiter;
coeff_suff_reduction = opts.suff_reduction;
coeff_very_good_reduction = opts.very_good_reduction;
radius_decrease_factor = opts.radius_decrease_factor;
radius_increase_factor = 1 / radius_decrease_factor;
param_monotone = opts.monotonicity;
radius_init = opts.radius_init;
radius_strategy = opts.radius_strategy;
nlp_refinement = opts.nlp_refinement;
verbose = opts.verbose;
logging = opts.logging;
tol_neg_dL = opts.neg_tol;
assert(tol_neg_dL <= 1)
assert(tol_neg_dL >= 0)

if nlp_refinement > 0
    optsnlp = struct();
    optsnlp.tol = tol;
end

%% initialization
iter = 0;
milp_subproblems = 0;
nlp_subproblems = 0;

% feasible starting point
if check_mil_feasibility( x0, problem.X )
    x = x0;
else
    if verbose > 0
        fprintf("Starting point found infeasible.\n")
        fprintf("Projecting initial guess onto feasible set...\n")
    end
    x = project_mil_constraints( x0, problem.X );
    assert(check_mil_feasibility( x, problem.X ));
    if verbose > 0
        fprintf("Feasible starting point ready.\n")
    end
end

% objective and merit functions
[fx, dfx] = problem.f.eval( x );
Phi = fx;

% trust region radius
delta = radius_init;

if logging > 0
    logger = struct();
    logger.counter = 0;
    logger_userfn = opts.logging_userfn;
end
if verbose > 0
    print_setup_header();
    formatprint = '%5d   %8d   %+6.2e   %6.1e   %6.1e   %2s\n';
    fprintf('%5s   %8s   %9s   %7s   %7s   %2s\n', ...
            'iter', 'inniter', 'objective', 'radius', 'dL','')
    fprintf(formatprint, iter, milp_subproblems, fx,  delta, '', '')
end

flag_step_accepted = true;
flag_optimality_reached = false;
exitflag = 0;
mssg = "running";
out = struct();

%% main loop

while true

    if flag_step_accepted
        % check termination
        if iter >= maxiter
            exitflag = -1;
            mssg = "max iterations";
            break
        end
        iter = iter + 1;
        subiter = 0;
    else
        subiter = subiter + 1;
    end
    milp_subproblems = milp_subproblems + 1;
        
    % solve MILP at x with delta
    [xnew, trexitflag, outtr] = solve_tr_milp( x, dfx, problem.X, delta );
    if isempty(xnew)
        warning("empty xnew")
        disp(outtr.message)
        exitflag = -4;
        mssg = "failed subproblem: no feasible solution found";
        break
    end
    if trexitflag == -1
        exitflag = -2;
        mssg = "stopped by user";
        break
    end

    % actual reduction
    fx_new = problem.f.eval( xnew );
    dJ = Phi - fx_new;

    % predicted reduction
    dL = dot( dfx, x - xnew );
    if dL < - tol_neg_dL
        warning('Detected negative criticality dL: should be nonnegative (%e).',dL)
        exitflag = -5;
        mssg = "failed subproblem: negative criticality measure";
        break
    else
        dL = max(dL, 0);
    end
    
    % monitor integers
    if nlp_refinement || logging
        integers_changed = ~all(round(xnew(problem.X.intcon)) == round(x(problem.X.intcon)));
    end

    if logging > 0
        logger.counter = logger.counter + 1;
        logger.iterations(logger.counter) = iter;
        logger.milp_subproblems(logger.counter) = milp_subproblems;
        logger.nlp_subproblems(logger.counter) = nlp_subproblems;
        logger.subiterations(logger.counter) = subiter;
        logger.f_x(logger.counter) = fx;
        logger.f_xnew(logger.counter) = fx_new;
        logger.Phi(logger.counter) = Phi;
        logger.dJ(logger.counter) = dJ;
        logger.dL(logger.counter) = dL;
        logger.delta(logger.counter) = delta;
        logger.int_changed(logger.counter) = integers_changed;
        logger.runtime(logger.counter) = toc(tictoc);
        if ~isempty(logger_userfn)
            logger.userfn(logger.counter) = logger_userfn(x);
        end
        if logging > 1
            logger.x(:,logger.counter) = x;
            logger.xnew(:,logger.counter) = xnew;
        end
    end

    % check termination
    % reached only if dL >= 0
    flag_optimality_reached = (dL <= tol);

    % linesearch
    flag_step_accepted = (dJ >= coeff_suff_reduction * dL);

    % verbosity
    if verbose > 0
        if dJ >= coeff_very_good_reduction * dL
            qratio = '++';
        elseif dJ >= coeff_suff_reduction * dL
            qratio = '+';
        else
            qratio = '';
        end
        if flag_step_accepted || flag_optimality_reached
            fprintf(formatprint, iter, milp_subproblems, fx, delta, dL, qratio)
        else
            if verbose > 1
                fprintf(formatprint, '', milp_subproblems, fx, delta, dL, qratio)
            end
        end
    end

    % optional nlp refinement
    if nlp_refinement > 0
        if flag_step_accepted
            if ~integers_changed % TODO ? || mod(iter, nlp_refinement) == 0
                nlp_subproblems = nlp_subproblems + 1;
                deltanlp = [];
                if verbose > 0
                    fprintf("Optional NLP refinement with fixed integer variables.\n")
                end
                [xnlp, ~, ~] = solve_nlp_fixed_integers( x, problem.f, problem.X, deltanlp, optsnlp );
                % check feasibility
                flag_nlp_feas = check_mil_feasibility( xnlp, problem.X, deltanlp );
                % check objective
                fx_nlp = problem.f.eval( xnlp );
                flag_nlp_obj = (fx_nlp <= fx_new);
                % if good, use it
                if verbose > 0
                    if check_mil_feasibility( x, problem.X )
                        strfeas = "feasible";
                    else
                        strfeas = "infeasible";
                    end
                    fprintf("  Before: %10s, objective %+6.4e\n", strfeas, fx)
                    if flag_nlp_feas
                        strfeas = "feasible";
                    else
                        strfeas = "infeasible";
                    end
                    fprintf("   After: %10s, objective %+6.4e\n", strfeas, fx_nlp)
                end
                if flag_nlp_feas && flag_nlp_obj
                    xnew = xnlp;
                    fx_new = fx_nlp;
                    if verbose > 0
                        fprintf("Accept NLP refined solution.\n")
                    end
                else
                    if verbose > 0
                        fprintf("NLP refined solution not better, discarded...\n")
                    end
                end
            end
        end
    end

    if flag_optimality_reached
        % termination
        break
    end

    if ~flag_step_accepted
        % backtracking
        delta = radius_decrease_factor * delta;

    else        
        % merit function
        Phi_new = (1 - param_monotone) * Phi + param_monotone * fx_new;
    
        % trust region radius
        switch radius_strategy
            case {'reset','linesearch','ls'}
                % simple reset
                delta  = radius_init; 
            case {'trustregion','tr'}
                % classical trust region update rule
                if dJ >= coeff_very_good_reduction * dL
                    delta = radius_increase_factor * delta; % enlarge
                elseif dJ >= coeff_suff_reduction * dL
                    % equal
                else
                    delta = radius_decrease_factor * dL; % shrink
                end
        end
    
        % shift iteration
        x = xnew;
        fx = fx_new;
        dfx = problem.f.grad( x );
        Phi = Phi_new;
    end

end

if flag_optimality_reached
    exitflag = 1;
    mssg = "solution found: optimality reached";
end

out.x = x;
out.fx = fx;
out.dfx = dfx;
out.iterations = iter;
out.milp_subproblems = milp_subproblems;
out.nlp_subproblems = nlp_subproblems;
out.exitflag = exitflag;
out.message = mssg;
out.merit = Phi;
out.delta = delta;
out.dL = dL;
out.runtime = toc(tictoc);
out.opts = opts;
if logging > 0
    out.logger = logger;
end
if logging > 1
    % plot logger
    % innerations
    figure
    subplot(2,1,1)
    hold on, box on, axis tight
    plot(logger.f_x,'DisplayName','fx')
    plot(logger.f_xnew,'DisplayName','fxnew')
    plot(logger.Phi,'DisplayName','merit')
    legend show
    subplot(2,1,2)
    hold on, box on, axis tight
    plot(logger.delta,'DisplayName','delta')
    plot(logger.dL,'DisplayName','dL')
    plot(logger.dL ./ logger.delta,'DisplayName','dL/delta')
    set(gca,'YScale','log')
    legend show
    drawnow

    % outerations
    [plt_iter, iiter] = unique( logger.iter );
    plt_f_x = logger.f_x(iiter);
    %plt_f_xnew = logger.f_xnew(iiter);
    plt_Phi = logger.Phi(iiter);
    plt_dL = logger.dL(iiter);
    plt_delta = logger.delta(iiter);
    obj_offset = 0;%min( [min(plt_f_x), min(plt_f_x), min(plt_Phi)] );
    
    figure
    subplot(2,1,1)
    hold on, box on, axis tight
    plot(plt_iter, plt_f_x - obj_offset,'DisplayName','fx')
    % plot(plt_iter, plt_f_xnew - obj_offset,'DisplayName','fxnew')
    plot(plt_iter, plt_Phi - obj_offset,'DisplayName','merit')
    set(gca,'YScale','log')
    % set(gca,'XScale','log')
    legend show
    subplot(2,1,2)
    hold on, box on, axis tight
    plot(plt_iter, plt_delta,'DisplayName','delta')
    plot(plt_iter, plt_dL,'DisplayName','dL')
    plot(plt_iter, plt_dL ./ plt_delta,'DisplayName','dL/delta')
    set(gca,'YScale','log')
    % set(gca,'XScale','log')
    legend show
    drawnow

end

return

end

function print_setup_header()
    version = "0.1.5";
    date    = "2024-08-05";
    author  = "aldmarchi";
    % Print solver header
    fprintf("--------------------------------------------------------------\n");
    fprintf(" MISO v%s  -  Mixed-Integer Sequential Optimization \n", version);
    fprintf(" %s @ %s \n", author, date);
    fprintf("--------------------------------------------------------------\n");
end
