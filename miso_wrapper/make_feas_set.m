function X = make_feas_set(A,b,Aeq,beq,vartype,lb,ub,nx)
    X = struct();
    X.solver = 'intlinprog';
    X.options = optimoptions(X.solver,"Display","off");
    X.Aineq = A;
    X.bineq = b;
    X.Aeq = Aeq;
    X.beq = beq;
    [vartype,lb,ub] = parse_vartype(vartype,lb,ub,nx);
    X.lb = lb;
    X.ub = ub;
    X.intcon = vartype;
end

function [vartype,lb,ub] = parse_vartype(vartype,lb,ub,nx)
    vartype = vartype(:);
    if ischar(vartype)
        if length(vartype) ~= nx
            error('wrong dimension of vartype as character array')
        end      
        Ccons = find(vartype=='C');
        Bcons = find(vartype=='B');
        Icons = find(vartype=='I');
        if length([Ccons(:); Bcons(:); Icons(:)]) ~= nx
            error('wrong entries in vartype')
        end   
        if ~isempty(Icons)
            error('specifications for integer variables are not supported')
        end
        % deletes the variable in character syntax and uses the syntax with vector
        % of indices instead
        vartype = Bcons(:);
    end
    
    if max(vartype) > nx
        error('largest index in vartype is out of range')
    end
    if min(vartype) < 1
        error('smallest index in vartype is out of range')
    end
    if find(diff(sort(vartype)) == 0)
        error('binary variables are multiply defined')
    end   
    if length(vartype) > nx
        error('too many entries in vartype') 
    end 
    if floor(vartype) ~= vartype
        error('fractional number in vartype not allowed')
    end
    
    % Define default values for lb and ub
    if size(lb,1)~=nx & ~isempty(lb)
        error('lb has wrong dimensions')
    end
    if size(ub,1)~=nx & ~isempty(ub)
        error('ub has wrong dimensions')
    end
    if isempty(lb)
        lb = -inf(nx,1);
    end
    if isempty(ub)
        ub = inf(nx,1);
    end
    if any(lb > ub)
        error('infeasible constraints specified in ub and lb')
    end
    
    % checking whether the bounds 0,1 on the binary variables are already present in
    % the problem constraints, if not, add them
    tmp          = lb(vartype);
    tmp(tmp < 0) = 0;
    lb(vartype)  = tmp;
    
    tmp          = ub(vartype);
    tmp(tmp > 1) = 1;
    ub(vartype)  = tmp;
end