function out = make_quad_cost(H,f)
    out = struct();
    out.eval = @eval;
    out.grad = @grad;
    return
    function [fx,dfx] = eval(x)
        Hx = H*x;
        fx = dot(Hx,x)/2 + dot(f,x);
        if nargout > 1
            dfx = Hx + f;
        end
    end
    function dfx = grad(x)
        dfx = H*x + f;
    end
end