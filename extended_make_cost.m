function [S1,S2] = extended_make_cost(Q_c,R_c,Q_d,R_d,P,noptx,N,idxa,idxx)
S1 = zeros(noptx,noptx);
S2 = zeros(noptx,1);
% for each step
for i = 1:N
    % add u' Rd u
    idx = idxa(5+5*(i-1));
    S1(idx,idx) = S1(idx,idx) + R_d;
    % add x' Qd x and x(N)' P x(N)
    idx = idxx((1:2)+2*(i-1));
    if i < N
        S1(idx,idx) = S1(idx,idx) + Q_d;
    else
        S1(idx,idx) = S1(idx,idx) + P;
    end
    % add z1' (Qc-Qd) x
    idx = idxa((1:2)+5*(i-1));
    if i > 1
        idx2 = idxx((1:2)+2*(i-2));
        S1(idx,idx2) = S1(idx,idx2) + (Q_c-Q_d)/2;
        S1(idx2,idx) = S1(idx2,idx) + (Q_c-Q_d)/2;
    % else
        % S2(idx) = (Q_c-Q_d)*xnow;
    end
    % add z2' (Rc-Rd) u
    idx = idxa(3+5*(i-1));
    idx2 = idxa(5+5*(i-1));
    S1(idx,idx2) = S1(idx,idx2) + (R_c-R_d)/2;
    S1(idx2,idx) = S1(idx2,idx) + (R_c-R_d)/2;
end
end