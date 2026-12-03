function [Aeq, beq] = extended_make_Aeq_beq(N,Adyn,A_g,C_g)
% see eq (23), paper 280.pdf
    noptx = 7*N;
    Aeq = zeros(2*N,noptx);
    beq = zeros(2*N,1);
    for j = 1:N
        Aeq((1:2)+2*(j-1),(1:5)+7*(j-1)) = -Adyn;
        Aeq((1:2)+2*(j-1),(6:7)+7*(j-1)) = eye(2);
        if j > 1
            Aeq((1:2)+2*(j-1),(6:7)+7*(j-2)) = -A_g;
            beq((1:2)+2*(j-1)) = C_g;
        end
    end
end