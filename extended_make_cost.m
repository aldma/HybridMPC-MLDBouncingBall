function [S1,S2] = extended_make_cost(Q_c,R_c,Q_d,R_d,P,noptx,idxa,Adyn,A_g)
S1orig = costfunction(Adyn,Q_c,A_g,Q_d,R_d,R_c,P,[0;0]);
S1 = zeros(noptx,noptx);
S1(idxa,idxa) = (S1orig+S1orig')/2;
S2 = zeros(noptx,1);
end